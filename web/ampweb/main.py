"""HTTP layer: pages, uploads, job submission, status, results."""
from __future__ import annotations

import hashlib
import hmac
import logging
import re
import secrets
import shutil
import time
from contextlib import asynccontextmanager
from pathlib import Path

from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, PlainTextResponse, RedirectResponse
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates

from . import __version__
from .config import Settings, load_settings
from .db import JobStore
from .runner import Runner
from .samples import (PLATFORMS, InputError, build_run, check_fastq_content, check_filename,
                      detect_samples, load_presets, write_run)

log = logging.getLogger("ampweb")
HERE = Path(__file__).parent
JOB_ID_RE = re.compile(r"^[A-Za-z0-9_-]{20,40}$")
GB = 1024 ** 3

APP_CSP = ("default-src 'self'; img-src 'self' data:; style-src 'self'; script-src 'self'; "
           "connect-src 'self'; frame-ancestors 'none'; base-uri 'none'; form-action 'self'")
REPORT_CSP = "default-src 'none'; img-src data:; style-src 'unsafe-inline'; frame-ancestors 'self'; base-uri 'none'"

# key -> (label, path inside results/, description)
RESULT_FILES = {
    "asv_table": ("ASV table with taxonomy", "finalize_table/asv_table_full.tsv",
                  "One row per sequence variant: DNA sequence, taxonomy, contaminant flag and counts per sample."),
    "counts": ("Count table", "finalize_table/asv_table_final.tsv", "Read counts, variants × samples."),
    "relative": ("Relative abundance", "finalize_table/asv_table_relative.tsv", "Proportions per sample."),
    "genus": ("Counts per genus", "finalize_table/taxon_tables/genus_counts.tsv", "Counts summed by genus."),
    "biom": ("BIOM file", "finalize_table/asv_table.biom", "For QIIME 2, phyloseq and other tools."),
    "alpha": ("Alpha diversity", "diversity/alpha_diversity.tsv", "Diversity of each sample."),
    "ancombc2": ("Differential abundance", "ancombc2/ancombc2_results.tsv", "Taxa that differ between groups."),
    "contaminants": ("Contamination screening", "decontam/contaminants.tsv", "Variants flagged as likely contaminants."),
    "multiqc": ("Read quality (MultiQC)", "multiqc_fastq/multiqc_report.html", "Interactive quality-control report (download and open)."),
}


def create_app(settings: Settings | None = None) -> FastAPI:
    s = settings or load_settings()
    s.jobs_dir.mkdir(parents=True, exist_ok=True)
    store = JobStore(s.db_path)
    runner = Runner(s, store)
    presets = load_presets(s.pipeline_dir)
    templates = Jinja2Templates(directory=str(HERE / "templates"))
    templates.env.globals.update(site_name=s.site_name, contact=s.contact, version=__version__,
                                 demo_mode=s.demo_mode)

    @asynccontextmanager
    async def lifespan(app):
        runner.start()
        yield
        runner.stop()

    app = FastAPI(title=s.site_name, lifespan=lifespan, docs_url=None, redoc_url=None, openapi_url=None)
    app.state.settings, app.state.store, app.state.runner = s, store, runner
    app.mount("/static", StaticFiles(directory=str(HERE / "static")), name="static")

    # ---- helpers ---------------------------------------------------------
    def client_ip(request: Request) -> str:
        if s.trust_proxy and request.headers.get("x-forwarded-for"):
            return request.headers["x-forwarded-for"].split(",")[0].strip()
        return request.client.host if request.client else "unknown"

    def access_token() -> str:
        return hmac.new(s.secret_key.encode(), s.access_code.encode(), hashlib.sha256).hexdigest()

    def has_access(request: Request) -> bool:
        return not s.access_code or hmac.compare_digest(request.cookies.get("ampweb_access", ""), access_token())

    def require_access(request: Request) -> None:
        if not has_access(request):
            raise HTTPException(403, "Access code required.")

    def get_job(job_id: str, *statuses: str) -> dict:
        if not JOB_ID_RE.match(job_id):
            raise HTTPException(404, "Not found")
        job = store.get(job_id)
        if job is None or job["status"] == "deleted":
            raise HTTPException(404, "This analysis does not exist or has been deleted.")
        if statuses and job["status"] not in statuses:
            raise HTTPException(409, "This analysis can no longer be changed.")
        return job

    def uploads_dir(job_id: str) -> Path:
        return runner.job_dir(job_id) / "uploads"

    def list_uploads(job_id: str) -> list[dict]:
        d = uploads_dir(job_id)
        if not d.exists():
            return []
        return [{"name": f.name, "size": f.stat().st_size}
                for f in sorted(d.iterdir()) if f.is_file() and not f.name.startswith(".")]

    def has_content(path: Path) -> bool:
        """A result file worth offering: exists and, for tables, has at least one data row
        (disabled modules write a header-only placeholder)."""
        if not path.is_file() or path.stat().st_size == 0:
            return False
        if path.suffix != ".tsv":
            return True
        with open(path, errors="replace") as fh:
            next(fh, None)
            return any(line.strip() and not line.startswith("#") for line in fh)

    def references() -> list[dict]:
        return [{"id": r.id, "label": r.label, "marker": r.marker.upper()} for r in s.references if r.available]

    # ---- security headers ---------------------------------------------------
    @app.middleware("http")
    async def headers(request: Request, call_next):
        resp = await call_next(request)
        resp.headers.setdefault("Content-Security-Policy", APP_CSP)
        resp.headers["X-Content-Type-Options"] = "nosniff"
        resp.headers["Referrer-Policy"] = "no-referrer"      # job links are secrets: never leak them
        resp.headers.setdefault("X-Frame-Options", "DENY")
        if request.url.path.startswith(("/jobs/", "/new/", "/api/")):
            resp.headers["Cache-Control"] = "no-store"
            resp.headers["X-Robots-Tag"] = "noindex, nofollow"
        return resp

    @app.exception_handler(HTTPException)
    async def http_error(request: Request, exc: HTTPException):
        if request.url.path.startswith("/api/"):
            return JSONResponse({"error": exc.detail}, status_code=exc.status_code)
        return templates.TemplateResponse(request, "message.html",
                                          {"title": "Sorry", "message": exc.detail}, status_code=exc.status_code)

    # ---- pages ------------------------------------------------------------------
    @app.get("/", response_class=HTMLResponse)
    def index(request: Request):
        return templates.TemplateResponse(request, "index.html", {
            "has_access": has_access(request), "needs_code": bool(s.access_code),
            "retention_max": s.retention_days_max, "references": references(),
            "max_job_gb": s.max_job_gb})

    @app.get("/help", response_class=HTMLResponse)
    def help_page(request: Request):
        return templates.TemplateResponse(request, "help.html", {"retention_max": s.retention_days_max,
                                                                 "max_file_gb": s.max_file_gb,
                                                                 "max_job_gb": s.max_job_gb})

    @app.post("/access")
    async def access(request: Request):
        form = await request.body()
        code = ""
        for part in form.decode(errors="replace").split("&"):
            k, _, v = part.partition("=")
            if k == "code":
                from urllib.parse import unquote_plus
                code = unquote_plus(v)
        resp = RedirectResponse("/", status_code=303)
        if s.access_code and hmac.compare_digest(code.strip(), s.access_code):
            resp.set_cookie("ampweb_access", access_token(), max_age=30 * 86400, httponly=True,
                            samesite="lax", secure=request.url.scheme == "https")
        else:
            resp = RedirectResponse("/?code=wrong", status_code=303)
        return resp

    @app.post("/new")
    def new_job(request: Request):
        require_access(request)
        ip = client_ip(request)
        if store.count_recent_from(ip, time.time() - 3600) >= s.jobs_per_ip_per_hour:
            raise HTTPException(429, "Too many new analyses from your network in the last hour. Please try again later.")
        if shutil.disk_usage(s.data_dir).free < s.min_free_disk_gb * GB:
            raise HTTPException(503, "The server is out of storage space right now. Please try again later.")
        job_id = secrets.token_urlsafe(18)
        store.create(job_id, expires=time.time() + s.draft_expiry_hours * 3600, client=ip)
        uploads_dir(job_id).mkdir(parents=True)
        return RedirectResponse(f"/new/{job_id}", status_code=303)

    @app.get("/new/{job_id}", response_class=HTMLResponse)
    def wizard(request: Request, job_id: str):
        job = get_job(job_id)
        if job["status"] != "draft":
            return RedirectResponse(f"/jobs/{job_id}", status_code=303)
        return templates.TemplateResponse(request, "new.html", {
            "job_id": job_id, "platforms": PLATFORMS, "references": references(), "presets": presets,
            "retention_max": s.retention_days_max, "retention_default": s.retention_days_default,
            "max_file_gb": s.max_file_gb, "enable_example": s.enable_example and bool(s.reference("example")),
            "draft_hours": s.draft_expiry_hours})

    @app.get("/jobs/{job_id}", response_class=HTMLResponse)
    def job_page(request: Request, job_id: str):
        job = get_job(job_id)
        if job["status"] == "draft":
            return RedirectResponse(f"/new/{job_id}", status_code=303)
        res = runner.job_dir(job_id) / "results"
        files = [{"key": k, "label": v[0], "desc": v[2]} for k, v in RESULT_FILES.items() if has_content(res / v[1])]
        return templates.TemplateResponse(request, "job.html", {"job": job, "files": files})

    @app.get("/jobs/{job_id}/report", response_class=HTMLResponse)
    def report(job_id: str):
        get_job(job_id, "succeeded")
        path = runner.job_dir(job_id) / "results" / "ampflow_report" / "ampliconflow_report.html"
        if not path.is_file():
            raise HTTPException(404, "The report is not available.")
        return FileResponse(path, media_type="text/html",
                            headers={"Content-Security-Policy": REPORT_CSP, "X-Frame-Options": "SAMEORIGIN"})

    @app.get("/jobs/{job_id}/download")
    def download(job_id: str):
        job = get_job(job_id, "succeeded")
        path = runner.job_dir(job_id) / "results.zip"
        if not path.is_file():
            raise HTTPException(404, "The results archive is not available.")
        name = re.sub(r"[^A-Za-z0-9_-]+", "_", job.get("title") or "") or "ampliconflow"
        return FileResponse(path, media_type="application/zip", filename=f"{name}_results.zip")

    @app.get("/jobs/{job_id}/file/{key}")
    def result_file(job_id: str, key: str):
        get_job(job_id, "succeeded")
        if key not in RESULT_FILES:
            raise HTTPException(404, "Unknown file")
        path = runner.job_dir(job_id) / "results" / RESULT_FILES[key][1]
        if not path.is_file():
            raise HTTPException(404, "This file was not produced for this analysis.")
        return FileResponse(path, filename=path.name, media_type="application/octet-stream",
                            content_disposition_type="attachment")

    @app.get("/robots.txt", response_class=PlainTextResponse)
    def robots():
        return "User-agent: *\nDisallow: /\n"

    @app.get("/healthz", response_class=PlainTextResponse)
    def healthz():
        return "ok"

    # ---- API: uploads ---------------------------------------------------------
    @app.put("/api/jobs/{job_id}/files/{name}")
    async def upload(request: Request, job_id: str, name: str):
        require_access(request)
        get_job(job_id, "draft")
        try:
            check_filename(name)
        except InputError as e:
            raise HTTPException(400, str(e))
        d = uploads_dir(job_id)
        used = sum(f["size"] for f in list_uploads(job_id) if f["name"] != name)
        max_file, max_job = int(s.max_file_gb * GB), int(s.max_job_gb * GB)
        declared = int(request.headers.get("content-length") or 0)
        if declared > max_file:
            raise HTTPException(413, f"“{name}” is larger than the {s.max_file_gb:g} GB limit per file.")
        if used + declared > max_job:
            raise HTTPException(413, f"This analysis would exceed the {s.max_job_gb:g} GB limit.")
        if shutil.disk_usage(s.data_dir).free < s.min_free_disk_gb * GB + declared:
            raise HTTPException(503, "The server is out of storage space right now.")
        tmp = d / f".{name}.{secrets.token_hex(4)}.part"
        size = 0
        try:
            with open(tmp, "wb") as fh:
                async for chunk in request.stream():
                    size += len(chunk)
                    if size > max_file or used + size > max_job:
                        raise HTTPException(413, f"“{name}” exceeds the upload limit.")
                    fh.write(chunk)
            read_len = check_fastq_content(tmp, gzipped=name.endswith(".gz"), display_name=name)
        except InputError as e:
            tmp.unlink(missing_ok=True)
            raise HTTPException(400, str(e))
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
        tmp.replace(d / name)
        return {"name": name, "size": size, "read_length": read_len}

    @app.delete("/api/jobs/{job_id}/files/{name}")
    def delete_upload(request: Request, job_id: str, name: str):
        require_access(request)
        get_job(job_id, "draft")
        try:
            check_filename(name)
        except InputError as e:
            raise HTTPException(400, str(e))
        (uploads_dir(job_id) / name).unlink(missing_ok=True)
        return {"ok": True}

    @app.get("/api/jobs/{job_id}/files")
    def files(job_id: str, platform: str = "illumina"):
        get_job(job_id, "draft")
        if platform not in PLATFORMS:
            platform = "illumina"
        up = list_uploads(job_id)
        samples, warnings = detect_samples([f["name"] for f in up], platform)
        return {"files": up, "warnings": warnings,
                "samples": [{"name": x.name, "r1": x.r1, "r2": x.r2} for x in samples]}

    @app.post("/api/jobs/{job_id}/example")
    def example(request: Request, job_id: str):
        require_access(request)
        get_job(job_id, "draft")
        src = s.pipeline_dir / "assets" / "test_data" / "reads" / "illumina"
        if not (s.enable_example and src.is_dir()):
            raise HTTPException(404, "Example data is not available on this server.")
        for f in sorted(src.glob("*.fastq.gz")):
            shutil.copy(f, uploads_dir(job_id) / f.name)
        return {"platform": "illumina", "reference": "example", "primer_mode": "custom",
                "primer_f": "CCTACGGGAGGCAGCAG", "primer_r": "GACTACAGGGTATCTAATCC",
                "types": {"MOCK01": "positive", "BLANK01": "negative", "BLANK02": "negative"},
                "groups": {"SAMPLE_A": "treated", "SAMPLE_C": "treated", "SAMPLE_B": "control"},
                "title": "Example: synthetic 16S V3-V4 data"}

    # ---- API: submit / status / actions -------------------------------------------
    @app.post("/api/jobs/{job_id}/submit")
    async def submit(request: Request, job_id: str):
        require_access(request)
        get_job(job_id, "draft")
        try:
            payload = await request.json()
            if not isinstance(payload, dict):
                raise InputError("Invalid request.")
            run = build_run(payload, [f["name"] for f in list_uploads(job_id)], s, presets)
        except InputError as e:
            raise HTTPException(400, str(e))
        except ValueError:
            raise HTTPException(400, "Invalid request.")
        write_run(runner.job_dir(job_id), run)
        store.update(job_id, status="queued", submitted=time.time(), expires=None,
                     retention=run["retention"], title=run["title"], settings=run["summary"])
        return {"url": f"/jobs/{job_id}"}

    @app.get("/api/jobs/{job_id}")
    def status(job_id: str):
        job = get_job(job_id)
        out = {k: job[k] for k in ("status", "title", "submitted", "started", "finished", "expires",
                                   "retention", "error", "settings")}
        out["now"] = time.time()
        out["queue_position"] = store.queue_position(job_id) if job["status"] == "queued" else 0
        out["steps"] = runner.progress(job_id) if job["status"] != "queued" else []
        out["detail"] = job["detail"] if job["status"] == "failed" else ""
        return out

    @app.post("/api/jobs/{job_id}/cancel")
    def cancel(job_id: str):
        get_job(job_id, "queued", "running")
        runner.cancel(job_id)
        return {"ok": True}

    @app.post("/api/jobs/{job_id}/delete")
    def delete(job_id: str):
        get_job(job_id)
        runner.delete(job_id)
        return {"ok": True}

    return app
