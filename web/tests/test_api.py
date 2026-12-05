import gzip
import io
import time
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from ampweb.config import Settings
from ampweb.main import create_app

PIPELINE = Path(__file__).resolve().parents[2]


def fastq_gz(n=3):
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb") as fh:
        for i in range(n):
            fh.write(f"@r{i}\nACGTACGT\n+\nIIIIIIII\n".encode())
    return buf.getvalue()


def make(tmp_path, **kw):
    s = Settings(data_dir=tmp_path, pipeline_dir=PIPELINE, nextflow="/bin/false", secret_key="k", **kw)
    from ampweb.config import load_settings  # noqa: F401  (references added below)
    from ampweb.config import Reference
    mock = PIPELINE / "assets/test_data/db/mock_16s_train.fa.gz"
    s.references = [Reference(id="example", label="mock", marker="16S", fasta=str(mock))]
    app = create_app(s)
    return TestClient(app), app


def new_job(c):
    r = c.post("/new", follow_redirects=False)
    assert r.status_code == 303, r.text
    return r.headers["location"].rsplit("/", 1)[1]


def test_upload_and_validation(tmp_path):
    c, _ = make(tmp_path)
    with c:
        job = new_job(c)
        assert c.put(f"/api/jobs/{job}/files/S1_R1.fastq.gz", content=fastq_gz()).status_code == 200
        assert c.put(f"/api/jobs/{job}/files/S1_R2.fastq.gz", content=fastq_gz()).status_code == 200
        bad = c.put(f"/api/jobs/{job}/files/bad_R1.fastq.gz", content=b"garbage")
        assert bad.status_code == 400 and "could not be read" in bad.json()["error"]
        # traversal attempts never reach the filesystem
        for name in ["..%2F..%2Fx.fastq", ".x.fastq", "x.sh"]:
            assert c.put(f"/api/jobs/{job}/files/{name}", content=fastq_gz()).status_code in (400, 404)
        data = c.get(f"/api/jobs/{job}/files").json()
        assert [f["name"] for f in data["files"]] == ["S1_R1.fastq.gz", "S1_R2.fastq.gz"]
        assert data["samples"] == [{"name": "S1", "r1": ["S1_R1.fastq.gz"], "r2": ["S1_R2.fastq.gz"]}]
        assert not list((tmp_path / "jobs" / job / "uploads").glob(".*part"))


def test_size_limit(tmp_path):
    c, _ = make(tmp_path, max_file_gb=0.000001)          # ~1 kB
    with c:
        job = new_job(c)
        r = c.put(f"/api/jobs/{job}/files/big_R1.fastq.gz", content=b"x" * 5000)
        assert r.status_code == 413


def test_unknown_and_malformed_job_ids(tmp_path):
    c, _ = make(tmp_path)
    with c:
        assert c.get("/jobs/short").status_code == 404
        assert c.get("/api/jobs/" + "A" * 24).status_code == 404


def test_submit_queues_and_page_states(tmp_path):
    c, app = make(tmp_path)
    with c:
        job = new_job(c)
        for r in (1, 2):
            c.put(f"/api/jobs/{job}/files/S1_R{r}.fastq.gz", content=fastq_gz())
        payload = {"platform": "illumina", "reference": "example", "primer_mode": "none",
                   "samples": [{"name": "S1", "r1": ["S1_R1.fastq.gz"], "r2": ["S1_R2.fastq.gz"], "type": "sample"}]}
        r = c.post(f"/api/jobs/{job}/submit", json=payload)
        assert r.status_code == 200, r.text
        d = tmp_path / "jobs" / job
        assert (d / "samplesheet.csv").read_text().startswith("sample,platform")
        # a second submit is refused
        assert c.post(f"/api/jobs/{job}/submit", json=payload).status_code == 409
        # nextflow=/bin/false -> the runner marks the job failed
        for _ in range(30):
            st = c.get(f"/api/jobs/{job}").json()["status"]
            if st == "failed":
                break
            time.sleep(0.5)
        assert st == "failed"
        page = c.get(f"/jobs/{job}")
        assert page.status_code == 200 and "Stopped with an error" in page.text
        assert page.headers["referrer-policy"] == "no-referrer"
        assert c.get(f"/jobs/{job}/report").status_code == 409
        c.post(f"/api/jobs/{job}/delete")
        time.sleep(0.5)
        assert c.get(f"/jobs/{job}").status_code == 404
        assert not d.exists()


def test_submit_validation_message(tmp_path):
    c, _ = make(tmp_path)
    with c:
        job = new_job(c)
        r = c.post(f"/api/jobs/{job}/submit", json={"platform": "illumina", "reference": "example",
                                                     "primer_mode": "none", "samples": []})
        assert r.status_code == 400 and "Upload files" in r.json()["error"]


def test_access_code_and_rate_limit(tmp_path):
    c, _ = make(tmp_path, access_code="pilot2026", jobs_per_ip_per_hour=2)
    with c:
        assert c.post("/new", follow_redirects=False).status_code == 403
        c.post("/access", data={"code": "wrong"}, follow_redirects=False)
        assert c.post("/new", follow_redirects=False).status_code == 403
        c.post("/access", data={"code": "pilot2026"}, follow_redirects=False)
        assert c.post("/new", follow_redirects=False).status_code == 303
        assert c.post("/new", follow_redirects=False).status_code == 303
        assert c.post("/new", follow_redirects=False).status_code == 429


def test_expired_drafts_are_deleted(tmp_path):
    c, app = make(tmp_path)
    with c:
        job = new_job(c)
        app.state.store.update(job, expires=time.time() - 1)
        assert app.state.runner.cleanup() == 1
        assert not (tmp_path / "jobs" / job).exists()
        assert c.get(f"/jobs/{job}").status_code == 404
