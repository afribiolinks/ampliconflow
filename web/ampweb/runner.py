"""Background worker: runs queued jobs with Nextflow, tracks progress, cleans up.

One thread, started with the web app. Jobs run as separate Nextflow processes
(own process group, own work directory) so they can be cancelled cleanly.
"""
from __future__ import annotations

import csv
import glob
import logging
import os
import re
import shutil
import signal
import subprocess
import threading
import time
import zipfile
from pathlib import Path

from .config import Settings
from .db import JobStore

log = logging.getLogger("ampweb.runner")

# Friendly progress steps → pipeline processes
STEPS = [
    ("Checking samples and metadata", ["PREPARE_METADATA"]),
    ("Merging and quality-checking reads", ["CAT_FASTQ_PE", "CAT_FASTQ_SE", "FASTP_PE"]),
    ("Removing primers", ["CUTADAPT_PRIMER_PE", "CUTADAPT_PRIMER_SE", "VSEARCH_FASTQ_FILTER"]),
    ("Finding sequence variants", ["DADA2_ILLUMINA", "DADA2_PACBIO", "VSEARCH_DENOISE"]),
    ("Combining samples and removing chimeras", ["MERGE_ASV_TABLES", "VSEARCH_UCHIME_REF", "FILTER_CHIMERA_REF"]),
    ("Naming the organisms (taxonomy)", ["TAXONOMY_DADA2", "TAXONOMY_SINTAX", "TAXONOMY_BLAST_LCA"]),
    ("Screening for contamination", ["DECONTAM", "FINALIZE_TABLE"]),
    ("Building the phylogenetic tree", ["MAFFT", "FASTTREE", "IQTREE"]),
    ("Diversity and group comparison", ["DIVERSITY", "ANCOMBC2"]),
    ("Writing the report", ["MULTIQC_FASTQ", "AMPFLOW_REPORT", "COLLECT_VERSIONS"]),
]
STEP_OF = {p: label for label, procs in STEPS for p in procs}

# Pipeline error text → advice a non-specialist can act on
ADVICE = [
    (r"No reads survived quality filtering|No PacBio reads survived",
     "No reads passed the quality filter. If you set truncation lengths under Advanced options, "
     "try leaving them empty; otherwise the reads may be of very low quality."),
    (r"No read pairs merged|No pairs merged",
     "Read 1 and read 2 could not be joined. The fragment is probably longer than the two reads "
     "together can cover, or the truncation lengths under Advanced options are too short."),
    (r"no ASVs were produced|produced zero ASVs|no OTUs with size|no zOTUs",
     "No sequence variants were found. Most often the primer pair does not match the one used for "
     "sequencing (so all reads are discarded at primer removal), or there are too few reads."),
    (r"Unknown primer_set|contains non-IUPAC",
     "There is a problem with the primer settings. Check the primer pair you selected."),
    (r"exceeds available (memory|CPUs)|OutOfMemory|exit status 137|exitStatus=137",
     "The server ran out of memory for this dataset. Please contact the administrator."),
    (r"Reference database not found|non-empty reference",
     "The reference database is missing on the server. Please contact the administrator."),
    (r"does not look like a FASTQ|FASTQ file not found",
     "One of the uploaded files is not a readable FASTQ file."),
]


def friendly_error(text: str) -> str:
    for pattern, advice in ADVICE:
        if re.search(pattern, text, re.I):
            return advice
    return ("The analysis stopped with an error. The technical details below can help the "
            "administrator find the cause.")


def error_excerpt(log_text: str, limit: int = 4000) -> str:
    """The most useful part of a Nextflow log: the ERROR block and the task's stderr."""
    i = log_text.find("ERROR ~")
    if i < 0:
        return log_text[-limit:]
    block = log_text[i:]
    # drop absolute host paths from what users see
    block = re.sub(r"/[^\s'\"]*/jobs/[A-Za-z0-9_-]+/", "", block)
    return block[:limit]


class Runner:
    def __init__(self, settings: Settings, store: JobStore):
        self.s = settings
        self.store = store
        self.procs: dict[str, subprocess.Popen] = {}
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self._last_cleanup = 0.0
        self._lock = threading.RLock()            # guards self.procs (runner thread + request threads)

    # ---- lifecycle -----------------------------------------------------
    def start(self) -> None:
        # jobs that were running when the server stopped: resume them
        for job in self.store.with_status("running"):
            self.store.update(job["id"], status="queued", resume=1, pid=None)
        self._thread = threading.Thread(target=self._loop, name="ampweb-runner", daemon=True)
        self._thread.start()

    def stop(self) -> None:
        self._stop.set()
        with self._lock:
            items = list(self.procs.items())
        for job_id, p in items:
            self._terminate(p)
            self.store.update(job_id, status="queued", resume=1, pid=None)

    def job_dir(self, job_id: str) -> Path:
        return self.s.jobs_dir / job_id

    # ---- main loop -----------------------------------------------------
    def _loop(self) -> None:
        while not self._stop.is_set():
            try:
                self._reap()
                self._launch()
                if time.time() - self._last_cleanup > 300:
                    self.cleanup()
                    self._last_cleanup = time.time()
            except Exception:                      # never let the worker die
                log.exception("runner loop error")
            self._stop.wait(2)

    def _launch(self) -> None:
        with self._lock:
            free = self.s.max_concurrent_jobs - len(self.procs)
        for job in self.store.with_status("queued")[:max(0, free)]:
            self._start_job(job)

    def _start_job(self, job: dict) -> None:
        d = self.job_dir(job["id"])
        cmd = [self.s.nextflow, "run", str(self.s.pipeline_dir),
               "-profile", self.s.profile,
               "-params-file", "params.json",
               "-work-dir", "work",
               "-ansi-log", "false"]
        if job.get("resume"):
            cmd.append("-resume")
        if self.s.demo_mode:
            cmd.append("-stub-run")
        cmd += list(self.s.extra_nextflow_args)
        env = dict(os.environ, NXF_ANSI_LOG="false", NXF_DISABLE_CHECK_LATEST="true")
        logf = open(d / "run.log", "ab")
        try:
            p = subprocess.Popen(cmd, cwd=d, stdout=logf, stderr=subprocess.STDOUT,
                                 stdin=subprocess.DEVNULL, env=env, start_new_session=True)
        except OSError as e:
            logf.close()
            self.store.update(job["id"], status="failed", finished=time.time(),
                              error="The analysis could not be started on the server.",
                              detail=str(e), expires=time.time() + self.s.failed_expiry_days * 86400)
            return
        logf.close()
        with self._lock:
            self.procs[job["id"]] = p
        self.store.update(job["id"], status="running", started=job.get("started") or time.time(), pid=p.pid)
        log.info("started job %s (pid %s)", job["id"], p.pid)

    def _reap(self) -> None:
        with self._lock:
            items = list(self.procs.items())
        for job_id, p in items:
            rc = p.poll()
            if rc is None:
                continue
            with self._lock:
                if self.procs.get(job_id) is not p:
                    continue
                del self.procs[job_id]
            job = self.store.get(job_id)
            if job is None or job["status"] != "running":
                continue                                # cancelled or deleted meanwhile
            d = self.job_dir(job_id)
            report = d / "results" / "ampflow_report" / "ampliconflow_report.html"
            now = time.time()
            if rc == 0 and report.exists():
                self._package(d)
                self.store.update(job_id, status="succeeded", finished=now, pid=None,
                                  expires=now + job["retention"] * 86400)
            else:
                text = (d / "run.log").read_text(errors="replace") if (d / "run.log").exists() else ""
                self.store.update(job_id, status="failed", finished=now, pid=None,
                                  error=friendly_error(text), detail=error_excerpt(text),
                                  expires=now + self.s.failed_expiry_days * 86400)
            self._drop_work(d)
            log.info("job %s finished with exit code %s", job_id, rc)

    # ---- results ---------------------------------------------------------
    def _package(self, d: Path) -> None:
        res = d / "results"
        tmp = d / "results.zip.part"
        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
            for f in sorted(res.rglob("*")):
                if f.is_file():
                    z.write(f, Path("ampliconflow_results") / f.relative_to(res))
            for extra in ("samplesheet.csv", "metadata.tsv", "params.json"):
                if (d / extra).exists():
                    z.write(d / extra, Path("ampliconflow_results") / "inputs" / extra)
        tmp.rename(d / "results.zip")

    def _drop_work(self, d: Path) -> None:
        # intermediate files can be many GB; results are already published
        shutil.rmtree(d / "work", ignore_errors=True)

    # ---- user actions ------------------------------------------------------
    def _terminate(self, p: subprocess.Popen) -> None:
        try:
            os.killpg(p.pid, signal.SIGTERM)       # Nextflow stops its tasks on SIGTERM
            p.wait(timeout=60)
        except (ProcessLookupError, subprocess.TimeoutExpired):
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass

    def cancel(self, job_id: str) -> None:
        job = self.store.get(job_id)
        if not job or job["status"] not in ("queued", "running"):
            return
        self.store.update(job_id, status="cancelled", finished=time.time(),
                          expires=time.time() + self.s.failed_expiry_days * 86400)
        with self._lock:
            p = self.procs.pop(job_id, None)
        d = self.job_dir(job_id)

        def _stop_and_clean():
            if p:
                self._terminate(p)
            self._drop_work(d)
        threading.Thread(target=_stop_and_clean, daemon=True).start()

    def delete(self, job_id: str) -> None:
        job = self.store.get(job_id)
        if not job or job["status"] == "deleted":
            return
        with self._lock:
            p = self.procs.pop(job_id, None)
        self.store.update(job_id, status="deleted", settings={}, detail="", expires=None)
        d = self.job_dir(job_id)

        def _stop_and_remove():
            if p:
                self._terminate(p)
            shutil.rmtree(d, ignore_errors=True)
        threading.Thread(target=_stop_and_remove, daemon=True).start()

    def cleanup(self) -> int:
        n = 0
        for job in self.store.expired(time.time()):
            shutil.rmtree(self.job_dir(job["id"]), ignore_errors=True)
            self.store.update(job["id"], status="deleted", settings={}, detail="", expires=None)
            n += 1
        if n:
            log.info("deleted %d expired job(s)", n)
        return n

    # ---- progress ------------------------------------------------------------
    def progress(self, job_id: str) -> list[dict]:
        d = self.job_dir(job_id)
        submitted: dict[str, int] = {}
        done: dict[str, int] = {}
        failed: set[str] = set()
        logp = d / "run.log"
        if logp.exists():
            for m in re.finditer(r"Submitted process > (\w+)", logp.read_text(errors="replace")):
                submitted[m[1]] = submitted.get(m[1], 0) + 1
        for tf in glob.glob(str(d / "results" / "pipeline_info" / "trace_*.txt")):
            with open(tf, newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    proc = (row.get("name") or "").split(" (")[0].split(":")[-1]
                    st = row.get("status", "")
                    if st in ("COMPLETED", "CACHED"):
                        done[proc] = done.get(proc, 0) + 1
                        if st == "CACHED":
                            submitted[proc] = max(submitted.get(proc, 0), done[proc])
                    elif st in ("FAILED", "ABORTED"):
                        failed.add(proc)
        job = self.store.get(job_id) or {}
        finished = job.get("status") in ("succeeded", "failed", "cancelled")
        steps = []
        seen_later = False
        for label, procs in reversed(STEPS):
            sub = sum(submitted.get(p, 0) for p in procs)
            dn = sum(done.get(p, 0) for p in procs)
            if any(p in failed for p in procs):
                state = "failed"
            elif sub == 0:
                state = "skipped" if finished else "pending"
            elif dn >= sub and (finished or seen_later):
                state = "done"
            else:
                state = "running" if not finished else ("done" if dn >= sub else "stopped")
            if sub:
                seen_later = True
            steps.append({"label": label, "state": state})
        steps.reverse()
        return steps
