"""Tiny SQLite job store (one table). Thread-safe through a single lock."""
from __future__ import annotations

import json
import sqlite3
import threading
import time
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS jobs (
    id         TEXT PRIMARY KEY,
    status     TEXT NOT NULL,          -- draft queued running succeeded failed cancelled deleted
    title      TEXT DEFAULT '',
    created    REAL NOT NULL,
    submitted  REAL,
    started    REAL,
    finished   REAL,
    expires    REAL,
    retention  INTEGER DEFAULT 3,
    settings   TEXT DEFAULT '{}',
    error      TEXT DEFAULT '',
    detail     TEXT DEFAULT '',
    resume     INTEGER DEFAULT 0,
    pid        INTEGER,
    client     TEXT DEFAULT ''
);
CREATE INDEX IF NOT EXISTS jobs_status ON jobs(status);
"""

FIELDS = ("id", "status", "title", "created", "submitted", "started", "finished", "expires",
          "retention", "settings", "error", "detail", "resume", "pid", "client")


class JobStore:
    def __init__(self, path: Path):
        path.parent.mkdir(parents=True, exist_ok=True)
        self._con = sqlite3.connect(str(path), check_same_thread=False, isolation_level=None)
        self._con.row_factory = sqlite3.Row
        self._lock = threading.Lock()
        with self._lock:
            self._con.executescript(SCHEMA)
            self._con.execute("PRAGMA journal_mode=WAL")

    def _row(self, r):
        if r is None:
            return None
        d = dict(r)
        d["settings"] = json.loads(d.get("settings") or "{}")
        return d

    def create(self, job_id: str, expires: float, client: str = "") -> dict:
        now = time.time()
        with self._lock:
            self._con.execute(
                "INSERT INTO jobs (id, status, created, expires, client) VALUES (?, 'draft', ?, ?, ?)",
                (job_id, now, expires, client))
        return self.get(job_id)

    def get(self, job_id: str) -> dict | None:
        with self._lock:
            return self._row(self._con.execute("SELECT * FROM jobs WHERE id = ?", (job_id,)).fetchone())

    def update(self, job_id: str, **fields) -> None:
        if not fields:
            return
        bad = set(fields) - set(FIELDS)
        if bad:
            raise ValueError("unknown job fields: %s" % bad)
        if "settings" in fields and not isinstance(fields["settings"], str):
            fields["settings"] = json.dumps(fields["settings"])
        cols = ", ".join("%s = ?" % k for k in fields)
        with self._lock:
            self._con.execute("UPDATE jobs SET %s WHERE id = ?" % cols, (*fields.values(), job_id))

    def with_status(self, *statuses: str) -> list[dict]:
        q = "SELECT * FROM jobs WHERE status IN (%s) ORDER BY submitted, created" % ",".join("?" * len(statuses))
        with self._lock:
            return [self._row(r) for r in self._con.execute(q, statuses).fetchall()]

    def expired(self, now: float) -> list[dict]:
        with self._lock:
            return [self._row(r) for r in self._con.execute(
                "SELECT * FROM jobs WHERE status NOT IN ('deleted', 'queued', 'running') "
                "AND expires IS NOT NULL AND expires < ?", (now,)).fetchall()]

    def count_recent_from(self, client: str, since: float) -> int:
        with self._lock:
            return self._con.execute("SELECT COUNT(*) FROM jobs WHERE client = ? AND created > ?",
                                     (client, since)).fetchone()[0]

    def queue_position(self, job_id: str) -> int:
        with self._lock:
            rows = self._con.execute(
                "SELECT id FROM jobs WHERE status = 'queued' ORDER BY submitted").fetchall()
        ids = [r[0] for r in rows]
        return ids.index(job_id) + 1 if job_id in ids else 0
