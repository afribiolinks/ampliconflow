"""Server configuration, read once from a TOML file (AMPWEB_CONFIG) with defaults."""
from __future__ import annotations

import os
import tomllib
from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class Reference:
    id: str
    label: str
    marker: str              # 16S | ITS | any custom label
    fasta: str
    species: str = ""

    @property
    def available(self) -> bool:
        return bool(self.fasta) and Path(self.fasta).is_file()


@dataclass
class Settings:
    site_name: str = "ampliconflow"
    data_dir: Path = Path("data")
    pipeline_dir: Path = Path(__file__).resolve().parents[2]
    nextflow: str = "nextflow"
    profile: str = "docker"
    demo_mode: bool = False                 # run the pipeline with -stub-run (placeholder results)
    extra_nextflow_args: list[str] = field(default_factory=list)
    max_concurrent_jobs: int = 1
    retention_days_default: int = 3
    retention_days_max: int = 3
    draft_expiry_hours: int = 24
    failed_expiry_days: int = 1
    max_file_gb: float = 5.0
    max_job_gb: float = 50.0
    min_free_disk_gb: float = 20.0
    max_cpus: int = 8
    max_memory: str = "32.GB"
    access_code: str = ""                   # optional shared code for a closed pilot
    secret_key: str = ""                    # signs the access cookie; set it in production
    contact: str = ""                       # shown on error pages and in the footer
    jobs_per_ip_per_hour: int = 20
    trust_proxy: bool = False               # use X-Forwarded-For (only behind your own reverse proxy)
    enable_example: bool = True             # "try with example data" button (bundled test reads + mock database)
    references: list[Reference] = field(default_factory=list)

    def reference(self, ref_id: str) -> Reference | None:
        return next((r for r in self.references if r.id == ref_id), None)

    @property
    def db_path(self) -> Path:
        return self.data_dir / "ampweb.sqlite3"

    @property
    def jobs_dir(self) -> Path:
        return self.data_dir / "jobs"


def load_settings(path: str | os.PathLike | None = None) -> Settings:
    path = path or os.environ.get("AMPWEB_CONFIG")
    raw: dict = {}
    if path:
        with open(path, "rb") as fh:
            raw = tomllib.load(fh)
    refs = [Reference(**r) for r in raw.pop("references", [])]
    s = Settings(**{k: v for k, v in raw.items() if k in Settings.__dataclass_fields__})
    s.references = refs
    s.data_dir = Path(s.data_dir).resolve()
    s.pipeline_dir = Path(s.pipeline_dir).resolve()
    if not s.secret_key:
        s.secret_key = os.environ.get("AMPWEB_SECRET_KEY", "")
    if not s.secret_key:
        key_file = s.data_dir / ".secret_key"
        s.data_dir.mkdir(parents=True, exist_ok=True)
        if not key_file.exists():
            key_file.write_text(os.urandom(32).hex())
            key_file.chmod(0o600)
        s.secret_key = key_file.read_text().strip()
    if s.enable_example:
        mock = s.pipeline_dir / "assets" / "test_data" / "db" / "mock_16s_train.fa.gz"
        if mock.is_file() and not s.reference("example"):
            s.references.append(Reference(id="example", label="Example mock database (only for the example data)",
                                          marker="16S", fasta=str(mock)))
    s.retention_days_max = max(1, s.retention_days_max)
    s.retention_days_default = min(max(1, s.retention_days_default), s.retention_days_max)
    return s
