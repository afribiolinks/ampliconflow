"""Uploaded files → samples → pipeline inputs (samplesheet, metadata, params).

Everything a user types or uploads is validated here before it is written
into files the pipeline reads. The pipeline validates again on its own.
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

from .config import Settings

FASTQ_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,200}\.(fastq|fq)(\.gz)?$")
SAMPLE_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$")
GROUP_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9 ._-]{0,39}$")
IUPAC_RE = re.compile(r"^[ACGTURYSWKMBDHVN]{8,60}$")
EXT_RE = re.compile(r"\.(fastq|fq)(\.gz)?$", re.I)
# <base><sep>R1/R2/1/2[_001].fastq.gz   e.g. S01_L001_R1_001.fastq.gz, S01_1.fq.gz, S01.R2.fastq
PAIR_RE = re.compile(r"^(?P<base>.+?)[._-](?P<read>R?[12])(?:_00\d)?\.(?:fastq|fq)(?:\.gz)?$", re.I)
LANE_RE = re.compile(r"_L\d{3}$")
ILLUMINA_S_RE = re.compile(r"_S\d+$")

PLATFORMS = {"illumina": "Illumina paired-end", "pacbio": "PacBio HiFi", "ont": "Oxford Nanopore"}
SAMPLE_TYPES = {"sample": "", "negative": "negative", "positive": "positive"}


class InputError(ValueError):
    """A problem the user can fix; the message is shown to them as-is."""


# ---------------------------------------------------------------------------
# Uploaded files
# ---------------------------------------------------------------------------
def check_filename(name: str) -> str:
    if not FASTQ_NAME_RE.match(name or ""):
        raise InputError(
            f"“{name}” is not accepted. Files must be FASTQ (.fastq, .fq, optionally .gz) and the "
            "name may only contain letters, digits, '.', '_' and '-'.")
    return name


def check_fastq_content(path: Path, gzipped: bool | None = None, display_name: str | None = None) -> int:
    """Check the first records look like FASTQ; return the read length of the first read."""
    if gzipped is None:
        gzipped = path.name.endswith(".gz")
    shown = display_name or path.name
    opener = gzip.open if gzipped else open
    try:
        with opener(path, "rt", errors="strict") as fh:
            lines = [fh.readline().rstrip("\r\n") for _ in range(8)]
    except (OSError, EOFError, UnicodeDecodeError, gzip.BadGzipFile):
        raise InputError(f"“{shown}” could not be read — is it a valid (gzipped) FASTQ file?")
    if not lines[0]:
        raise InputError(f"“{shown}” is empty.")
    head, seq, plus, qual = lines[:4]
    if not head.startswith("@") or not plus.startswith("+") or len(seq) != len(qual) or not seq:
        raise InputError(f"“{shown}” does not look like a FASTQ file (expected @header / sequence / + / quality).")
    if not re.fullmatch(r"[ACGTNacgtn.-]+", seq):
        raise InputError(f"“{shown}” contains unexpected characters in the first read sequence.")
    return len(seq)


@dataclass
class DetectedSample:
    name: str
    r1: list[str] = field(default_factory=list)
    r2: list[str] = field(default_factory=list)


def clean_sample_name(base: str) -> str:
    base = LANE_RE.sub("", base)
    base = ILLUMINA_S_RE.sub("", base)
    name = re.sub(r"[^A-Za-z0-9._-]", "_", base).strip("._-") or "sample"
    if not name[0].isalnum():
        name = "S" + name
    return name[:64]


def detect_samples(files: list[str], platform: str) -> tuple[list[DetectedSample], list[str]]:
    """Group uploaded file names into samples. Returns (samples, warnings)."""
    samples: dict[str, DetectedSample] = {}
    warnings: list[str] = []
    for f in sorted(files):
        if platform == "illumina":
            m = PAIR_RE.match(f)
            if not m:
                warnings.append(f"“{f}”: cannot tell whether this is read 1 or read 2 "
                                "(expected …_R1… / …_R2… or …_1 / …_2 in the name).")
                continue
            s = samples.setdefault(clean_sample_name(m["base"]), DetectedSample(clean_sample_name(m["base"])))
            (s.r1 if m["read"].upper().endswith("1") else s.r2).append(f)
        else:
            base = EXT_RE.sub("", f)
            s = samples.setdefault(clean_sample_name(base), DetectedSample(clean_sample_name(base)))
            s.r1.append(f)
    out = []
    for s in samples.values():
        if platform == "illumina" and len(s.r1) != len(s.r2):
            warnings.append(f"Sample “{s.name}”: {len(s.r1)} read-1 file(s) but {len(s.r2)} read-2 file(s).")
        out.append(s)
    return out, warnings


# ---------------------------------------------------------------------------
# Primer presets (shared with the pipeline)
# ---------------------------------------------------------------------------
def load_presets(pipeline_dir: Path) -> list[dict]:
    path = pipeline_dir / "assets" / "primer_presets.tsv"
    if not path.exists():
        return []
    lines = [l for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]
    rows = list(csv.DictReader(lines, delimiter="\t"))
    return [r for r in rows if r.get("primer_set")]


# ---------------------------------------------------------------------------
# Submission → pipeline inputs
# ---------------------------------------------------------------------------
def _int(v, name, lo, hi):
    try:
        i = int(v)
    except (TypeError, ValueError):
        raise InputError(f"{name} must be a whole number.")
    if not lo <= i <= hi:
        raise InputError(f"{name} must be between {lo} and {hi}.")
    return i


def build_run(payload: dict, uploaded: list[str], settings: Settings, presets: list[dict]) -> dict:
    """Validate the form and return {'samplesheet': str, 'metadata': str|None, 'params': dict, 'summary': dict}."""
    platform = payload.get("platform")
    if platform not in PLATFORMS:
        raise InputError("Choose the sequencing platform.")

    ref = settings.reference(str(payload.get("reference", "")))
    if ref is None or not ref.available:
        raise InputError("Choose a reference database (if none is listed, the server has none installed yet).")
    marker = ref.marker.upper()

    mode = payload.get("primer_mode", "preset")
    primer_params: dict = {}
    primer_label = ""
    if mode == "preset":
        name = str(payload.get("primer_set", ""))
        preset = next((p for p in presets if p["primer_set"] == name), None)
        if preset is None or name == "no_primers":
            raise InputError("Choose the primer pair you used.")
        primer_params = {"primer_set": name}
        primer_label = name
    elif mode == "custom":
        f = str(payload.get("primer_f", "")).strip().upper().replace(" ", "")
        r = str(payload.get("primer_r", "")).strip().upper().replace(" ", "")
        if not IUPAC_RE.match(f) or not IUPAC_RE.match(r):
            raise InputError("Custom primers must be 8–60 letters of DNA code (A C G T and IUPAC codes such as N, R, Y).")
        primer_params = {"primer_f": f, "primer_r": r}
        primer_label = f"{f} / {r}"
    elif mode == "none":
        primer_params = {"primer_set": "no_primers"}
        primer_label = "primers already removed"
    else:
        raise InputError("Choose how primers should be handled.")

    rows = payload.get("samples") or []
    if not isinstance(rows, list) or not rows:
        raise InputError("Upload files and check the sample table before starting.")
    up = set(uploaded)
    used: set[str] = set()
    names: set[str] = set()
    sheet = io.StringIO()
    w = csv.writer(sheet, lineterminator="\n")
    w.writerow(["sample", "platform", "fastq_1", "fastq_2", "control_type"])
    meta_rows = []
    n_samples = 0
    for i, s in enumerate(rows, 1):
        name = str(s.get("name", "")).strip()
        if not SAMPLE_NAME_RE.match(name):
            raise InputError(f"Row {i}: sample name “{name}” — use 1–64 letters, digits, '.', '_' or '-', starting with a letter or digit.")
        if name.lower() in names:
            raise InputError(f"Sample name “{name}” is used twice.")
        names.add(name.lower())
        stype = s.get("type", "sample")
        if stype not in SAMPLE_TYPES:
            raise InputError(f"Sample “{name}”: unknown sample type.")
        group = str(s.get("group", "") or "").strip()
        if group and not GROUP_RE.match(group):
            raise InputError(f"Sample “{name}”: group “{group}” — use up to 40 letters, digits, spaces, '.', '_' or '-'.")
        r1 = [str(x) for x in s.get("r1") or []]
        r2 = [str(x) for x in s.get("r2") or []]
        for fn in r1 + r2:
            if fn not in up:
                raise InputError(f"Sample “{name}”: file “{fn}” was not uploaded.")
            if fn in used:
                raise InputError(f"File “{fn}” is assigned to more than one sample.")
            used.add(fn)
        if not r1:
            raise InputError(f"Sample “{name}” has no files.")
        if platform == "illumina":
            if len(r1) != len(r2):
                raise InputError(f"Sample “{name}” needs one read-2 file for every read-1 file.")
            for a, b in zip(sorted(r1), sorted(r2)):
                w.writerow([name, platform, f"uploads/{a}", f"uploads/{b}", SAMPLE_TYPES[stype]])
        else:
            if r2:
                raise InputError(f"Sample “{name}”: long-read samples have a single file per lane.")
            for a in sorted(r1):
                w.writerow([name, platform, f"uploads/{a}", "", SAMPLE_TYPES[stype]])
        meta_rows.append((name, group))
        n_samples += stype == "sample"
    unused = up - used
    if unused:
        raise InputError("These uploaded files are not assigned to a sample: " + ", ".join(sorted(unused)[:5])
                         + (" …" if len(unused) > 5 else "") + ". Remove them or add them to a sample.")
    if n_samples == 0:
        raise InputError("At least one row must be a real sample (not a control).")

    groups = {}
    for (name, group), s in zip(meta_rows, rows):
        if group and s.get("type", "sample") == "sample":
            groups.setdefault(group, 0)
            groups[group] += 1
    compare = bool(payload.get("compare_groups"))
    if compare:
        big = [g for g, n in groups.items() if n >= 2]
        if len(big) < 2:
            raise InputError("Comparing groups needs at least two groups with two or more samples each.")

    retention = _int(payload.get("retention_days", settings.retention_days_default),
                     "Keep results for", 1, settings.retention_days_max)
    title = str(payload.get("title", "") or "").strip()[:80]
    title = re.sub(r"[\x00-\x1f<>]", "", title)

    params = {
        "input": "samplesheet.csv",
        "outdir": "results",
        "marker": marker,
        **primer_params,
        "remove_contaminants": bool(payload.get("remove_contaminants")),
        "exclude_controls": bool(payload.get("exclude_controls", True)),
        "run_diffabund": compare,
        "max_cpus": settings.max_cpus,
        "max_memory": settings.max_memory,
    }
    key = {"16S": "16s", "ITS": "its"}.get(marker, "custom")
    params[f"ref_fasta_{key}"] = ref.fasta
    params[f"ref_addspecies_{key}"] = ref.species if ref.species and Path(ref.species).is_file() else ""
    if compare:
        params["da_formula"] = "~ group"
    if platform == "illumina":
        adv = payload.get("advanced") or {}
        params["trunc_len_f"] = _int(adv.get("trunc_len_f", 0) or 0, "Forward truncation length", 0, 600)
        params["trunc_len_r"] = _int(adv.get("trunc_len_r", 0) or 0, "Reverse truncation length", 0, 600)

    metadata = None
    if groups:
        params["metadata"] = "metadata.tsv"
        mbuf = io.StringIO()
        mw = csv.writer(mbuf, delimiter="\t", lineterminator="\n")
        mw.writerow(["sample", "group"])
        for name, group in meta_rows:
            mw.writerow([name, group])
        metadata = mbuf.getvalue()

    summary = {
        "platform": PLATFORMS[platform], "reference": ref.label, "primers": primer_label,
        "samples": len(rows), "controls": len(rows) - n_samples, "groups": sorted(groups),
        "compare_groups": compare, "retention_days": retention, "title": title,
    }
    return {"samplesheet": sheet.getvalue(), "metadata": metadata, "params": params,
            "summary": summary, "retention": retention, "title": title}


def write_run(job_dir: Path, run: dict) -> None:
    (job_dir / "samplesheet.csv").write_text(run["samplesheet"])
    if run["metadata"]:
        (job_dir / "metadata.tsv").write_text(run["metadata"])
    (job_dir / "params.json").write_text(json.dumps(run["params"], indent=2))
