#!/usr/bin/env python3
"""Build the single, validated sample-metadata table used by every downstream step.

Inputs
  --metadata         user TSV (first column = sample id) or a placeholder file
                     named NO_FILE when no metadata was supplied
  --sample-info-b64  base64 TSV produced from the samplesheet:
                     sample <TAB> platform <TAB> control_type

Output (metadata.tsv)
  sample, platform, control_type, <user covariates...>

Rules
  * Sample ids in the user file are sanitized exactly like the samplesheet ids
    ([^A-Za-z0-9._-] -> '_'), so "Soil 1" matches the samplesheet's "Soil 1".
  * control_type is normalised to negative | positive | '' (empty = sample).
    A value in the samplesheet wins over the metadata file.
  * Metadata rows for samples that are not in this run are dropped; run samples
    missing from the metadata get empty covariates. Both are reported.
  * Column names are made R-safe ([^A-Za-z0-9_.] -> '_') so they can be used
    in --da_formula.
"""
from __future__ import annotations

import argparse
import base64
import csv
import io
import os
import re
import sys

RESERVED = {"sample", "platform", "control_type"}


def sanitize_id(s: str) -> str:
    s = s.strip()
    clean = re.sub(r"[^A-Za-z0-9._-]", "_", s)
    if clean.startswith("."):
        clean = "x" + clean
    return clean


def sanitize_col(c: str) -> str:
    c = re.sub(r"[^A-Za-z0-9_.]", "_", c.strip())
    if not c or not re.match(r"[A-Za-z]", c[0]):
        c = "x" + c
    return c


def normalize_control(v: str) -> str:
    s = (v or "").strip().lower()
    if s in ("", "na", "nan", "none", "sample", "no", "false", "0"):
        return ""
    if re.search(r"neg|blank|ntc|no.?template|extraction|kit|water|empty", s):
        return "negative"
    if re.search(r"pos|mock|std|standard|zymo|community", s):
        return "positive"
    raise ValueError("unrecognised control_type %r" % v)


def read_user_metadata(path: str):
    if not path or os.path.basename(path) == "NO_FILE" or not os.path.exists(path) \
            or os.path.getsize(path) == 0:
        return [], {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        text = fh.read()
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines:
        return [], {}
    delim = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else "\t")
    rows = list(csv.reader(lines, delimiter=delim))
    header = [h.strip() for h in rows[0]]
    if len(header) < 1:
        return [], {}
    data = {}
    for r in rows[1:]:
        if not r or not r[0].strip():
            continue
        r = [x.strip() for x in r] + [""] * (len(header) - len(r))
        sid = sanitize_id(r[0])
        if sid in data:
            raise ValueError("metadata: sample %r appears more than once" % r[0])
        data[sid] = dict(zip(header, r))
    return header, data


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--metadata", default=None)
    p.add_argument("--sample-info-b64", required=True)
    p.add_argument("--out", default="metadata.tsv")
    p.add_argument("--report", default="metadata_report.txt")
    a = p.parse_args(argv)

    info_txt = base64.b64decode(a.sample_info_b64).decode("utf-8")
    info = list(csv.DictReader(io.StringIO(info_txt), delimiter="\t"))
    run_samples = [r["sample"] for r in info]

    try:
        header, user = read_user_metadata(a.metadata)
    except ValueError as e:
        sys.exit("ERROR: %s" % e)

    notes = []
    id_col = header[0] if header else None
    ctrl_col = next((h for h in header[1:] if h.strip().lower() in
                     ("control_type", "sample_type", "control")), None)
    covars = [h for h in header[1:] if h != ctrl_col and sanitize_col(h) not in RESERVED]

    out_cols, seen = [], set()
    for h in covars:
        c = sanitize_col(h)
        if c in seen:
            sys.exit("ERROR: metadata columns %r collide after renaming to %r" % (h, c))
        seen.add(c)
        out_cols.append(c)
        if c != h:
            notes.append("column %r renamed to %r" % (h, c))

    rows = []
    for r in info:
        sid = r["sample"]
        u = user.get(sid, {})
        ctrl = r.get("control_type", "")
        if not ctrl and ctrl_col and u.get(ctrl_col):
            try:
                ctrl = normalize_control(u[ctrl_col])
            except ValueError as e:
                sys.exit("ERROR: metadata sample %r: %s" % (sid, e))
        elif ctrl and ctrl_col and u.get(ctrl_col):
            try:
                other = normalize_control(u[ctrl_col])
            except ValueError:
                other = None
            if other != ctrl:
                notes.append("sample %s: control_type %r from samplesheet overrides %r from metadata"
                             % (sid, ctrl, u[ctrl_col]))
        rows.append([sid, r.get("platform", ""), ctrl] + [u.get(h, "") for h in covars])

    missing = [s for s in run_samples if user and s not in user]
    extra = [s for s in user if s not in set(run_samples)]
    if missing:
        notes.append("samples without metadata (covariates left empty): %s" % ", ".join(missing))
    if extra:
        notes.append("metadata rows ignored (not in this run): %s" % ", ".join(extra))
    if user and len(missing) == len(run_samples):
        sys.exit("ERROR: none of the metadata sample ids (first column %r) match the samplesheet "
                 "sample names. First metadata ids: %s" % (id_col, ", ".join(list(user)[:5])))

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "platform", "control_type"] + out_cols)
        w.writerows(rows)

    with open(a.report, "w") as fh:
        fh.write("samples in run       : %d\n" % len(run_samples))
        fh.write("user metadata        : %s\n" % ("yes (%d rows)" % len(user) if user else "none"))
        fh.write("negative controls    : %d\n" % sum(1 for r in rows if r[2] == "negative"))
        fh.write("positive controls    : %d\n" % sum(1 for r in rows if r[2] == "positive"))
        fh.write("covariates           : %s\n" % (", ".join(out_cols) or "none"))
        for n in notes:
            fh.write("NOTE: %s\n" % n)
    for n in notes:
        sys.stderr.write("NOTE: %s\n" % n)

    with open("versions.yml", "w") as fh:
        fh.write("PREPARE_METADATA:\n  python: %s\n" % sys.version.split()[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
