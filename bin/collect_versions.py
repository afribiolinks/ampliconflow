#!/usr/bin/env python3
"""Merge the per-process versions.yml files into one pipeline version manifest."""
from __future__ import annotations

import argparse
import datetime
import glob
import re


def parse_simple_yaml(path):
    """Parse the two-level 'KEY:\\n  tool: version' YAML emitted by our tasks."""
    out = {}
    top = None
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            if not line.startswith(" ") and line.rstrip().endswith(":"):
                top = line.strip()[:-1]
                out.setdefault(top, {})
            elif line.startswith(" ") and top is not None:
                m = re.match(r"^\s+([A-Za-z0-9_.-]+)\s*:\s*(.*)$", line)
                if m:
                    out[top][m.group(1)] = m.group(2).strip().strip("'\"")
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--glob", default="versions.yml")
    p.add_argument("--nextflow-version", default="unknown")
    p.add_argument("--pipeline-version", default="unknown")
    p.add_argument("--out", default="pipeline_versions.yml")
    args = p.parse_args()

    merged = {}
    for path in sorted(glob.glob(args.glob)):
        try:
            data = parse_simple_yaml(path)
        except OSError:
            continue
        for k, v in data.items():
            if k in merged and merged[k] != v:
                # same process name from a resumed/branched run: keep both deterministically
                merged[k + "_alt"] = v
            else:
                merged[k] = v

    with open(args.out, "w") as fh:
        fh.write("# ampliconflow software version manifest\n")
        fh.write("ampliconflow:\n  version: '%s'\n" % args.pipeline_version)
        fh.write("  nextflow: '%s'\n" % args.nextflow_version)
        fh.write("  generated: '%s'\n"
                 % datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))
        for k in sorted(merged):
            fh.write("%s:\n" % k)
            for tool in sorted(merged[k]):
                fh.write("  %s: '%s'\n" % (tool, merged[k][tool]))


if __name__ == "__main__":
    main()