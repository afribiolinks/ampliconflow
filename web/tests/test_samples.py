import gzip
from pathlib import Path

import pytest

from ampweb.config import Reference, Settings
from ampweb.samples import InputError, build_run, check_fastq_content, check_filename, clean_sample_name, detect_samples

PIPELINE = Path(__file__).resolve().parents[2]


def test_pairing_common_illumina_names():
    files = ["S01_S1_L001_R1_001.fastq.gz", "S01_S1_L001_R2_001.fastq.gz",
             "S01_S1_L002_R1_001.fastq.gz", "S01_S1_L002_R2_001.fastq.gz",
             "soil-2_1.fq.gz", "soil-2_2.fq.gz", "X.R1.fastq", "X.R2.fastq"]
    samples, warnings = detect_samples(files, "illumina")
    by = {s.name: s for s in samples}
    assert set(by) == {"S01", "soil-2", "X"}
    assert len(by["S01"].r1) == 2 and len(by["S01"].r2) == 2       # two lanes
    assert warnings == []


def test_pairing_warns_on_unpaired_and_unknown():
    samples, warnings = detect_samples(["A_R1.fastq.gz", "mystery.fastq.gz"], "illumina")
    assert [s.name for s in samples] == ["A"]
    assert any("mystery" in w for w in warnings)
    assert any("read-2" in w for w in warnings)


def test_longread_one_file_per_sample():
    samples, _ = detect_samples(["barcode01.fastq.gz", "barcode02.fq"], "ont")
    assert [s.name for s in samples] == ["barcode01", "barcode02"]


@pytest.mark.parametrize("bad", ["../etc/passwd.fastq", "a/b.fastq.gz", "x.txt", ".hidden.fastq", "a b.fastq", "", "x.fastq.gz.exe"])
def test_filename_rejected(bad):
    with pytest.raises(InputError):
        check_filename(bad)


def test_clean_sample_name():
    assert clean_sample_name("S 1_S3_L001") == "S_1"


def test_fastq_content(tmp_path):
    good = tmp_path / "g.fastq.gz"
    with gzip.open(good, "wt") as fh:
        fh.write("@r1\nACGTN\n+\nIIIII\n")
    assert check_fastq_content(good) == 5
    bad = tmp_path / "b.fastq.gz"
    with gzip.open(bad, "wt") as fh:
        fh.write(">not fastq\nACGT\n")
    with pytest.raises(InputError):
        check_fastq_content(bad)
    notgz = tmp_path / "n.fastq.gz"
    notgz.write_text("@r\nAC\n+\nII\n")
    with pytest.raises(InputError):
        check_fastq_content(notgz)


def _settings(tmp_path):
    ref = tmp_path / "ref.fa.gz"
    ref.write_bytes(b"x")
    return Settings(data_dir=tmp_path, pipeline_dir=PIPELINE,
                    references=[Reference(id="silva", label="SILVA", marker="16S", fasta=str(ref))])


def _payload(**kw):
    p = {"platform": "illumina", "reference": "silva", "primer_mode": "preset", "primer_set": "v3v4_341F_805R",
         "samples": [
             {"name": "A1", "r1": ["A1_R1.fq.gz"], "r2": ["A1_R2.fq.gz"], "type": "sample", "group": "dry"},
             {"name": "A2", "r1": ["A2_R1.fq.gz"], "r2": ["A2_R2.fq.gz"], "type": "sample", "group": "dry"},
             {"name": "B1", "r1": ["B1_R1.fq.gz"], "r2": ["B1_R2.fq.gz"], "type": "sample", "group": "wet"},
             {"name": "B2", "r1": ["B2_R1.fq.gz"], "r2": ["B2_R2.fq.gz"], "type": "sample", "group": "wet"},
             {"name": "NTC", "r1": ["N_R1.fq.gz"], "r2": ["N_R2.fq.gz"], "type": "negative", "group": ""}],
         "compare_groups": True, "retention_days": 2}
    p.update(kw)
    return p


UPLOADED = [f"{x}_R{r}.fq.gz" for x in ("A1", "A2", "B1", "B2", "N") for r in (1, 2)]


def test_build_run_happy_path(tmp_path):
    from ampweb.samples import load_presets
    run = build_run(_payload(), UPLOADED, _settings(tmp_path), load_presets(PIPELINE))
    p = run["params"]
    assert p["primer_set"] == "v3v4_341F_805R" and p["run_diffabund"] and p["da_formula"] == "~ group"
    assert p["ref_fasta_16s"].endswith("ref.fa.gz") and p["metadata"] == "metadata.tsv"
    assert "NTC,illumina,uploads/N_R1.fq.gz,uploads/N_R2.fq.gz,negative" in run["samplesheet"]
    assert run["metadata"].splitlines()[0] == "sample\tgroup"
    assert run["retention"] == 2


@pytest.mark.parametrize("change,msg", [
    ({"primer_mode": "custom", "primer_f": "ACGT'; rm -rf /", "primer_r": "ACGTACGTAC"}, "Custom primers"),
    ({"primer_set": "nope"}, "primer pair"),
    ({"reference": "missing"}, "reference database"),
    ({"retention_days": 30}, "between 1 and 3"),
    ({"platform": "sanger"}, "platform"),
])
def test_build_run_rejects(tmp_path, change, msg):
    with pytest.raises(InputError, match=msg):
        build_run(_payload(**change), UPLOADED, _settings(tmp_path), [{"primer_set": "v3v4_341F_805R"}])


def test_build_run_rejects_bad_samples(tmp_path):
    s = _settings(tmp_path)
    presets = [{"primer_set": "v3v4_341F_805R"}]
    p = _payload()
    p["samples"][0]["name"] = "../../x"
    with pytest.raises(InputError, match="sample name"):
        build_run(p, UPLOADED, s, presets)
    p = _payload()
    p["samples"][1]["name"] = "a1"
    with pytest.raises(InputError, match="used twice"):
        build_run(p, UPLOADED, s, presets)
    p = _payload()
    p["samples"][0]["r1"] = ["not_uploaded.fq.gz"]
    with pytest.raises(InputError, match="not uploaded"):
        build_run(p, UPLOADED, s, presets)
    p = _payload()
    p["samples"][0]["group"] = "x\ty<script>"
    with pytest.raises(InputError, match="group"):
        build_run(p, UPLOADED, s, presets)
    p = _payload()
    for row in p["samples"][2:4]:
        row["group"] = ""
    with pytest.raises(InputError, match="two groups"):
        build_run(p, UPLOADED, s, presets)
    with pytest.raises(InputError, match="not assigned"):
        build_run(_payload(), UPLOADED + ["extra_R1.fq.gz"], s, presets)
