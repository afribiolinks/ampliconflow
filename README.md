# ampliconflow

**Reproducible 16S & ITS amplicon metagenomics for Illumina and long reads.**

A Nextflow (DSL2) pipeline that takes raw amplicon FASTQ files to a
publication-ready ASV table, taxonomic assignments, contamination-screened
counts, alpha/beta diversity, bias-corrected differential abundance, and a
single self-contained HTML report.

![architecture](docs/architecture.png)

## Highlights

* **Three sequencing branches, one table.** Illumina paired-end (DADA2), PacBio
  HiFi (DADA2 `PacBioErrfun`), and Oxford Nanopore (vsearch consensus OTUs, or
  `--cluster_unoise` for very accurate reads) all converge on a single table.
* **Content-hash ASV identifiers.** Every ASV is addressed as
  `asv_<SHA-1[:12]>` of its sequence, so identifiers are stable across runs,
  platforms and projects — tables from different studies join directly.
* **16S and ITS out of the box.** Marker-driven configuration selects primers,
  expected amplicon length and reference database (SILVA / GTDB / Greengenes2
  for 16S; UNITE for ITS).
* **Contamination-aware.** `decontam` prevalence (negative controls) and
  frequency (DNA concentration) screening; controls are declared in the
  samplesheet or metadata.
* **Compositional and rarefied diversity tracks.** UniFrac/Faith's PD from an
  MAFFT + FastTree/IQ-TREE phylogeny, Bray/Jaccard/Aitchison, seeded
  rarefaction; controls excluded automatically.
* **ANCOM-BC2** bias-corrected differential abundance.
* **Reproducible by construction.** Integer counts, fixed seeds, per-process
  `versions.yml`, embedded parameter dump, Docker/Singularity/Apptainer/Conda.
* **Safe with untrusted input.** Samplesheets, metadata and parameters are
  validated up front with readable errors; nothing user-supplied reaches a
  shell unchecked, and the report escapes all user text.

## No-install app: browser or offline (for people who do not use the command line)

`demo/` holds a single-page app that does the analysis **in the web browser**: files are read on the
user's own computer and never uploaded. It handles 16S and ITS amplicons (Illumina, PacBio HiFi,
Nanopore; FASTQ, FASTA or PacBio BAM) and **shotgun metagenomes** (taxonomic profile from 16S rRNA reads
plus antibiotic resistance genes from the NCBI AMRFinderPlus catalogue; validated on a real ZymoBIOMICS mock
community against Kraken 2 + Bracken and AMRFinderPlus, see `demo/validation/SHOTGUN_VALIDATION.md`), with read QC, diversity,
PERMANOVA, differential abundance, PNG figures, a shareable HTML report and a methods paragraph.

* **Offline:** `ampliconflow-local.zip` — unzip, double-click `start_windows.bat` or run `python app.py`
  (Python 3.8+, standard library only), or `pip install ampliconflow_local-*.whl` then `ampliconflow`.
* **Hosted:** any static web host, e.g. GitHub Pages via `.github/workflows/app-release.yml`.
* **Rebuild from NCBI:** `bash demo/build_all.sh <work-dir>`. Details and accuracy checks: [demo/README.md](demo/README.md).

The app offers three classifiers that can be run side by side: Kaiju-style (default), Kraken 2-style
with Bracken re-estimation, and naive Bayes (RDP, as DADA2 / QIIME 2) for sequence variants.

Use this pipeline instead for DADA2 ASVs with the PacBio error model, SILVA/GTDB/UNITE, phylogenetic
diversity and ANCOM-BC2 on large studies; `--run_kraken2` adds Kraken 2 + Bracken read profiles.

## Quick start

```bash
# 1. Get Nextflow and pick an engine
curl -s https://get.nextflow.io | bash
git clone <this-repo> ampliconflow && cd ampliconflow

# 2. Build (or pull) the three images
make docker-build                           # or use -profile conda / singularity

# 3. Sanity-check on the bundled synthetic dataset (~2 min)
nextflow run . -profile test,docker
nextflow run . -profile test -stub-run      # wiring only, seconds, no containers

# 4. Real run
nextflow run . -profile docker \
    --input samplesheet.csv --metadata metadata.tsv \
    --marker 16S --primer_set v3v4_341F_805R \
    --ref_fasta_16s assets/databases/silva_nr99_v138.2_toGenus_trainset.fa.gz \
    --ref_addspecies_16s assets/databases/silva_v138.2_assignSpecies.fa.gz \
    --trunc_len_f 250 --trunc_len_r 200 \
    --outdir results_16s
```

Open `results_16s/ampflow_report/ampliconflow_report.html`.

## Web interface (no command line needed)

`web/` contains a small web application for researchers who do not use the
command line: they upload FASTQ files through a guided form, mark controls and
groups, and get a private results page with the report. Data is deleted
automatically after 1–3 days. See [`web/README.md`](web/README.md) to try it
locally in demo mode or to install it on a server.

## Documentation

| Page | Contents |
|---|---|
| [`docs/usage.md`](docs/usage.md) | Samplesheet format, metadata, databases, running, resuming |
| [`docs/parameters.md`](docs/parameters.md) | Every parameter with its default |
| [`docs/output.md`](docs/output.md) | Output directory structure and file schemas |
| [`docs/design.md`](docs/design.md) | Architecture, rationale, limitations, roadmap |
| [`docs/troubleshooting.md`](docs/troubleshooting.md) | Common failures and fixes |
| [`modules/local/README.md`](modules/local/README.md) | Module I/O index |

## Samplesheet

```csv
sample,platform,fastq_1,fastq_2,marker,primer_set,control_type
S01,illumina,data/S01_L001_R1_001.fastq.gz,data/S01_L001_R2_001.fastq.gz,16S,v3v4_341F_805R,
MOCK,illumina,data/MOCK_R1.fastq.gz,data/MOCK_R2.fastq.gz,16S,v3v4_341F_805R,positive
BLANK,illumina,data/BLANK_R1.fastq.gz,data/BLANK_R2.fastq.gz,16S,v3v4_341F_805R,negative
LR01,pacbio,data/LR01.hifi.fastq.gz,,16S,full_27F_1492R,
LR02,ont,data/LR02.fastq.gz,,16S,full_27F_1492R,
```

Rows with the same `sample` are lanes and are merged automatically. Primers can
come from a preset (`assets/primer_presets.tsv`), the samplesheet, or
`--primer_f/--primer_r`. Relative FASTQ paths may be relative to the
samplesheet's own folder.

## Pipeline in one paragraph

Metadata validation → lane-merge → fastp (polyG/QC) → cutadapt (linked primer
adapters; `--revcomp` for long reads) → expected-error-rate + length prefilter
(long reads) → denoise (DADA2 Illumina / DADA2 PacBioErrfun / vsearch consensus
OTUs or UNOISE3) → **merge with content-hash ASV ids** → optional
`vsearch --uchime_ref` → taxonomy (`assignTaxonomy`+`addSpecies` | `--sintax` |
vsearch + consensus) → `decontam` → final tables (+BIOM, per-rank tables) →
MAFFT → FastTree/IQ-TREE → alpha/beta diversity & ordinations → ANCOM-BC2 →
MultiQC + consolidated HTML report.

## Testing

```bash
make test-python        # pure-Python stages, no R or Nextflow needed
make lint               # python/R syntax + nextflow lint
make stub               # wiring of all three test profiles, no containers
nextflow run . -profile test,docker
nextflow run . -profile test_longread,docker
nextflow run . -profile test_its,docker
```

The synthetic dataset in `assets/test_data/` (~1 MB, seeded, regenerable via
`make_test_data.py`) includes mock communities, extraction blanks, chimeric
templates, and all three platforms.

## Citation

Please cite the pipeline **and** the underlying tools: DADA2 (Callahan et al.,
2016), cutadapt (Martin, 2011), fastp (Chen et al., 2018), vsearch (Rognes et
al., 2016), MAFFT (Katoh & Standley, 2013), FastTree (Price et al., 2010) or
IQ-TREE2 (Minh et al., 2020), decontam (Davis et al., 2018), ANCOM-BC (Lin &
Peddada, 2020), phyloseq (McMurdie & Holmes, 2013), vegan (Oksanen et al.),
MultiQC (Ewels et al., 2016), Nextflow (Di Tommaso et al., 2017), and the
reference databases: SILVA (Quast et al., 2013), GTDB (Parks et al., 2020),
Greengenes2 (McDonald et al., 2024), UNITE (Kõljalg et al., 2013).

`CITATION.cff` is provided; Zenodo mints a DOI on first release.

## Contributing

See [`CONTRIBUTING.md`](CONTRIBUTING.md). New primer presets are the easiest
high-value contribution — one row in `assets/primer_presets.tsv`.

## Licence

MIT. See [`LICENSE`](LICENSE).