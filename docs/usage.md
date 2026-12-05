# Usage

## 1. Requirements

* **Nextflow ≥ 25.04** (`curl -s https://get.nextflow.io | bash`) and Java 17+
* One of: **Docker**, **Singularity/Apptainer**, or **Conda/Mamba** (the three
  images are built from `containers/`, or environments from `conda/`)
* ~10 GB disk for the reference databases (SILVA / GTDB / Greengenes2 / UNITE)

## 2. Prepare the samplesheet

A CSV with a header row. Columns:

| Column | Required | Description |
|---|---|---|
| `sample` | ✔ | Sample name. Any characters other than `A–z0–9._-` are replaced by `_` (two names that collide after this are rejected). Multi-lane = several rows with the same sample name; a sample name may not appear on two platforms. |
| `platform` | ✔ | `illumina`, `ont` (or `nanopore`), `pacbio` (or `pacbio_hifi`, `hifi`). Ion Torrent is not supported yet. |
| `fastq_1` | ✔ | Path to R1 (Illumina) or the read file (long reads), `.fastq`/`.fq`, gzipped or plain. Relative paths are looked up from the launch directory, then from the samplesheet's directory. |
| `fastq_2` | ✔ for illumina | Path to R2. Must be empty for long reads. |
| `marker` |  | `16S`, `ITS`, or any custom label. Defaults to `--marker`. One marker per run. |
| `primer_set` |  | Key into `assets/primer_presets.tsv`, e.g. `v3v4_341F_805R`, `its1F_ITS2`, `full_27F_1492R`, `no_primers`. Unknown keys are an error. |
| `primer_f` / `primer_r` |  | Explicit primers, overriding the preset |
| `control_type` |  | `negative` / `positive` (also recognised: `blank`, `NTC`, `extraction`, `mock`, `standard`, …). Empty = biological sample. Used by decontam, diversity, ANCOM-BC2 and `--exclude_controls`. |

```csv
sample,platform,fastq_1,fastq_2,marker,primer_set,control_type
S01,illumina,data/S01_L001_R1_001.fastq.gz,data/S01_L001_R2_001.fastq.gz,16S,v3v4_341F_805R,
S01,illumina,data/S01_L002_R1_001.fastq.gz,data/S01_L002_R2_001.fastq.gz,16S,v3v4_341F_805R,
MOCK,illumina,data/MOCK_R1.fastq.gz,data/MOCK_R2.fastq.gz,16S,v3v4_341F_805R,positive
BLANK,illumina,data/BLANK_R1.fastq.gz,data/BLANK_R2.fastq.gz,16S,v3v4_341F_805R,negative
LR01,pacbio,data/LR01.hifi.fastq.gz,,16S,full_27F_1492R,
LR02,ont,data/LR02.fastq.gz,,16S,full_27F_1492R,
```

Lane files for the same sample/platform/primer set are concatenated automatically
(R1 and R2 sorted by filename — keep lane naming consistent).

Optional **metadata** TSV or CSV (`--metadata`): first column is the sample id,
remaining columns are covariates. Ids are sanitised like the samplesheet names,
so `Soil 1` matches. Column names are made R-safe (`batch nr` → `batch_nr`) so
they can be used in `--da_formula`. A `dna_conc` (or `conc`, `qubit`, …) column
enables decontam's frequency method. The pipeline merges metadata and
samplesheet into `prepare_metadata/metadata.tsv` and reports unmatched rows in
`metadata_report.txt`; if *no* id matches, it stops with an error.

```tsv
sample	condition	batch	control_type
S01	treated	A	
S02	control	A	
MOCK	mock	A	positive
BLANK	blank	A	negative
```

## 3. Prepare the reference database

The pipeline never downloads databases (that would break reproducibility), and it
stops with a clear message if the configured database file does not exist.
Place the files you want under `assets/databases/` (see `assets/get_databases.sh`
for links) and point the parameters at them:

```bash
# 16S — SILVA 138.2 NR99, DADA2-formatted (Zenodo)
--ref_fasta_16s assets/databases/silva_nr99_v138.2_toGenus_trainset.fa.gz \
--ref_addspecies_16s assets/databases/silva_v138.2_assignSpecies.fa.gz

# ITS — UNITE dynamic release, DADA2/"general FASTA" format
--ref_fasta_its assets/databases/unite_dynamic_all_dada2.fa.gz

# --tax_method sintax needs a SINTAX-formatted file (headers '>ID;tax=d:...,p:...')
# --tax_method blast_lca reads DADA2, SINTAX or '>ID k__...;p__...' headers
```

Record the exact release and download date in your methods section.

## 4. Run

```bash
# 16S, Illumina
nextflow run . -profile docker \
    --input samplesheet.csv --metadata metadata.tsv \
    --marker 16S --primer_set v3v4_341F_805R \
    --ref_fasta_16s assets/databases/silva_nr99_v138.2_toGenus_trainset.fa.gz \
    --trunc_len_f 250 --trunc_len_r 200 \
    --outdir results_16s

# ITS
nextflow run . -profile singularity \
    --input samplesheet_its.csv --metadata metadata.tsv \
    --marker ITS --primer_set its1F_ITS2 \
    --ref_fasta_its assets/databases/unite_dynamic_all_dada2.fa.gz \
    --outdir results_its

# Long reads + differential abundance
nextflow run . -profile docker \
    --input samplesheet_lr.csv --metadata metadata.tsv \
    --marker 16S --primer_set full_27F_1492R \
    --ref_fasta_16s assets/databases/silva_nr99_v138.2_toGenus_trainset.fa.gz \
    --uchime_ref assets/databases/silva_138_full_length_ref.fa.gz \
    --run_diffabund true --da_formula '~ batch + condition' \
    --outdir results_lr
```

Profiles: `standard`, `docker`, `singularity`, `apptainer`, `conda`, `test`,
`test_longread`, `test_its`, `aws_batch` (see `conf/aws.config`).

**Resources.** Every task request is capped by `--max_cpus`, `--max_memory` and
`--max_time` (defaults 16 / 128.GB / 72.h). On a laptop, pass e.g.
`--max_cpus 4 --max_memory 12.GB`; tasks that run out of memory are retried
with more (up to the cap).

## 5. Resume / rerun

Every helper script is a task input, so a cached task is invalidated when its
script, parameters, or inputs change and reused otherwise.

```bash
nextflow run . -profile docker -resume --input samplesheet.csv ... 
```

## 6. Quick sanity check

```bash
nextflow run . -profile test,docker          # ~2 min, synthetic 16S data
nextflow run . -profile test_longread,docker
nextflow run . -profile test_its,docker
```

Then open `results_test_*/ampflow_report/ampliconflow_report.html`.

## 7. Import into QIIME 2 (optional)

The final table is exported as BIOM 1.0 (JSON) with taxonomy metadata:

```bash
qiime tools import \
    --input-path results_16s/finalize_table/asv_table.biom \
    --type 'FeatureTable[Frequency]' \
    --input-format BIOMV100Format \
    --output-path table.qza
```