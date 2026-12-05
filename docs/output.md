# Output structure

Everything is published under `--outdir`, one directory per process.
Intermediate FASTQ files are only published with `--save_reads true`.

```
results/
├── ampflow_report/
│   ├── ampliconflow_report.html      ← consolidated, self-contained report
│   └── report_summary.tsv
├── pipeline_info/                    ← Nextflow timeline, report, trace
├── prepare_metadata/
│   ├── metadata.tsv                  ← the one sample table every step uses
│   └── metadata_report.txt           ← controls found, unmatched ids, renamed columns
├── fastp_pe/                         ← per-sample fastp JSON + HTML + log
├── cutadapt_primer_pe/ cutadapt_primer_se/  ← per-sample cutadapt logs
├── dada2_illumina/
│   ├── illumina_asv_seqs.fasta
│   ├── illumina_asv_counts.tsv       ← long format, branch-local ids
│   ├── illumina_read_tracking.tsv    ← input/filtered/denoised/merged/nonchim per sample
│   └── illumina_error_profile.png
├── dada2_pacbio/                     ← same layout for the HiFi branch
├── vsearch_denoise/                  ← <platform>_<mode>_asv_seqs.fasta / _counts.tsv / _denoise.log
├── merge_asv_tables/
│   ├── asv_seqs.fasta                ← canonical content-hash ids
│   ├── asv_counts_wide.tsv  asv_counts_long.tsv
│   └── asv_table_summary.tsv
├── vsearch_uchime_ref/ filter_chimera_ref/
│   ├── asv_seqs.nochim.fasta  asv_counts_wide.nochim.tsv
│   └── chimera_flagged.tsv
├── taxonomy_dada2/ (or taxonomy_sintax / taxonomy_blast_lca)
│   └── asv_taxonomy.tsv             ← asv_id + kingdom…species
├── decontam/
│   ├── contaminants.tsv             ← flags + p-values + taxonomy
│   ├── decontam_summary.txt         ← which methods ran, and why any were skipped
│   └── decontam_plots.png
├── finalize_table/
│   ├── asv_seqs_final.fasta
│   ├── asv_table_final.tsv            ← wide integer counts
│   ├── asv_table_relative.tsv
│   ├── asv_table_full.tsv             ← sequence + taxonomy + flags + counts
│   ├── asv_table.biom                 ← BIOM 1.0 (JSON) for QIIME 2 import (BIOMV100Format)
│   ├── sample_summary.tsv
│   ├── taxon_tables/{phylum,class,order,family,genus}_counts.tsv
│   ├── organelle_asvs.tsv             ← chloroplast / mitochondria ASVs and whether they were removed
│   ├── krona/<sample>.krona.tsv       ← ktImportText input
│   └── finalization_report.txt
├── krona/
│   └── krona.html                     ← interactive Krona chart, one per sample
├── mafft/  fasttree/ (or iqtree/)
│   └── asv_tree.newick
├── diversity/
│   ├── alpha_diversity.tsv           ← rarefied metrics (+ faith_pd), observed_raw, shannon_raw
│   ├── beta_<metric>_distmat.tsv, beta_<metric>_pcoa.tsv
│   ├── diversity_rarefaction.png, diversity_alpha.png, diversity_pcoa_<metric>.png
│   ├── phyloseq_object.Rds           ← all samples, raw counts, metadata (+ tree)
│   └── diversity_log.txt
├── ancombc2/
│   ├── ancombc2_results.tsv          ← taxon × term: log_fold_change (natural log), se, W, p, q, significant
│   ├── ancombc2_global_results.tsv   ← global test (one categorical variable with ≥ 3 levels)
│   └── ancombc2_volcano.png
├── fastqc/
│   └── <sample>*_fastqc.html         ← raw-read QC, every platform
├── multiqc_fastq/
│   └── multiqc_report.html           ← FastQC + fastp + cutadapt + read tracking
└── collect_versions/
    └── pipeline_versions.yml         ← every tool version, nextflow, pipeline
```

## Key conventions

**ASV identifiers are content hashes.** After the platform branches converge,
every sequence is re-addressed as `asv_<first 12 hex chars of SHA-1 of the
uppercased sequence>`. Consequences:

* The same biological variant receives the same id in every run, on every
  platform, in every project — so tables from different runs are directly
  mergeable.
* Ids are stable across pipeline versions.
* Ids carry no abundance or ordering information (ordering in outputs is by
  total abundance, descending).

**Counts are integers**, never normalised, in every `*_counts*` / `*_final*`
file. Relative abundance is always a separate file.

**Taxonomy columns** are always `asv_id, kingdom, phylum, class, order, family,
genus, species`, with empty strings for unassigned ranks (never `NA`).

**Reproducibility:** `pipeline_versions.yml` records Nextflow, the pipeline
version, and each tool version; the report embeds the complete parameter set.