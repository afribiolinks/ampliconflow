# Module index

Every process lives in `modules/local/<PROCESS>/main.nf`. Helper code lives in
`bin/` and is staged into tasks as an explicit `path` input (container-safe,
and it makes the task hash depend on the script content).

| Process | Inputs | Outputs | Container label |
|---|---|---|---|
| `PREPARE_METADATA` | `path user_metadata` (or `NO_FILE`), `path script`, `val sample_info_b64` | `metadata`, `log` | AMPFLOW_PY |
| `CAT_FASTQ_PE` | `tuple val(meta), path(r1_list), path(r2_list)` | `reads` (`<id>.merged_R1/R2.fastq.gz`) | TOOLS |
| `CAT_FASTQ_SE` | `tuple val(meta), path(r_list)` | `reads` (`<id>.merged.fastq.gz`) | TOOLS |
| `FASTP_PE` | `tuple val(meta), path(r1), path(r2)`, `val trim_adapters`, `val polyg_trim` | `reads` (`.fastp_R1/R2`), `json`, `html`, `log` | TOOLS |
| `CUTADAPT_PRIMER_PE` | `tuple val(meta), path(r1), path(r2)`, `val mismatch`, `val discard_untrimmed` | `reads` (`.trimmed_R1/R2`), `logs` | TOOLS |
| `CUTADAPT_PRIMER_SE` | `tuple val(meta), path(fq)`, `val mismatch`, `val discard_untrimmed` | `reads` (`.trimmed`), `logs` | TOOLS |
| `VSEARCH_FASTQ_FILTER` | `tuple val(meta), path(fq)`, `val maxee_abs`, `val pacbio_rate`, `val ont_rate`, `val min_len`, `val max_len` | `reads` (`.filtered`), `logs` | TOOLS |
| `DADA2_ILLUMINA` | `path fastqs` (flat list), `path rscript`, 9 `val` | `seqfiles`, `countfiles`, `tracking`, `errplot` | R_AMPLICON |
| `DADA2_PACBIO` | `path fastqs`, `path rscript`, 3 `val` | `seqfiles`, `countfiles`, `tracking` | R_AMPLICON |
| `VSEARCH_DENOISE` | `tuple val(prefix), val(mode), path(fastqs)`, 4 `val` | `seqfiles`, `countfiles`, `log` | TOOLS |
| `MERGE_ASV_TABLES` | `path seq_files`, `path count_files`, `path script` | `seqs`, `counts`, `long`, `summary`, `log` | AMPFLOW_PY |
| `VSEARCH_UCHIME_REF` | `path seqs`, `path ref` | `nonchimeras`, `chimeras`, `report` | TOOLS |
| `FILTER_CHIMERA_REF` | `path seqs`, `path counts`, `path nonchimeras`, `path script`, `val remove_flag` | `seqs`, `counts`, `flagged` | AMPFLOW_PY |
| `TAXONOMY_DADA2` | `path seqs`, `path ref`, `path species_ref`, `path rscript`, `val try_rc` | `taxonomy`, `log` | R_AMPLICON |
| `TAXONOMY_SINTAX` | `path seqs`, `path ref`, `val consensus`, `path pyscript` | `taxonomy`, `raw` | TOOLS |
| `TAXONOMY_BLAST_LCA` | `path seqs`, `path ref`, 3 `val`, `path pyscript` | `taxonomy`, `hits` | TOOLS |
| `DECONTAM` | `path counts`, `path taxonomy`, `path metadata`, `path rscript`, 4 `val` | `contaminants`, `stats`, `figures` | R_AMPLICON |
| `FINALIZE_TABLE` | `path seqs`, `path counts`, `path taxonomy`, `path contaminants`, `path metadata`, `path script`, 3 `val` | `seqs`, `counts`, `relative`, `full`, `taxon_tables`, `summary`, `biom`, `organelles`, `krona`, `log` | AMPFLOW_PY |
| `MAFFT` | `path seqs` | `alignment` | TOOLS |
| `FASTTREE` | `path alignment` | `tree` | TOOLS |
| `IQTREE` | `path alignment` | `tree`, `log` | TOOLS |
| `DIVERSITY` | `path counts`, `path tree`, `path metadata`, `path rscript`, 6 `val` | `alpha`, `distmats`, `pcoa`, `figures`, `phyloseq`, `log` | R_AMPLICON |
| `ANCOMBC2` | `path counts`, `path taxonomy`, `path metadata`, `path rscript`, 4 `val` | `results`, `global`, `figures`, `log` | R_AMPLICON |
| `MULTIQC_FASTQ` | 4 `path` collections (may be empty: FastQC, fastp, cutadapt, tracking) + `path mqconfig` | `report`, `data` | TOOLS |
| `FASTQC` | `tuple(meta, reads)` (raw, lane-merged; 1 or 2 files) | `zip`, `html` | TOOLS |
| `KRONA` | `path` collection of `*.krona.tsv` | `html` | TOOLS |
| `KRAKEN2_BRACKEN` | `tuple(meta, reads)` + `path db` + 4 `val` (read length, level, confidence, threshold) | `kreport`, `bracken`, `bracken_kreport` | TOOLS |
| `AMPFLOW_REPORT` | 10 `path` + `path script`, `val params_b64` | `report`, `summary` | AMPFLOW_PY |
| `COLLECT_VERSIONS` | `path version_files`, `path pyscript`, 2 `val` | `versions` | AMPFLOW_PY |

## Conventions

1. **`meta` map** — `[id, platform, marker, primer_set, primer_f, primer_r, control_type, lanes]`.
   Sample ids are sanitized to `[A-Za-z0-9._-]`.
2. **Every process emits `versions.yml`** with a top-level key equal to the
   process name and `tool: version` pairs below it.
3. **Branch outputs** use branch-local ASV ids (`<branch>_asv_00001`); the
   canonical content-hash ids are assigned only in `MERGE_ASV_TABLES`.
4. **Inputs are staged into subdirectories** (`stageAs: 'input/*'`) and outputs
   carry a step suffix (`.merged`, `.fastp`, `.trimmed`, `.filtered`,
   `.nochim`), so a task can never overwrite one of its inputs.
5. **Switchable analysis modules still run** when disabled and emit valid
   placeholders; platform branches run only when they have samples.
6. **Every module has a `stub:` block**; `nextflow run . -profile test -stub-run`
   checks the wiring in seconds without containers.
7. **Counts are integers everywhere**; relative abundance is a separate file.
8. **Taxonomy schema** is `asv_id, kingdom, phylum, class, order, family, genus, species`.
9. Add a new process by creating `modules/local/<NAME>/main.nf` with a
   container label (`TOOLS`, `R_AMPLICON`, `AMPFLOW_PY`) and a `stub:` block,
   an `include` in `main.nf`, an entry in this table, and a test that runs on
   `assets/test_data/`.