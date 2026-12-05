# Parameters

All parameters live in `nextflow.config` and can be overridden on the command
line with `--<name> <value>`. Every value is validated before anything runs;
an invalid value stops the pipeline with a message naming the parameter.

## Inputs

| Parameter | Default | Description |
|---|---|---|
| `input` | *none* | Samplesheet CSV (see `docs/usage.md`). **Required.** Relative FASTQ paths are resolved against the launch directory, then against the samplesheet's own directory. |
| `metadata` | `null` | Sample metadata, TSV or CSV; first column = sample id (matched after the same sanitising as the samplesheet). |
| `outdir` | `results` | Output directory. |

## Marker / primers

| Parameter | Default | Description |
|---|---|---|
| `marker` | `16S` | Marker label: `16S`, `ITS`, or custom. Selects the reference database. **One marker per run.** |
| `primer_set` | `v3v4_341F_805R` | Key into `assets/primer_presets.tsv`. An unknown key is an error. Ignored when explicit primers are given. |
| `primer_f`, `primer_r` | `null` | Explicit primers (IUPAC); override the preset and the samplesheet. |
| `primer_mismatch` | `2` | Maximum primer mismatches, converted to a cutadapt error rate (`mismatch / min(len(F), len(R))`). |
| `discard_untrimmed` | `true` | Drop reads in which the primer was not found (paired-end: the pair is dropped if either mate fails). Has no effect when no primers are configured. |
| `trim_adapters` | `false` | fastp Illumina adapter auto-detection. Off by default for amplicons (primers and read-through are handled by cutadapt). |
| `polyg_trim` | `true` | fastp polyG trimming (NextSeq/NovaSeq 2-colour artifact). |
| `save_reads` | `false` | Also publish the merged / trimmed / filtered FASTQ files (large). |

## Illumina branch (DADA2)

| Parameter | Default | Description |
|---|---|---|
| `trunc_len_f`, `trunc_len_r` | `0` | Truncation length for R1/R2 (after primer removal). `0` = no truncation. Reads shorter than the truncation length are discarded. Keep R1 + R2 long enough to overlap by ≥ 12 bp. Leave at `0` for ITS. |
| `max_ee_f`, `max_ee_r` | `2.0` | Maximum expected errors per read. |
| `trunc_q` | `2` | Truncate at the first base with quality ≤ `trunc_q`. |
| `min_len`, `max_len` | `20`, `0` | Length window after trimming (`0` for max = unlimited). |
| `dada2_pooling` | `true` | `true` (pool all samples), `pseudo` (pseudo-pooling, less memory) or `false` (per sample). |
| `dada2_omega_a` | `1e-40` | DADA2 `OMEGA_A`, the abundance p-value cutoff for a sequence to be inferred as a true variant. |

## Long-read branch

| Parameter | Default | Description |
|---|---|---|
| `pacbio_denoiser` | `dada2` | PacBio HiFi: `dada2` (`PacBioErrfun`, `BAND_SIZE=32`), `unoise`, or `cluster`. |
| `ont_denoiser` | `cluster` | ONT: `cluster` (consensus OTUs at `ont_cluster_id`; right for simplex reads, where nearly every full-length read is unique) or `unoise` (UNOISE3; only for very accurate reads, e.g. duplex / Q30+). |
| `lr_maxee` | `null` | Absolute maximum expected errors per read. When unset, the per-base rates below are used. |
| `pacbio_maxee_rate` | `0.01` | Max expected errors per base for PacBio (≈ 15 errors over 1.5 kb). |
| `ont_maxee_rate` | `0.05` | Max expected errors per base for ONT. |
| `lr_min_len`, `lr_max_len` | `0`, `0` | Length window after primer removal. `0` = derive from the primer preset (`(amplicon − primers) × 0.9 … × 1.1`), falling back to 1000–2000. |
| `vsearch_minsize` | `8` | Minimum abundance of a zOTU (unoise) or OTU (cluster). |
| `unoise_alpha` | `2.0` | `--unoise_alpha` for UNOISE3. |
| `ont_cluster_id` | `0.97` | Identity for consensus clustering (`cluster` mode). |
| `vsearch_map_id` | `null` | Identity for mapping reads back onto zOTUs/OTUs. Default: `0.97` (unoise) or `ont_cluster_id` (cluster). |

## Chimera removal

| Parameter | Default | Description |
|---|---|---|
| `run_uchime_ref` | `true` | Run reference-based chimera detection. **No-op if `uchime_ref` is unset.** |
| `uchime_ref` | `null` | Full-length reference FASTA for `vsearch --uchime_ref`. Strongly recommended for long reads. |
| `remove_chimeras` | `true` | `true` = drop reference-chimeric ASVs; `false` = keep and flag only. De novo chimera removal (DADA2 `removeBimeraDenovo`, `vsearch --uchime3_denovo` / `--uchime_denovo`) always runs. |

## Taxonomy

| Parameter | Default | Description |
|---|---|---|
| `tax_method` | `dada2` | `dada2` (naive Bayes `assignTaxonomy`), `sintax` (vsearch SINTAX; needs a SINTAX-formatted reference), `blast_lca` (vsearch global alignment + majority consensus; reads DADA2, SINTAX and `ID lineage` headers). |
| `ref_fasta_16s` | `assets/databases/silva_nr99_v138.2_toGenus_trainset.fa.gz` | 16S reference. |
| `ref_addspecies_16s` | `assets/databases/silva_v138.2_assignSpecies.fa.gz` | Exact-match species assignment (16S). Skipped with a warning if the file does not exist. |
| `ref_fasta_its` | `assets/databases/unite_dynamic_all_dada2.fa.gz` | ITS reference (UNITE, DADA2-formatted). |
| `ref_addspecies_its` | `null` | Optional species file for ITS. |
| `ref_fasta_custom`, `ref_addspecies_custom` | `null` | Used when `--marker` is neither `16S` nor `ITS`. |
| `tax_try_rc` | `true` | DADA2 `tryRC=TRUE` — also search the reverse strand. |
| `min_consensus` | `0.51` | SINTAX bootstrap cutoff, and the fraction of `blast_lca` hits that must agree to keep a rank (`1.0` = strict LCA). |
| `blast_perc_identity` | `0.90` | `--id` threshold for `blast_lca` hits. |
| `blast_top_hits` | `10` | `--maxaccepts` for `blast_lca`. |

## Contamination (decontam)

Controls come from the samplesheet `control_type` column or a
`control_type` / `sample_type` / `control` metadata column (`negative`,
`positive`; common spellings such as `blank`, `NTC`, `mock` are recognised).

| Parameter | Default | Description |
|---|---|---|
| `run_decontam` | `true` | Screen for contaminants. |
| `decontam_method` | `both` | `frequency` (needs a DNA-concentration metadata column: `dna_conc`, `conc`, `concentration`, `dna_concentration`, `quant_reading` or `qubit`), `prevalence` (needs negative controls), or `both`. Methods whose input is missing are skipped and the reason is written to `decontam_summary.txt`. |
| `decontam_threshold` | `0.1` | Frequency-method score threshold. |
| `decontam_prev_thresh` | `0.5` | Prevalence-method score threshold. |
| `remove_contaminants` | `false` | `true` = drop flagged ASVs from the final table. |
| `remove_organelles` | `true` | Drop chloroplast / mitochondria ASVs (any taxonomy rank named Chloroplast or Mitochondria, as SILVA and RDP label them). 16S primers also amplify organelle rRNA from plant material or host cells; without this they inflate Cyanobacteria / Rickettsiales. They are always listed in `organelle_asvs.tsv`; `false` keeps them in the tables. |
| `exclude_controls` | `false` | `true` = drop negative/positive control samples from the final table. |

## Phylogeny & diversity

Control samples are always excluded from diversity analyses.

| Parameter | Default | Description |
|---|---|---|
| `build_phylogeny` | `true` | MAFFT alignment + tree. Disable to skip UniFrac/Faith's PD. |
| `tree_tool` | `fasttree` | `fasttree` or `iqtree` (GTR+F+G; slower). |
| `run_diversity` | `true` | Compute alpha/beta diversity and ordinations. |
| `diversity_depth` | `0` | Rarefaction depth. `0` = smallest non-control library. Samples below the depth are left out of the rarefied track. |
| `rare_seed` | `12345` | Seed for rarefaction (`vegan::rrarefy`). |
| `alpha_metrics` | `observed,shannon,simpson,ace,chao1` | Any of `observed, shannon, simpson, invsimpson, chao1, ace` (rarefied). Faith's PD is added when a tree exists. |
| `beta_metrics` | `bray,jaccard,aitchison` | Any of `bray, jaccard` (rarefied) and `aitchison` (CLR of raw counts). |
| `unifrac_variants` | `unweighted,weighted` | UniFrac variants (rarefied; need a tree). |

## Differential abundance

| Parameter | Default | Description |
|---|---|---|
| `run_diffabund` | `false` | Run ANCOM-BC2. |
| `da_formula` | `null` | Model formula, e.g. `'~ batch + condition'`: metadata column names joined by `+`, `*` or `:`. **Required** if `run_diffabund`. Control samples and samples with a missing value in a formula variable are excluded. |
| `da_prev_cut` | `0.10` | Minimum prevalence for a taxon to be tested. |
| `da_lib_cut` | `0` | Minimum library size for a sample to be included. |

## Resources

| Parameter | Default | Description |
|---|---|---|
| `max_cpus` | `16` | Upper limit for any single task. |
| `max_memory` | `128.GB` | Upper limit for any single task, e.g. `--max_memory 8.GB` on a laptop. |
| `max_time` | `72.h` | Upper limit for any single task. |

## Reporting / misc

| Parameter | Default | Description |
|---|---|---|
| `run_multiqc` | `true` | Aggregate FastQC/fastp/cutadapt QC and read tracking. |
| `run_fastqc` | `true` | FastQC on the raw (lane-merged) reads of every platform: per-base quality, GC content, length distribution, N content. |
| `run_krona` | `true` | Interactive Krona chart (`krona/krona.html`, one chart per sample) of the final table. |
| `run_kraken2` | `false` | Also profile the quality-filtered reads with Kraken 2 and re-estimate abundance with Bracken, for comparison with the ASV / naive Bayes table (`kraken2_bracken/<sample>.kreport`, `.bracken`, `.bracken.kreport`). |
| `kraken2_db` | – | Kraken 2 database directory (e.g. a 16S SILVA / Greengenes / RDP Kraken 2 database) that also holds `database<N>mers.kmer_distrib` from `bracken-build` for `bracken_read_length`. |
| `kraken2_confidence` | `0` | `kraken2 --confidence` (Kraken 2's default is 0; 0.1 reduces wrong species calls at the cost of resolution). |
| `bracken_read_length` | `150` | `bracken -r`; the database must have the matching kmer_distrib file. |
| `bracken_level` | `G` | `bracken -l` (D, P, C, O, F, G or S). Genus is recommended for 16S/ITS amplicons. |
| `bracken_threshold` | `10` | `bracken -t`: taxa with fewer reads are dropped. |
| `publish_dir_mode` | `copy` | `copy`, `copyNoFollow`, `symlink`, `move`. |
| `aws_queue`, `aws_region` | `null` | AWS Batch queue / region for `-profile aws_batch`. |
