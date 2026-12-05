# Design notes

![architecture](architecture.png)

(Edit the vector source `architecture.drawio`, then re-export `architecture.png`.)

## The one design decision that matters most

**All three sequencing branches converge, as early as possible, on a single
platform-agnostic ASV table whose row identifiers are content hashes.**

`MERGE_ASV_TABLES` upper-cases each sequence, replaces non-IUPAC characters
with `N`, and re-addresses it as

```
asv_<first 12 hex chars of SHA-1 of the sequence>
```

Everything downstream — chimera filtering, taxonomy, decontam, diversity,
differential abundance, reporting — is therefore identical for Illumina,
PacBio HiFi and ONT data, and tables from independent runs/projects can be
joined by ASV id without any re-matching. Adding a fourth platform means
writing one module that emits `<branch>_asv_seqs.fasta` +
`<branch>_asv_counts.tsv` (long format); nothing else changes.

## Branch selection rationale

| Platform | Denoiser | Why |
|---|---|---|
| Illumina PE | DADA2 `filterAndTrim → learnErrors → dada(pool) → mergePairs → removeBimeraDenovo` | Reference standard for ASV inference on short reads; pooling improves rare-variant resolution. |
| PacBio HiFi (CCS) | DADA2 with `errorEstimationFunction = PacBioErrfun`, no truncation | HiFi reads have low, systematic (not random) errors; the PacBio error model handles them. Full-length amplicons give species-level 16S resolution. |
| ONT (default) | `vsearch --derep_fulllength → --cluster_size --id 0.97 --consout → --uchime_denovo`, then `--usearch_global` mapping | With simplex ONT error rates almost every full-length read is unique, so abundance-based denoising (UNOISE, DADA2) finds nothing. Consensus OTUs at 97 % are the defensible choice; report them as OTUs. |
| ONT (accurate reads) | `--ont_denoiser unoise`: `--derep_fulllength → --cluster_unoise → --uchime3_denovo → map` | For duplex / Q30+ reads where identical full-length reads recur. Report as zOTUs. |

`--pacbio_denoiser` and `--ont_denoiser` select the method. The expected-error
prefilter uses a per-base rate (`--pacbio_maxee_rate`, `--ont_maxee_rate`) so it
scales with amplicon length; `--lr_maxee` sets an absolute cap instead. The
length window defaults to the primer preset's amplicon length.

## Chimera handling

* De novo chimera removal always runs: DADA2 `removeBimeraDenovo` (Illumina,
  PacBio), `vsearch --uchime3_denovo` after UNOISE, `vsearch --uchime_denovo`
  after consensus clustering.
* **Reference-based** chimera removal (`vsearch --uchime_ref`) is available and
  strongly recommended for full-length amplicons, but it needs a full-length
  reference (`--uchime_ref`). It is a **no-op** when no reference is supplied
  (the module emits a complete keep-list), so the DAG never breaks.
* `--remove_chimeras false` switches from removal to flagging.

## Why the pipeline never downloads databases

Databases change under you. `--ref_fasta_16s`/`--ref_fasta_its` are explicit
paths; the exact release and download date become part of your methods section
and of `pipeline_info`. `assets/get_databases.sh` prints the canonical links.

## Reproducibility guarantees

* ASV ids are content hashes (no enumeration order dependence).
* Rarefaction subsamples with `vegan::rrarefy` under a fixed `--rare_seed`;
  rarefaction curves use `vegan::rarefy` (analytic expected richness).
  `assignTaxonomy` and ANCOM-BC2 run under `set.seed()`.
* `IQ-TREE` gets a fixed `--seed`.
* Every process writes `versions.yml`; `COLLECT_VERSIONS` merges them with the
  Nextflow and pipeline versions.
* The HTML report embeds the complete parameter set (base64 JSON) and all
  figures (base64 PNG) — one file, no external assets.

## Diversity: rarefied *and* compositional tracks

Compositional data are the correct substrate for many amplicon analyses, but
rarefied Bray–Curtis/Jaccard remain the community default. Both are computed:
alpha metrics, Bray/Jaccard, UniFrac and Faith's PD on counts rarefied to one
depth (seeded), **Aitchison** on CLR-transformed raw counts (pseudo-count 0.5).
The tree is midpoint-rooted before UniFrac / Faith's PD. Control samples are
excluded, so an extraction blank never sets the rarefaction depth. When
`--build_phylogeny false`, the tree input is an empty placeholder and the
phylogenetic metrics are skipped with a note in `diversity_log.txt` (they are
not silently replaced).

## Branches and switchable modules

* A **platform branch** runs only when the samplesheet has samples for it: an
  Illumina-only run creates no DADA2-PacBio or vsearch task.
* **Switchable analysis modules** (decontam, diversity, ANCOM-BC2, ref-chimera)
  still run when disabled and write valid placeholder outputs plus a note, so
  the report and the output layout are the same whether a module ran or not.
* Every task stages its inputs into a subdirectory (`input/`, `r1_N/`, …), so
  no output can overwrite an input — not even when a user's file is named like
  an output.

## Why ASVs and not OTUs

ASVs are reproducible across runs, platforms and studies, have unbiased
abundance, and avoid the arbitrary 97% clustering boundary. OTU/zOTU outputs
can be produced post hoc by clustering `asv_seqs_final.fasta` with vsearch if a
reviewer demands them.

## Input validation (public-service readiness)

Everything a user supplies is validated before any task starts: sample names
are sanitised and checked for collisions, primers must be IUPAC, `--da_formula`
must be plain model syntax, metric lists and choice parameters are checked
against allowed values, files must exist and look like FASTQ, and metadata ids
must match the samplesheet. Nothing user-supplied reaches a shell command
unvalidated, and the HTML report escapes all user-provided text.

## Known limitations (stated up front)

* One marker and one primer set per run (validated at startup). Mixed 16S+ITS
  libraries require two runs; tables merge by ASV id.
* DADA2's `assignTaxonomy` is a naive Bayesian classifier trained on a
  particular reference; results are not identical between reference releases.
  Record the release.
* MAFFT+FastTree on divergent 16S is a convenience phylogeny, not a
  publication-grade one. Use `--tree_tool iqtree`, or place ASVs into
  Greengenes2/WoL with EPA-ng (roadmap).
* ONT output is consensus OTUs (default) or zOTUs (`--ont_denoiser unoise`), not
  exact ASVs; mixing them with Illumina/PacBio ASVs in one table means the
  same organism can appear as different features.
* Ion Torrent (single-end short reads) is not supported yet.
* Long-read branches do not attempt read-level demultiplexing (barcodes are
  assumed removed).

## Roadmap

* Reference-tree phylogenetic placement (EPA-ng + gappa against Greengenes2 /
  Web of Life) as an alternative to de novo MAFFT+FastTree.
* Multi-amplicon (mixed-primer) support via per-primer-set sub-runs.
* In-pipeline demultiplexing of index-hopped/barcoded reads.
* `Emu`-style exact-match long-read taxonomy.
* nf-core schema + automated `docs/parameters.md` generation.
* SeqKit-based FastQ → ASV provenance report.