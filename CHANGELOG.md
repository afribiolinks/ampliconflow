# Changelog

## [Unreleased]

### Changed — offline download hidden
- The "Use it on your own computer, without internet" download is hidden in the app and the shotgun app, and the
  offline download links and install instructions are hidden on the website and in the user guide. The code
  (`demo/local/`, `build_local.py`, the in-browser kit builder) is kept; remove the `hidden` attribute on the
  `h-kit` section and the HTML comments in `website/` to show it again.

### Changed (app 0.9.2) — shotgun mode validated on real data; genus re-estimation
- **Validated on a real mock community** (ZymoBIOMICS D6300, SRR12324251, NovaSeq, 58.8 million reads) against read
  mapping to the reference genomes, Kraken 2 + Bracken and AMRFinderPlus: see `demo/validation/SHOTGUN_VALIDATION.md`.
  Resistance genes: 27 of 27 true genes found, 97.8% of resistance-gene reads on true genes.
- **Genus re-estimation for shotgun 16S reads**: reads whose tied references span several genera (common for 150-base
  reads, and more common in Enterobacteriaceae and *Pseudomonas* than in Gram-positive genera) are shared out among
  those genera in proportion to the uniquely named reads (expectation-maximisation, as in Bracken), among genera with
  at least 0.5% of the uniquely named reads. *Escherichia* and *Shigella* (identical 16S genes) are reported together.
  Genus Bray–Curtis distance to the truth: 0.41 → 0.12 (Kraken 2 + Bracken 0.085); reads named to genus 42% → 81%.
  The report says how many reads were placed this way, and the methods text describes it.
- The **"preview" label is removed** from the shotgun mode and the AmpliconFlow Shotgun app (app, report, website,
  README); the report and user guide now state the validation result and its limits instead.
- The offline kits load their own copy of JSZip instead of requesting it from a CDN (no network request at all).

### Changed (app 0.9.0) — no limit on read number or read length
- The shotgun mode and the separate AmpliconFlow Shotgun app are labelled **preview** (app, report, website, README):
  tested on simulated reads only; validation on real data against Kraken 2 + Bracken and AMRFinderPlus is to follow.
- "Classify every read" and "Sequence variants" now stream every sample batch by batch (read 1 and read 2 in step)
  instead of loading all reads first: memory no longer grows with the number of reads, only with the per-read
  results. Results are unchanged (stability test; MiSeq SOP classification identical).
- Automatic truncation lengths are chosen from a random sample of each whole file (reservoir sampling, fixed seed)
  instead of the first reads, which come from flow-cell edges.
- Long shotgun reads (over 5 kb: HiFi, Nanopore) are screened in overlapping 4 kb windows, so several genes on one read
  are each found and counted (50 test reads with two resistance genes each: 100 of 100 genes found; before, one blurred
  hit per read).

### Added (app 0.8.0) — separate shotgun app
- **AmpliconFlow Shotgun**: a shotgun-only app built from the same source (`AF_MODE=shotgun python3 build.py`):
  page `ampliconflow-shotgun.html`, its own offline kit (`build_local.py --page=… --data=db,db_gtdb,db_amr,ex_shotgun
  --name=ampliconflow-shotgun-local`). Illumina, PacBio HiFi and Nanopore; 16S profile (NCBI RefSeq or GTDB),
  resistome, ENA loading, statistics and report.
- PacBio HiFi shotgun example (`make_shotgun_examples.js --hifi=1200`): the same four larvae and seven genomes as
  the Illumina example, ~8 kb reads.
- Checked on simulated HiFi metagenome reads (12 kb, 7 genomes): 79 of about 83 reads carrying 16S genes found,
  all 7 genera; 60 Mb screened in 14 s.

### Fixed (app 0.8.0)
- Resistance genes per 16S copy were over-estimated for long reads (a 10 kb read was weighted as if it covered the
  gene many times): each read now counts as at most one copy of a gene, for resistance genes and 16S alike.
  Unchanged for short reads.

### Added (app 0.7.0) — public data from ENA / NCBI SRA
- Step 2: "Load public data from ENA / NCBI SRA by accession" (study PRJNA/PRJEB/SRP/ERP, sample, run SRR/ERR/DRR).
  The run table shows sample, instrument, layout, strategy, reads and size; the platform is set automatically;
  reads are streamed from ENA straight into the analysis (optionally only the first N reads of each run), with
  retries and resumed downloads (HTTP Range) when the connection drops. Only the accessions are sent to ENA.
  Checked: streaming the mock-12 run gave exactly the same result as the same reads read from disk.
- The offline app relays ENA requests (`/ena?url=`, ENA hosts only) for browsers that refuse cross-origin downloads.
- Single-end short reads (single-end Illumina, Ion Torrent, BGI): files without _R1/_R2 are classified as single
  reads (MiSeq SOP read 1 alone vs pairs: family profiles within Bray–Curtis 0.022); sequence variants still need pairs.
- The methods paragraph cites the ENA study accessions.

### Added (app 0.6.0) — wider reference databases
- Step 4 offers a second reference per marker, bundled with the app (no data leave the computer):
  **GTDB release 232** for 16S (74,078 species-representative 16S genes; 243 genes from contaminating contigs removed
  by a screen against the NCBI type-strain index) and **UNITE 10.2** for fungal ITS (112,579 species hypotheses).
  Both work with every classifier (Kaiju-style, Kraken-style + Bracken, naive Bayes) and with shotgun mode (GTDB).
- Validation on real data: UNITE named 85–93 % of reads of two fungal mock communities to genus (RefSeq ITS
  12–57 %) and cut the distance to the true composition from 0.95 / 0.48 to 0.33 / 0.18; GTDB named 79 % of mouse
  gut reads to genus (RefSeq 55 %), while RefSeq stays better for well-studied cultured bacteria (HMP mock).
- Illumina reads are cut at their first base of quality ≤ 2 before merging (as DADA2 truncQ = 2).
- `build_all.sh` downloads, screens and indexes GTDB and UNITE (`prepare_gtdb.py`, `gtdb_screen.js`,
  `screen_gtdb.py`, `prepare_unite.py`).

### Added (app 0.5.0) — reliability review of six V3–V4 libraries
- Report only what the data support: species capped at genus for 16S reads or variants shorter than 1,200 bases
  (kept as "unverified" candidates; option to show them); Chao1 and its citation removed when singletons were
  filtered; alpha diversity labelled genus-level (classify) or ASV-level, with the share of reads left out.
- "Checks on the data and design" card: contamination not assessable without blanks and reagent genera marked;
  dominance of three families (> 80 %); libraries under 5,000 reads and what rarefaction discards; carry-over
  check (minor taxa of shallow libraries vs the deepest library); no group tests with fewer than 3 libraries per
  group; confounded sample-sheet columns (e.g. site and material); Enterobacteriaceae in the SILVA ≤ 132 sense.
- Read retention table (`read_retention.csv`) with the share of pairs carrying both primers.
- Naive Bayes trained on the amplified region when the primers are known (QIIME 2 practice).
- Validation against three mockrobiota mock communities of known composition (precision, recall,
  Bray–Curtis per rank, with real DADA2 as comparison) and a version-to-version stability test (`stability.js`).

### Fixed (app 0.5.0)
- Sequence variants used only the first 20,000 reads of each Illumina file (5,000 for long reads); all reads are used now.
- Primers whose first bases are cut off at the read start were not recognised (reads were discarded).
- Read pairs longer than the amplicon (e.g. 2 × 300 on V4) did not merge; they are merged (staggered) now.
- Primers left in the form by the example data were used for your own files; they are cleared, and entered
  primers are used only when the reads carry them.

### Added (app 0.4.0) — after a review for publication
- Validation against the original tools on the same references (`demo/validation/VALIDATION.md`): Kraken 2.1.3,
  Bracken 2.9, DADA2 1.30, MAFFT + FastTree, phyloseq / vegan, on the mothur MiSeq SOP data (with mock
  community) and a PacBio HiFi sample.
- Sequence variants: variant tree (neighbour-joining on bit-parallel edit distances, midpoint root), Faith's PD,
  unweighted / weighted UniFrac with PCoA and PERMANOVA, `tree.nwk` for phyloseq; automatic FIGARO-like
  truncation of Illumina reads (reads kept on the SOP data 65 % → 92 %); per-sample minimum abundance (mock
  community: 36 → 24 variants, 20 exact).
- Classify every read: pairs merged before filtering, 3' quality trimming of unmerged read 1, automatic primer
  detection and removal, per-sample minimum abundance ("Rare" pool, not counted for richness).
- Contaminants "not assessable" without blanks, warning for common kit-contaminant genera (Salter et al. 2014),
  note when no groups were given; optional SILVA 138-style phylum / class names.

### Added (app 0.3.0)
- Two more classification methods next to the Kaiju-style default, for comparability with standard tools:
  Kraken 2-style k-mer LCA with Bracken re-estimation per rank (Kraken-format reports with NCBI taxids,
  Bracken output files; `build_bracken.js` makes the expected-rate tables like `bracken-build`), and a
  naive Bayes (RDP) classifier with bootstrap confidence for sequence variants (as DADA2 assignTaxonomy /
  QIIME 2). Optional side-by-side run with an agreement table.
- Indexes carry NCBI taxids for every rank (`taxidlineage.dmp`).
- App reads every kind of .gz: several gzip files joined together (`cat a.gz b.gz`, which browsers' own
  decoder stopped at, `gzscan.js`), any name ending .gz / .gzip / .bgz, uncompressed files named .gz; the
  format (FASTQ / FASTA / BAM) is taken from the content. Clear messages for ZIP, tar, bzip2, xz, zstd.
- Pipeline: `--run_kraken2` runs Kraken 2 + Bracken on the quality-filtered reads (`KRAKEN2_BRACKEN`).

### Added
- `FASTQC` on the raw reads of every platform (Illumina, PacBio, Nanopore), fed
  into MultiQC; before, MultiQC only had fastp statistics, so long reads had no
  raw-read quality, GC or length report (`--run_fastqc`, default `true`).
- Chloroplast / mitochondria removal (`--remove_organelles`, default `true`):
  ASVs with a taxonomy rank named Chloroplast or Mitochondria (SILVA, RDP) are
  dropped from the final tables and listed in `organelle_asvs.tsv`.
- Krona: per-sample `krona/*.krona.tsv` tables and an interactive `krona.html`
  (`--run_krona`, default `true`).
- Browser demo: read QC report, read filter before Kaiju-style classification,
  differential abundance (ALDEx2-style), phyloseq-ready export, organelle
  references, PNG figures, alignment-based chimera check for long-read groups.
- Browser / offline app 0.2.0 (`demo/`):
  - **Shotgun metagenomes**: every read screened against 16S rRNA + organelle genes (taxonomic
    profile, phyloFlash-style) and the NCBI AMRFinderPlus acquired-resistance genes (resistome,
    copies per 16S copy and reads per million); streamed, so multi-GB files work.
  - **Fungal ITS** amplicons (RefSeq ITS index; class–genus thresholds from Vu et al. 2019, species
    99.5% after a leave-out test).
  - **Input formats**: FASTA (multi-line, .gz), PacBio unaligned BAM, BGZF-compressed FASTQ.gz
    (previously failed: browsers' gzip decoder stops after the first block).
  - **Group statistics**: PERMANOVA and Kruskal–Wallis / Mann–Whitney with exact permutation p-values,
    and the smallest p-value the design allows.
  - **Sample sheet import** (CSV/TSV/QIIME 2 metadata) and template.
  - **Shareable report** (single HTML file) and a methods paragraph with references and citation.
  - Offline kit (`demo/local/`, Python standard library only) and a pip package (`ampliconflow`);
    `demo/build_all.sh` rebuilds everything from NCBI; release workflow for GitHub Pages / releases.

## [0.1.1] — 2026-11-07

Bug-fix release: 0.1.0 could not run end to end. Everything below was found in
review; the wiring is now checked by `-stub-run` in CI for every test profile.

### Fixed — pipeline could not start or finish
- `main.nf` had no `include` statements and `nextflow.config` never loaded
  `conf/base.config` / `conf/modules.config` (no containers, no resources).
- Several steps wrote an output with the same name as their staged input
  (`cat x > x`), truncating the upstream file — including the user's raw FASTQ
  and the merged ASV table. Every task now stages inputs into a subdirectory and
  outputs carry a step suffix.
- Platform branches with no samples still started DADA2 on an empty input and
  failed; MultiQC/report never ran when a branch was empty (`collect()` on an
  empty channel); `TAXONOMY_CH.versions` was invalid; `COLLECT_VERSIONS` staged
  ~20 files with the same name; `DIVERSITY` declared one output name three
  times and failed when disabled; container `ENTRYPOINT`s broke task launch.
- All R scripts parsed only `--flag=value`, but every module passes
  `--flag value`, so every R step silently ran on its defaults.
- `vsearch --sintax --tabular` is not a vsearch option (`--tabbedout`).
- An empty `--metadata ''` crashed the run.

### Fixed — wrong results
- Primer presets never loaded (commented header row): `--primer_set` silently
  disabled primer trimming. Unknown presets are now an error.
- `assignTaxonomy()` results were keyed by sequence, not ASV id, so every ASV
  was "Unassigned" downstream.
- The ONT branch never called `--cluster_unoise`; it kept exact duplicates with
  size ≥ 8, which yields ~nothing on real ONT reads. ONT now defaults to
  consensus OTUs (`--ont_denoiser cluster`); UNOISE3 is available in the
  correct order (derep → unoise → uchime3 → map).
- decontam's frequency method never ran (it needs DNA concentrations); it now
  reads a `dna_conc`-style metadata column and reports when it is skipped.
  Positive controls are excluded from the test.
- ANCOM-BC2 results were never parsed (`lfc_<term>` columns), so the output was
  always a placeholder. Results are now one row per taxon × term.
- Faith's PD called a non-existent `phyloseq::pd` (now `picante::pd`); "rarefied"
  metrics were computed on unrarefied counts (now `rrarefy` with a seed);
  MAFFT `--adjustdirection` renamed tips (`_R_`), silently disabling UniFrac;
  control samples set the rarefaction depth.
- Paired-end cutadapt used separate `-g`/`-a` adapters, so only one primer per
  read was trimmed on read-through; now linked adapters. `--discard-untrimmed`
  with no primers discarded every read.
- Long-read EE filter used an absolute 2.0 cap (drops nearly all 1.5 kb reads)
  and `--fastq_qmax 45` (fatal on modern ONT qualities); now a per-base rate
  and qmax 93.
- `blast_lca` could not read DADA2-formatted references and used a strict LCA;
  it now reads DADA2 / SINTAX / `ID lineage` headers and uses majority
  consensus (`--min_consensus`).
- Samplesheet `control_type` was never used downstream.
- Single-sample DADA2 runs broke list handling.

### Added
- `PREPARE_METADATA`: one validated sample table (sanitised ids, normalised
  controls, R-safe column names, report of unmatched rows).
- Up-front validation of every user input with readable errors (sample-name
  collisions, IUPAC primers, formula syntax, metric names, FASTQ existence,
  platform/R2 consistency) — no unvalidated user text reaches a shell.
- HTML report escapes all user-provided text.
- `--max_cpus/--max_memory/--max_time` caps; OOM retries scale memory.
- Relative FASTQ paths may be relative to the samplesheet's folder.
- `stub:` blocks in every module, `make stub`, `nextflow lint` in CI,
  apptainer profile, `--save_reads`, `--pacbio_denoiser`, `--ont_denoiser`,
  `--dada2_pooling pseudo`.

### Changed
- Requires Nextflow ≥ 25.04. R image pinned to one Bioconductor release
  (3.20 / R 4.4). BIOM output documented as BIOM 1.0 JSON (was mislabelled 2.1).
- Removed `--lr_denoiser`, `--unoise_minsize`, `--unoise_map_id`,
  `--dada2_nbthreads`, `--tax_cpu`, `--da_zero_cut`, `--email` (replaced or unused).

## [0.1.0] — 2026-11-06

### Added
- Initial public release.
- Illumina paired-end branch: lane merging, fastp QC/adapter trimming, cutadapt
  primer removal, DADA2 ASV inference (filterAndTrim → learnErrors → dada →
  mergePairs → removeBimeraDenovo).
- Long-read branch (PacBio HiFi / ONT): cutadapt primer removal, expected-error
  and length filtering, denoising via DADA2 `PacBioErrfun` (HiFi) or
  `vsearch --cluster_unoise` (ONT), reference-based chimera removal.
- Platform-agnostic ASV table normalisation with content-hash ASV identifiers.
- Taxonomy assignment via DADA2 naive-Bayes `assignTaxonomy` (+ species
  assignment), with `vsearch --sintax` and BLAST/LCA alternatives.
- Contamination screening with decontam (frequency + prevalence) and
  optional automatic contaminant removal.
- Phylogeny (MAFFT + FastTree), alpha/beta diversity (phyloseq/vegan), including
  UniFrac and Faith's PD, rarefaction curves with fixed seed.
- Bias-corrected differential abundance with ANCOM-BC2.
- MultiQC aggregation and a self-contained HTML report.
- Docker/Singularity/Conda support, GitHub Actions CI with a tiny synthetic
  test dataset, CITATION.cff, MIT license.