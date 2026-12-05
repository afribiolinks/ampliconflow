# AmpliconFlow app (browser and offline)

A single-page app that analyses sequencing reads **in the web browser**: files are read on the
user's own computer and never uploaded. It runs from any static web host, from claude.ai, or
offline through `local/` (`python app.py`, or the pip package's `ampliconflow` command).

## What it analyses

| Data | Platforms | What you get |
|---|---|---|
| **16S amplicons** (bacteria, archaea) | Illumina, PacBio HiFi, Nanopore | every read classified (Kaiju-style) or sequence variants; chloroplast / mitochondria reads recognised |
| **ITS amplicons** (fungi) | Illumina, PacBio HiFi, Nanopore | the same, against NCBI RefSeq fungal ITS or UNITE 10.2 |
| **Shotgun metagenomes** | Illumina, PacBio HiFi, Nanopore | taxonomic profile from the 16S rRNA reads, antibiotic resistance genes (resistome) |

Reference databases (step 4): NCBI RefSeq 16S / fungal ITS (default), or the wider **GTDB release 232**
(16S, 74,078 species; better for environmental and gut samples full of uncultured bacteria) and **UNITE 10.2**
(fungal ITS, 112,579 species hypotheses; the standard for fungi). See [validation/VALIDATION.md](validation/VALIDATION.md)
for when each names more reads correctly.

**AmpliconFlow Shotgun** is the same app with only the shotgun workflow (`AF_MODE=shotgun python3 build.py <dir>` builds
`ampliconflow-shotgun.html`; `build_all.sh` also makes its offline kit `ampliconflow-shotgun-local.zip`).

Public data: step 2 loads studies or runs from **ENA / NCBI SRA by accession** (PRJNA…, PRJEB…, SRP…, SRR…, ERR…) and
streams the reads from ENA into the analysis; only the accessions are sent to ENA.

No limits on file size, read number or read length: every mode streams the reads sample by sample (only the per-read
results are kept), and long shotgun reads are screened in overlapping 4 kb windows so each gene on a read counts.
Time is the only cost (about 2,500 Illumina pairs or 30,000 shotgun reads per second on 3 threads).

Input: FASTQ or FASTA (optionally gzip or BGZF-compressed, including several .gz files joined with
`cat`; any name ending .gz / .gzip / .bgz — the content decides the format), PacBio unaligned BAM. Files
are streamed, so shotgun files of several gigabytes work. ZIP / tar archives must be extracted first.

Every report has: read quality (FastQC / MultiQC-style: length, per-read quality, GC, N; Illumina
quality along the read), Krona-style chart, composition bars, donuts, heatmap, abundance tables for each
rank, alpha diversity (observed, Chao1, Shannon, Simpson, Pielou) and rarefaction curves, Bray–Curtis
PCoA, **PERMANOVA** and Kruskal–Wallis / Mann–Whitney tests between groups (exact permutation p-values,
and the smallest p-value the design allows), ALDEx2-style differential abundance, contaminants
(decontam prevalence rule against blanks), every figure as PNG, a ZIP with all figures and tables,
phyloseq-ready tables with an R loader, a **shareable single-file HTML report**, and a **methods
paragraph** with the actual settings, numbers and references.

Sample types and groups can be typed in, or imported from a sample sheet (CSV/TSV with sample, type,
group; QIIME 2 metadata files work).

## Classification methods (choose in step 4, or run two and compare)

| Method | How | Comparable to |
|---|---|---|
| **Kaiju-style** (default) | exact matches + alignment; named only as deep as the identity allows | Kaiju (nucleotide), with identity thresholds |
| **Kraken 2-style + Bracken** | every 31-base k-mer looked up exactly, LCA per k-mer, highest-weighted root-to-leaf path (`--confidence`, ≥ 2 hits); Bracken re-estimation per rank from expected rates (`build_bracken.js`, like `bracken-build`) | Kraken 2 + Bracken; Kraken-format reports with NCBI taxids, Bracken output files |
| **Naive Bayes** (sequence variants) | RDP method: 8-base words, genus classes, 100 bootstraps on 1/8 of the words, minimum bootstrap 80 % (settable); species only on exact match | DADA2 `assignTaxonomy` + `addSpecies`, QIIME 2 naive Bayes classifiers |

These are reimplementations on the app's NCBI RefSeq index (not the original programs or their
SILVA / Greengenes / UNITE databases). They were checked against the original programs on the same
reference sequences ([validation/VALIDATION.md](validation/VALIDATION.md)): on the mothur MiSeq SOP data the
app's sequence variants included 224 of DADA2's 232 ASVs (99.96 % of DADA2's reads) and all 20 mock strains,
naive Bayes names never contradicted DADA2 `assignTaxonomy`, genus profiles differed by a median Bray–Curtis of
0.025, Faith's PD and UniFrac equal phyloseq's to 10⁻¹⁵, and PERMANOVA gave the same results; Kraken 2-style +
Bracken profiles matched Kraken 2.1.3 + Bracken within Bray–Curtis 0.04 on a mock community and a PacBio
sample (0.21 on mouse gut samples full of genera without close references). On three mock communities of
known composition (mockrobiota) the app's genus precision, recall and distance to the true composition matched
real DADA2 run on the same reads, and its family shares were within 0.12–0.65 percentage points of DADA2's. For the original tools use the
Nextflow pipeline: DADA2 + `assignTaxonomy` is its default, and `--run_kraken2` adds Kraken 2 + Bracken.

Same test reads for all three (leave-out = 150 species removed from the index):

| | Species present: genus right / wrong | Species left out: genus right / wrong | Left out: wrong species named |
|---|---|---|---|
| Kaiju-style | 98 % / 0 % | 86 % / 6 % | 3 % |
| Kraken 2-style (confidence 0) | 97 % / 0 % | 91 % / 7 % | 81 % |
| Kraken 2-style (confidence 0.1) | 75 % / 0 % | 50 % / 1 % | 4 % |
| Naive Bayes (bootstrap 80 %) | 95 % / 1 % | 93 % / 2 % | 0 % |

Genus abundance on the V3–V4 example (error vs truth, total variation): Kaiju-style 1.2 %, Kraken-style
6.4 %, + Bracken 9.9 %. Bracken moved *Bacillus* reads (which the k-mer method scattered over genera
recently split from *Bacillus*) to *Lysinibacillus*, the most abundant genus of the family; on full-length
PacBio reads all were within 1.5 %.

## How it works

* **Classify every read (amplicons)** — Kaiju's method on nucleotides (`kaiju16s/`): maximum exact
  matches in an FM-index (both strands), alignment of the best references, lowest common ancestor of
  the references within 0.2 % of the best identity, cut back to the rank the identity supports.
  16S: species 99.5 %, genus 94.5 %, family 86.5 %, order 82 %, class 78.5 %, phylum 75 % (Yarza et al.
  2014; species raised after a leave-out test). ITS: class to genus from Vu et al. 2019 (80.9, 81.2,
  88.5, 94.3 %), species 99.5 %. Reads are filtered first (N, expected errors, length).
* **Chloroplast and mitochondria** — the 16S index also holds chloroplast 16S and mitochondrial SSU
  rRNA genes from NCBI RefSeq organelle genomes under the domain `Organelle`, so plant-feed and host
  organelle reads are recognised instead of being misnamed as Cyanobacteriota / Pseudomonadota.
* **Read preparation (classify every read)** — Illumina pairs are merged first and the merged read is
  filtered (≤ 2 expected errors); unmerged pairs use read 1 trimmed at the first 4-base window below Q20
  (Trimmomatic SLIDINGWINDOW:4:20). Primers are found among the common pairs (≥ 50 % of sampled reads) and cut.
  Per-sample minimum abundance (default 2 reads and 0.01 %): rarer taxa are pooled as "Rare" and not
  counted for richness (Chao1 is then not reported).
* **Sequence variants** — automatic truncation of Illumina reads (FIGARO-like: the longest lengths within 2 %
  of the most pairs kept, ≥ 20 bases of overlap over the 99th-percentile amplicon), quality filter, pair
  merging, primer removal, UNOISE3-style denoising
  (Illumina) or 97 % indel-tolerant grouping (long reads), per-sample minimum of 2 reads (as DADA2 infers
  variants per sample), chimera check after DADA2's `isBimera`
  (prefix of one more abundant parent + suffix of another, aligned; long-read groups may differ by
  0.2 %); variants are then named by the Kaiju-style or naive Bayes classifier. **Variant tree**: pairwise
  global edit distances (Myers' bit-parallel algorithm), Jukes–Cantor, neighbour-joining, midpoint root
  (`variant_tree.nwk`, also loaded by the phyloseq script) → **Faith's PD**, **unweighted and weighted
  UniFrac** with PCoA and PERMANOVA.
* **Contaminants** — decontam's prevalence rule when blanks are marked; without blanks the report says
  "not assessable" and lists common kit / reagent contaminant genera above 1 % (Salter et al. 2014).
* **Names** — NCBI taxonomy; optional SILVA 138-style phylum and class names for comparison with SILVA /
  QIIME 2 results.
* **Shotgun metagenomes** — every read is screened against (1) the 16S + organelle index: reads from
  16S rRNA genes (about 0.1–0.3 % of bacterial reads) give the taxonomic profile, as in phyloFlash; ties
  within 1.5 differences go to the common ancestor, because one sequencing error moves a 150-base read by
  0.7 %; and (2) 8,569 acquired resistance genes of the NCBI AMRFinderPlus Reference Gene Catalog
  (point-mutation, virulence and stress genes left out): a read counts at ≥ 90 % identity (allele at
  99 %). Abundance: copies per 16S rRNA gene copy, Σ(reads ÷ gene length) ÷ (16S reads ÷ 1,432) as in
  ARGs-OAP, and reads per million. Mates of a pair are screened as two reads.
* Single reads are not checked for chimeras (Kaiju does not either): on a real gut sample a
  reference-based read check flagged 27 % of reads, because organisms without close references match
  different references along their length. Use sequence variants or the pipeline for chimera removal.

Not in the browser: functional profiles (e.g. HUMAnN), assembly and genome binning (MAGs),
point-mutation resistance and virulence genes, full Kraken2 / MetaPhlAn databases. Use the Nextflow
pipeline, or nf-core/mag and nf-core/taxprofiler on a server, for those.

## Files

* `template.html`, `engine.js`, `build.py` — the page (`build.py` inlines the scripts and primer presets)
* `gzscan.js` — finds the parts of joined (multi-member) gzip files, which browsers' own decoder stops at
* `kaiju16s/kaiju16s.js` — FM-index, MEM search, alignment, LCA (browser + Node)
* `kaiju16s/build_index.py` — builds an index from NCBI RefSeq Targeted Loci (16S, fungal ITS) with NCBI
  taxonomy, or from any FASTA + lineage table (`--custom`, used for the resistance genes)
* `kaiju16s/extract_organelle_rrna.py` — chloroplast 16S / mitochondrial SSU genes from RefSeq organelle
  genomes (streamed)
* `kaiju16s/prepare_amr.py` — acquired resistance genes from the AMRFinderPlus database
* `kaiju16s/make_examples.js`, `make_its_examples.js`, `make_shotgun_examples.js` — example data simulated
  from real RefSeq sequences and genomes
* `validation/` — scripts and results of the comparison with Kraken 2,
  Bracken, DADA2, MAFFT + FastTree and phyloseq ([VALIDATION.md](validation/VALIDATION.md))
* `local/` — offline app (`app.py`, `start_windows.bat`, `start_mac_linux.sh`) and `build_local.py`
  (ZIP kit + pip wheel)
* `build_all.sh` — rebuilds everything from NCBI: `bash demo/build_all.sh <work-dir>`
  (needs python3 with numpy + pydivsufsort, node ≥ 18, curl; 30–60 minutes). The GitHub workflow
  `.github/workflows/app-release.yml` runs it on each release and publishes the app on GitHub Pages.

## Accuracy checks (simulated reads)

16S
* All references present, 300 HiFi-like reads: 0 wrong assignments at any rank; 88 % named to species.
* 150 species removed from the index: family never wrong, genus 93 % correct, a wrong species named for 5 % of reads.
* Organelle genes not in the index: 150/150 chloroplast genes (148/150 as 440 bp fragments) named Chloroplast;
  140/150 mitochondrial SSU genes named Mitochondria (10 unclassified, divergent animal 12S).
* Real PacBio HiFi gut sample (21,569 reads): adding the organelle references changed 4 reads, each to a
  closer chloroplast/mitochondria match.
* Example data: genus correct for 99.6 % (Illumina V3–V4), 100 % (PacBio), 99 % (Nanopore, 2 % read errors).

ITS (20,372 RefSeq ITS sequences)
* Species present: genus never wrong; species named for 82 % of full-length and 54 % of 300-base ITS2 reads
  (wrong species 0.3 %).
* 150 species removed: wrong species 2.7 % (full length) / 5.3 % (ITS2); genus right 47 %, wrong 4 % / 8 %.
  With the published 98.41 % species threshold a wrong species was named for 15 % of these reads.
* Example data: genus shares within 0.5 percentage points of the truth on all three platforms.

Shotgun (100,000 Illumina 2 × 150 reads from 7 real genomes + 30 % non-bacterial DNA)
* 16S reads: 85 % of reads from 16S genes found (misses mostly run off the gene end); of those named to
  genus 95 % were right; most 150-base fragments are named only to family. No false hits from non-bacterial DNA.
* Resistance genes: 76 % of reads from resistance genes found; family calls agreed with the genome content
  (blaCTX-M / blaKPC / blaTEM in Klebsiella, vanB cluster in E. faecalis, abaF / blaOXA / blaADC in
  A. baumannii, tet(L) in B. subtilis, tet(J) in Proteus …).
* Speed: about 30,000 reads per second on 3 threads (1,000,000 reads in 34 s), 210 MB of browser memory.
