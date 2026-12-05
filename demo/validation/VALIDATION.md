# Validation against the standard tools and known mock communities

The app reimplements Kraken 2 + Bracken, DADA2-style sequence variants with naive Bayes naming, and
QIIME 2-style phylogenetic diversity, so that it can run in a web browser. This report compares it with the
original programs, run on the **same reference sequences** (the app's NCBI RefSeq 16S + organelle set,
exported with `dumpref.js`), so that differences come from the methods and not from the databases.

Programs: Kraken 2 2.1.3, Bracken 2.9, DADA2 1.30.0, MAFFT 7.505, FastTree 2.1.11, phyloseq 1.46.0,
vegan 2.6.4 (Ubuntu 24.04 packages; Bracken from GitHub).

Data:
* **mothur MiSeq SOP** (Kozich et al. 2013; the data of the DADA2 tutorial): 19 mouse gut samples (Early /
  Late), Illumina MiSeq 2 × 250 V4, and a mock community of 20 known strains (`HMP_MOCK.v35.fasta`).
  152,360 read pairs.
* A real **PacBio HiFi** full-length 16S sample (black soldier fly gut, 21,569 reads).

## Sequence variants (ASVs) vs DADA2

DADA2 ran with the parameters of the official tutorial (`truncLen = c(240, 160)`, `maxEE = 2`,
`removeBimeraDenovo(method = "consensus")`, `assignTaxonomy(minBoot = 80)`), see `dada2_sop.R`. The app ran
with its defaults (automatic truncation, UNOISE3-style denoising, per-sample minimum of 2 reads, naive Bayes
naming at 80 % bootstrap).

| | DADA2 1.30 | App |
|---|---|---|
| Reads kept | 124,249 (81.5 %) | 139,791 (91.8 %) |
| ASVs | 232 | 307 |
| ASVs found by both (identical sequence) | 224 | 224 |
| Share of each tool's reads in shared ASVs | 99.96 % | 98.2 % |
| Mock community: variants / exact matches to the 20 strains | 20 / 20 | 24 / 20 |
| Mock reads in exact strain variants | 100 % | 99.8 % |

The app's extra 83 ASVs carry 1.8 % of its reads. Most differ from a DADA2 ASV by 1–4 bases (DADA2 uses a
quality-aware error model; UNOISE3 uses abundance only). Lowering UNOISE's alpha or raising the minimum size
did not remove them without also losing real ASVs (`sweep.js`), so the UNOISE3 defaults were kept.

Taxonomy of the 224 shared ASVs (app naive Bayes vs DADA2 `assignTaxonomy`, both at 80 % bootstrap, same
references): **no ASV was given a different name at any rank**. Phylum: 216 same, 7 unassigned by both, 1 named
only by the app. Family: 168 same, 17 named only by the app, 1 only by DADA2. Genus: 52 same, 163 unassigned by
both (mouse gut genera without close relatives in RefSeq), 4 only the app, 5 only DADA2. (Bootstrap
confidence is random, so borderline ASVs can go either way, even between two DADA2 runs.)

Genus composition per sample (share of reads, app vs DADA2): median Bray–Curtis dissimilarity **0.025**
(max 0.042; mock 0.021).

## Diversity vs DADA2 + MAFFT/FastTree + phyloseq/vegan

The standard workflow (as QIIME 2 `align-to-tree-mafft-fasttree`): DADA2 ASVs, MAFFT alignment, FastTree
(GTR), midpoint root, rarefied to the smallest sample, phyloseq `UniFrac` (normalised), vegan Bray–Curtis and
`adonis2` (9,999 permutations), Faith's PD. The app: its own ASVs, neighbour-joining tree on pairwise
alignment distances, rarefied to the smallest sample.

**Implementation check** (identical counts and tree given to both): the app's Faith's PD, unweighted and
weighted UniFrac equal phyloseq's to within 1 × 10⁻¹⁵ (`impl_check.js`), on DADA2 tables with the FastTree tree
and on the app's tables with its own tree.

**Tree method** (same app ASVs, app neighbour-joining tree vs MAFFT + FastTree): UniFrac distances correlate
r = 0.985 (unweighted) and 0.995 (weighted).

**End to end** (app vs standard workflow, each with its own ASVs and tree):

| | Correlation between samples |
|---|---|
| Bray–Curtis distances | r = 0.987 |
| Weighted UniFrac | r = 0.983 |
| Unweighted UniFrac | r = 0.873 (presence-based, so affected by the extra low-abundance ASVs) |
| Shannon index | Spearman ρ = 0.965 |
| Observed ASVs | ρ = 0.809 |
| Faith's PD | ρ = 0.751 |

PERMANOVA Early vs Late:

| Distance | App R² (p) | Standard R² (p) |
|---|---|---|
| Bray–Curtis | 0.43 (0.001) | 0.43 (0.0002) |
| Unweighted UniFrac | 0.39 (0.001) | 0.41 (0.0001) |
| Weighted UniFrac | 0.38 (0.001) | 0.37 (0.0007) |

(The app's p-values come from 999 permutations, so 0.001 is the smallest it reports.)

## Kraken 2-style + Bracken vs Kraken 2 + Bracken

Real Kraken 2 database built from the same sequences (`kraken2-build --no-masking`, k = 35, ℓ = 31), Bracken
tables for 250 and 1,500 bases. Kraken 2 classified read pairs (`--paired`), as usually done; the app
classified merged pairs. Genus profiles compared with Bray–Curtis dissimilarity (0 = identical):

| Sample | Kraken report | Bracken genus |
|---|---|---|
| MiSeq SOP mock community | 0.039 | 0.037 |
| PacBio HiFi gut sample | 0.039 | 0.043 |
| MiSeq SOP mouse gut samples (median of 19) | 0.207 | 0.216 |

In the mock community and the PacBio sample every major genus agreed to within 1 percentage point. In mouse
gut samples the differences are in Muribaculaceae genera without close references (for example *Duncaniella*:
25.8 % with Kraken 2, 15.6 % with the app in sample F3D0): there the k-mer evidence is weak, and Kraken 2's
minimizers and pairing of mates break the ties differently from the app's all-k-mer lookup. For such samples
use the Kaiju-style default (named only as deep as the identity allows), sequence variants, or the pipeline's
`--run_kraken2`.

## Known truth: mock communities (version 0.5.0)

Three mock communities of known composition from [mockrobiota](https://github.com/caporaso-lab/mockrobiota)
(real Illumina MiSeq V4 runs, 515F/806R primers still in the reads), compared with real DADA2 run on the same
reads with the same references (`dada2_mock.R`: `trimLeft = c(19, 20)`, `truncLen = c(240, 160)`). Expected genus
and family of every strain from NCBI taxonomy (`mock_truth.py`); scoring in `mock_score.py`, results in
`mock_scores.json`. A taxon counts as detected at ≥ 0.1 % of the reads named at that rank. Precision = detected
taxa that are in the mock; recall = mock taxa detected; Bray–Curtis against the expected shares (0 = identical).

| Mock | Method | Exact strain variants | Genus precision | Genus recall | Genus Bray–Curtis | Family error (pp) vs expected | vs DADA2 |
|---|---|---|---|---|---|---|---|
| mock-18: 15 cloned 16S genes, even | **DADA2 1.30 (real)** | 14 of 14 ASVs | 0.92 | 0.73 | 0.31 | 2.08 | – |
| | App: variants + naive Bayes | 14 of 16 | 0.85 | 0.73 | 0.33 | 2.04 | 0.16 |
| | App: classify reads, Kaiju-style | – | 0.93 | 0.87 | **0.23** | 1.71 | 0.29 |
| | App: Kraken-style + Bracken | – | 0.50 | 0.87 | 0.25 | – | – |
| mock-22: 20 strains (HMP), even genomic DNA | **DADA2 1.30 (real)** | 22 of 26 | 1.00 | 0.88 | 0.18 | 1.65 | – |
| | App: variants + naive Bayes | 21 of 25 | 1.00 | 0.88 | 0.18 | 1.39 | 0.65 |
| | App: classify reads, Kaiju-style | – | 1.00 | 0.94 | **0.15** | 1.10 | 0.52 |
| | App: Kraken-style + Bracken | – | 0.88 | 0.88 | 0.24 | – | – |
| mock-16: 49 bacteria + 10 archaea, even genomic DNA | **DADA2 1.30 (real)** | 59 of 73 | 0.88 | 0.88 | 0.33 | 1.14 | – |
| | App: variants + naive Bayes | 59 of 70 | 0.90 | 0.86 | 0.34 | 1.34 | 0.12 |
| | App: classify reads, Kaiju-style | – | 0.86 | 0.84 | 0.37 | 1.21 | 0.20 |
| | App: Kraken-style + Bracken | – | 0.81 | 0.77 | 0.43 | – | – |

"Family error" is the mean absolute difference of family shares in percentage points. Against DADA2 on the
same reads and references the app's family shares differ by 0.12–0.65 points. No method reaches the expected
shares exactly (Bray–Curtis 0.15–0.37 even for DADA2): PCR and 16S copy-number bias move real mock
communities away from their nominal composition. The Kaiju-style classifier is the most accurate method on
two of three mocks; the Kraken-style + Bracken method has the lowest genus precision (it names extra genera),
so it is offered for comparison with Kraken studies, not as the default.

The mock-12 "Extreme" community (27 strains) was also run: every method, DADA2 included, found only 6 of the
16 expected genera above 0.1 % (the reads are 53 % *Bacteroides*, 38 % *Phocaeicola*), so it cannot separate the
methods; the app's genus profile differed from DADA2's by Bray–Curtis 0.009.

## Enterobacteriaceae and the reference taxonomy

`enterobacterales_v3v4.js` cuts the V3–V4 amplicon (341F/805R) out of all 377 Enterobacterales references and
classifies it: 375 (99.5 %) are named to the right NCBI family with the Kaiju-style classifier (none to a wrong
family, 2 only to order) and 367 (97 %) with naive Bayes (2 to a wrong family, 8 only to order). V3–V4 is therefore not why Enterobacteriaceae look smaller than in SILVA ≤ 132,
Greengenes or RDP results: those references put *Proteus*, *Morganella*, *Providencia*, *Serratia*, *Erwinia*,
*Pantoea*, *Pectobacterium* and *Hafnia* into Enterobacteriaceae, while NCBI (and SILVA ≥ 138) place them in
Morganellaceae, Yersiniaceae, Erwiniaceae, Pectobacteriaceae and Hafniaceae. The report now shows
Enterobacteriaceae in the older sense next to the NCBI families when they are present.

## Wider reference databases: GTDB (16S) and UNITE (ITS), version 0.6.0

Step 4 now offers a second reference for each marker. Both are built by `build_all.sh` from the original
releases and bundled with the app (nothing is sent anywhere during analysis):

* **GTDB release 232** (Parks et al. 2022; CC BY-SA 4.0): the 16S gene of every species representative,
  at least 1,000 bases: 74,078 species in 18,500+ genera (NCBI RefSeq 16S: 27,979 sequences), plus the same
  chloroplast and mitochondria references. **Contamination screen** (`gtdb_screen.js`, `screen_gtdb.py`):
  GTDB takes 16S genes from genome assemblies, and some assemblies carry a 16S gene of another organism (an
  *Enterococcus faecalis* 16S in a "*Veillonella*" genome, an *Escherichia coli* 16S in a "*Collinsella*"
  metagenome-assembled genome). Every GTDB 16S was classified against the NCBI type-strain index; 243 genes ≥ 97 %
  identical to a type strain of another major phylum or class were removed. Contaminants of groups without close
  type strains cannot be found this way; one remains visible in mock-16 (*Desulfovibrio* named *Alloprevotella*).
* **UNITE general FASTA release 10.2** (20 November 2026; Abarenkov et al. 2024; CC BY 4.0): one sequence per
  fungal species hypothesis, 112,579 sequences, 32,498 named species in 5,706 genera (NCBI RefSeq ITS: about
  20,000 sequences). UNITE placeholder names ("unidentified", "…_gen_Incertae_sedis", "Genus_sp") become
  unassigned ranks.

**16S: which reference names more, and more correctly** (Kaiju-style classifier; expected genera written in each
reference's own names, GTDB names taken from the strains' full-length 16S genes):

| Data | Reference | Reads named to genus | Genus precision | Genus recall | Bray–Curtis to truth |
|---|---|---|---|---|---|
| mock-16 (59 bacteria + archaea, many environmental) | NCBI RefSeq | 89 % | 0.86 | 0.84 | 0.37 |
| | GTDB r232 | 85 % | **0.88** | **0.86** | **0.32** |
| mock-18 (15 cloned 16S genes) | NCBI RefSeq | 87 % | 0.93 | 0.87 | 0.23 |
| | GTDB r232 | 86 % | **1.00** | 0.87 | 0.23 |
| mock-22 (20 human-associated strains, HMP) | NCBI RefSeq | **93 %** | **1.00** | **0.94** | **0.15** |
| | GTDB r232 | 62 % | 0.86 | 0.75 | 0.36 |
| MiSeq SOP mouse gut, 19 samples | NCBI RefSeq | 55 % | – | – | – |
| | GTDB r232 | **79 %** | – | – | – |
| PacBio HiFi insect gut sample | NCBI RefSeq | **56 %** | – | – | – |
| | GTDB r232 | 48 % | – | – | – |

GTDB names many more reads where organisms are uncultured (mouse gut: Muribaculaceae and other genera known only
from genomes). For well-studied cultured bacteria NCBI RefSeq is better: GTDB splits genera by genome phylogeny
(*Bacillus* / *Bacillus_A*, *Streptococcus* …) whose 16S genes are identical, and the read is then named only at
family. The app says this next to the choice.

**ITS: UNITE vs NCBI RefSeq on two real fungal mock communities** (mockrobiota mock-24 and mock-25: 8 fungi in
staggered amounts from 43 % to 0.04 %, Illumina MiSeq ITS2; detection ≥ 0.1 % of named reads):

| Mock | Reference | Reads named to genus | Genus precision | Genus recall | Bray–Curtis to truth |
|---|---|---|---|---|---|
| mock-24 | NCBI RefSeq ITS | 12 % | 0.60 | 0.38 | 0.95 |
| | **UNITE 10.2** | **85 %** | **0.86** | **0.75** | **0.33** |
| mock-25 | NCBI RefSeq ITS | 57 % | 0.67 | 0.50 | 0.48 |
| | **UNITE 10.2** | **93 %** | **1.00** | **0.88** | **0.18** |

With RefSeq ITS, *Amphinema*, *Schizosaccharomyces* and *Tylospora* (43 %, 43 % and 4 % of mock-24) were missing
altogether. The only "unexpected" genus with UNITE is *Linnemannia*, recently split from *Mortierella*, which
receives the *Mortierella alpina* reads. (This MiSeq run has very low quality after base 175 in both reads:
vsearch merged 0.1 % of the pairs, so about 70 % of reads are removed by the quality filter whichever reference is
used. Since 0.6.0 reads are cut at their first base of quality ≤ 2 before merging, as DADA2 `truncQ = 2`.)

## Stability between versions

`stability.js` runs the bundled example data (16S Illumina with three methods, PacBio, Nanopore, ITS) and
compares family and genus shares with `stability_baseline.json`; any taxon of ≥ 1 % whose share moves by more
than 0.5 percentage points is listed and the script fails. From 0.4.0 to 0.5.0 nothing moved.

## Reproduce

```bash
node dumpref.js <site>/db/ ref/                     # reference FASTA for Kraken 2 and DADA2
kraken2-build --add-to-library ref/kraken_refs.fna --db k2db --no-masking   # (k2db/taxonomy: names.dmp, nodes.dmp)
kraken2-build --build --db k2db
bracken-build -d k2db -k 35 -l 250
Rscript dada2_sop.R MiSeq_SOP ref dada2
mafft --auto dada2/asvs.fasta > asvs.aln.fasta && FastTree -nt -gtr asvs.aln.fasta > asvs.fasttree.nwk
Rscript div.R <table.csv> <tree.nwk> <out> rare|raw <id column>
node app_run.js <page url> MiSeq_SOP sheet.csv out.zip '{"n":20,"check":["#mode-variants","#pm-none","#vtax-nb"]}'
python3 compare.py <work dir>                        # writes results_summary.json
```

`results_summary.json` holds the numbers above.

Reference: Kozich JJ, Westcott SL, Baxter NT, Highlander SK, Schloss PD (2013) Development of a dual-index
sequencing strategy and curation pipeline for analyzing amplicon sequence data on the MiSeq Illumina sequencing
platform. Applied and Environmental Microbiology 79:5112–5120.
