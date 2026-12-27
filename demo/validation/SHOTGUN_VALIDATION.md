# Shotgun mode: validation on a real mock community

AmpliconFlow Shotgun 0.9.1 (offline app from the v0.9.1 release) and 0.9.2 (with genus re-estimation), NCBI RefSeq 16S reference,, run in headless
Chromium on a 4-core Linux machine. December 2026.

## Data and truth

| | |
|---|---|
| Run | **SRR12324251** (ENA/SRA, BioProject PRJNA648136): ZymoBIOMICS Microbial Community Standard, Illumina NovaSeq 6000, 2 × 150 bp |
| Size | 29,386,307 read pairs (58.8 million reads, 8.8 Gb) |
| Community | 8 bacteria (*P. aeruginosa*, *E. coli*, *S. enterica*, *L. fermentum*, *E. faecalis*, *S. aureus*, *L. monocytogenes*, *B. subtilis*) and 2 yeasts |
| Composition truth | 2 million read pairs mapped with minimap2 (`-x sr`) to Zymo's reference genomes (ZymoBIOMICS.STD.refseq.v2): 99.8% mapped. Read shares converted to expected 16S shares with each genome's 16S copy number and size |
| Resistance-gene truth | AMRFinderPlus 4.2.22 `--plus` (database 2026-10-29.1) on the 8 reference genomes: 27 AMR genes |
| Comparison tool | Kraken 2.1.3 + Bracken 3.0 with the Standard-8 database (2025-07-14), on all reads |

This sample does not have the label's equal 12% DNA per bacterium: the reads are 27% *P. aeruginosa*, 24% *S. enterica*,
22% *E. coli*, 11% *L. fermentum*, 7% *E. faecalis*, 3.7% *S. aureus*, 2.9% *B. subtilis* and 2.0% *L. monocytogenes*
(Gram-positive cells under-lysed, as is common). The truth used here is what is in the reads, not the label.

## Results

### Run

| | AmpliconFlow Shotgun 0.9.2 | Kraken 2 + Bracken |
|---|---|---|
| Time, all 58.8 million reads | 34 min (2,031 s; about 5.8 min per 10 million reads) | 6.5 min (2 threads) |
| Memory | about 0.9 GB (browser) | about 8 GB (database) |
| Reads used for the profile | 143,965 16S rRNA reads (0.24%) | 97.8% of all reads |

(The 0.9.1 run took 49 min because it shared the CPUs with Kraken 2 and the read mapping.)

### Resistance genes: validated

| | |
|---|---|
| True genes found | **27 of 27 (100%)**; with 400,000 reads already 25 of 27 |
| Reads on true genes | 104,196 (97.8% of resistance-gene reads) |
| Reads on genes not in the truth | 2,351 (2.2%): an unresolved beta-lactamase call (1,750 reads, 99.8% identity, very likely the *P. aeruginosa* / *S. aureus* beta-lactamases), *tmexD* (528 reads, 92% identity, a relative of the *P. aeruginosa* MexEF efflux pump) and 6 calls of 1–64 reads |

### Taxonomic profile (16S reads)

Expected 16S shares versus the share of reads named to each genus:

| Genus | Expected | 0.9.1 | **0.9.2** (re-estimation) | Kraken 2 + Bracken |
|---|---|---|---|---|
| *Salmonella* | 24.5% | 11.4% | **22.0%** | 32.7% |
| *Escherichia* (/*Shigella*) | 22.3% | 1.6% | **13.2%** | 14.4% |
| *Limosilactobacillus* | 21.2% | 39.2% | **23.3%** | 21.4% |
| *Pseudomonas* | 11.3% | 5.5% | **10.4%** | 11.0% |
| *Enterococcus* | 7.1% | 13.6% | **11.0%** | 7.1% |
| *Staphylococcus* | 5.8% | 10.3% | **6.7%** | 5.5% |
| *Bacillus* | 5.1% | 8.6% | **7.4%** | 5.1% |
| *Listeria* | 2.8% | 4.9% | **3.4%** | 2.7% |
| 16S reads named to genus | | 42% | 81% | |
| Named reads in the 8 true genera | | 94% | 97% | |
| **Bray–Curtis to the truth, genus** | | 0.41 | **0.12** | 0.085 |
| Bray–Curtis to the truth, family | | 0.16 | 0.11 | |

- In 0.9.1, 58% of 16S reads stopped above genus: 150-base 16S fragments of Enterobacteriaceae and *Pseudomonas* match
  several genera equally well (*E. coli* is identical to *Shigella*). Gram-positive reads were named more often, so they
  were over-represented about twofold among named reads.
- 0.9.2 shares those reads out among their tied genera in proportion to the uniquely named reads
  (expectation-maximisation, as Bracken does), only among genera with at least 0.5% of the uniquely named reads, and
  reports *Escherichia*/*Shigella* together. The threshold was chosen on the first 2 million pairs (Bray–Curtis 0.27
  without it, 0.11 with it) and then checked on all reads.
- Remaining bias: *E. coli* is still under-counted (13% vs 22%) because many of its 16S fragments are also identical
  to *Salmonella*; Kraken 2, which uses the whole genome, has the same problem in the other direction (8% of *E. coli*
  reads to *Salmonella*).

## Conclusion

- **Resistance genes: validated.** Every true gene was found, with few false calls, on real data.
- **Taxonomy: close to Kraken 2 + Bracken at genus level** (Bray–Curtis 0.12 vs 0.085) from 0.24% of the reads, after
  the 0.9.2 re-estimation. Genera that short 16S fragments cannot tell apart (*Escherichia* vs *Salmonella*) remain
  approximate; for precise genus or species shares in short-read shotgun data, Kraken 2 + Bracken in the Nextflow
  pipeline is still the reference.
- Speed matches the user guide (about 6 minutes per 10 million reads on 4 cores).
- One mock community, one sequencing run: further validation (other communities, HiFi/Nanopore runs, real gut samples)
  is welcome.

## Reproduce

Read shares: `minimap2 -ax sr zymo_genomes.fa R1 R2 | samtools view -F 0x904`; truth genes:
`amrfinder -n <genome> --plus`; Kraken: `kraken2 --paired --report`, `bracken -r 150 -l G`. The app was driven with
Playwright: Illumina paired-end, both FASTQ.gz files, "Quick preview" off, NCBI RefSeq reference.
