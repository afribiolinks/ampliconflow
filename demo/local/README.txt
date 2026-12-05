AmpliconFlow 0.9 - microbiome analysis on your own computer
===========================================================

What it does
  * 16S amplicons (bacteria and archaea) and ITS amplicons (fungi): every read is
    classified on its own against NCBI RefSeq, the way Kaiju works; or reads are
    grouped into sequence variants first.
  * Shotgun metagenomes: a taxonomic profile from the 16S rRNA reads, and the
    antibiotic resistance genes (NCBI AMRFinderPlus catalogue) with their
    abundance per 16S copy.
  * Illumina, PacBio HiFi and Nanopore; FASTQ, FASTA (optionally .gz, also joined
    .gz files and BGZF) and PacBio unaligned BAM.
  * Three classification methods to choose from and compare: Kaiju-style
    (alignment, default), Kraken 2-style k-mers with Bracken re-estimation, and
    a naive Bayes classifier for sequence variants (as DADA2 / QIIME 2); Kraken
    reports and Bracken tables in the standard formats.
  * Read quality (FastQC-style), read filter, chloroplast / mitochondria
    detection, contaminants (decontam rule), alpha and beta diversity with
    PERMANOVA and group tests, differential abundance, figures as PNG, a
    shareable HTML report, a methods paragraph with references, and
    phyloseq-ready tables for R.

What you need
  * Python 3.8 or newer   (Windows: https://www.python.org/downloads/ ,
                           tick "Add python.exe to PATH" when installing)
  * Chrome, Edge, Firefox or Safari
  Nothing else: no Java, Docker, R or internet connection.

Start (from this folder)
  Windows       double-click  start_windows.bat
  Mac / Linux   open a terminal in this folder and run:  bash start_mac_linux.sh
  Any system    python app.py        (python3 app.py on Mac/Linux)

  Your browser opens at http://127.0.0.1:8765 . Keep the black window open
  while you work; close it (or press Ctrl+C) to stop.

  "python -m pip install -r requirements.txt" works but installs nothing:
  app.py uses only Python's standard library.

Or install it as a command (works from any folder)
  python -m pip install ampliconflow_local-0.9.0-py3-none-any.whl
  ampliconflow

Use
  1. Choose the type of data (16S, ITS or shotgun) and the platform.
  2. Drag in your files, or load the example data.
  3. Mark blanks / mock communities and give samples a group (e.g. diet A),
     or import a sample sheet (CSV with sample, type, group).
  4. Run. "Download all figures and tables (.zip)" and "Save report (.html)"
     save to your Downloads folder.

Privacy
  The page is served only to this computer (127.0.0.1). Your files are read by
  the browser and are never uploaded.

Public data (ENA / NCBI SRA)
  Step 2 can load published studies by accession (e.g. PRJNA..., SRR...). Only
  the accessions are sent to the European Nucleotide Archive; the reads are
  streamed from ENA. app.py relays these requests (to ENA addresses only) if
  the browser refuses to fetch them itself. Needs an internet connection.

Speed (4-core laptop)
  About 45 seconds for 20,000 full-length PacBio 16S reads; about 30,000
  shotgun reads per second (a 10-million-read sample in 5-6 minutes).

Reference data (choose in step 4)
  NCBI RefSeq Targeted Loci 16S rRNA (Bacteria + Archaea) and fungal ITS with
  NCBI taxonomy, or the wider GTDB release 232 (16S, CC BY-SA 4.0) and UNITE 10.2
  (fungal ITS, CC BY 4.0); chloroplast and mitochondrial rRNA genes from RefSeq organelle
  genomes; NCBI AMRFinderPlus Reference Gene Catalog (acquired resistance genes).

Not covered here (use the full Nextflow pipeline, or nf-core/mag and
nf-core/taxprofiler on a server): DADA2 ASVs with the PacBio error model, SILVA,
functional profiles, assembly and genome binning.

Developed by Afribiolink Academy, Afribiolink Scientific
  contact@afribiolinks.com  -  https://afribiolinks.com
  Licence: MIT (see LICENSE in the source code).

Third-party: JSZip 3.10.1 (MIT licence) in app/vendor/.
