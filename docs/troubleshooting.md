# Troubleshooting

## "No reads survived quality filtering"

`filterAndTrim` discards reads shorter than `trunc_len_f`/`trunc_len_r`.
If your truncation lengths exceed the read length after primer trimming,
everything is discarded.

*Check:* open `dada2_illumina/illumina_read_tracking.tsv` and compare the
`input` and `filtered` columns.

*Fix:* lower `--trunc_len_f/--trunc_len_r`, or set both to `0` (no truncation)
and rely on `--max_ee_f/--max_ee_r` alone. For 2×250 V4 data, no truncation is
typical; for 2×300 V3–V4, start with 250/200.

## "No pairs merged" / "No read pairs merged"

R1 and R2 must still overlap by at least 12 bp after primer removal and
truncation. For V3–V4 (≈ 420 bp insert) with 2×300 reads, `--trunc_len_f 250
--trunc_len_r 200` leaves ~30 bp overlap; shorter truncation breaks merging.

## "Process requirement exceeds available memory/CPUs"

Cap the requests to your machine: `--max_cpus 4 --max_memory 12.GB`.

## DADA2 `learnErrors` fails or produces a wild error profile

Cause: too few reads, or a quality distribution with no variance (e.g. all Q40).
Increase sequencing depth per sample, and check `illumina_error_profile.png`. A healthy profile has observed points (black)
lying on the fitted red line with ~1e-2 to ~1e-4 error rates.

## Everything is "Unassigned" at species level

* `addSpecies` performs **exact matching** against the species-assignment file.
  For 16S this is expected to be sparse; report genus-level results.
* Confirm `--ref_addspecies_16s` points to an existing file (the run log warns
  when it does not and species matching is skipped).

## ITS reads are poorly classified / mixed orientation

* Use the UNITE **dynamic (developer)** release, not a static release.
* `--tax_try_rc true` (default) lets `assignTaxonomy` search the reverse strand.
* ITS amplicons vary in length: relax `--min_len`/`--max_len` for the Illumina
  branch, and consider `--tax_method sintax` as a cross-check.

## Long reads: most reads are discarded by the EE/length filter

* The filter allows `--pacbio_maxee_rate` (0.01) / `--ont_maxee_rate` (0.05)
  expected errors per base. For older ONT chemistry (R9.4) raise the ONT rate
  to 0.08–0.10, or set an absolute cap with `--lr_maxee`.
* Check the length window printed at start-up covers your amplicon after
  primer removal; override with `--lr_min_len/--lr_max_len`.
* Check `cutadapt_primer_se/<sample>.cutadapt.log`: if few reads contain both
  primers, the primer pair (or `--primer_mismatch`) is wrong.

## Long reads (ONT): "no OTUs with size >= 8"

Too few reads per cluster. Lower `--vsearch_minsize`, or lower
`--ont_cluster_id` (e.g. 0.95) for noisier reads.

## Long reads: DADA2 `PacBioErrfun` "error rates could not be estimated"

Insufficient reads, or the reads are not CCS. Either supply more reads or switch
to `--pacbio_denoiser unoise`. (See also benjjneb/dada2#1798, #2217.)

## decontam finds nothing / a method is skipped

`decontam_summary.txt` lists which methods ran and why others were skipped.

* **prevalence** needs negative controls: `control_type = negative` in the
  samplesheet, or a `control_type` / `sample_type` / `control` metadata column
  (`blank`, `NTC`, `extraction` … are recognised).
* **frequency** needs the DNA concentration of every sample in a metadata
  column named `dna_conc`, `conc`, `concentration`, `dna_concentration`,
  `quant_reading` or `qubit`.

## ANCOM-BC2 exits with "formula variables missing from metadata"

The variables in `--da_formula` must be column names of the metadata file (after
renaming: see `prepare_metadata/metadata_report.txt`). Metadata ids are matched
to samplesheet names after both are sanitised.

## Nextflow/Docker permission errors on mounted volumes

The `docker` profile runs containers as the invoking user
(`docker.runOptions = '-u $(id -u):$(id -g)'`). If an image refuses to run as an
arbitrary uid, remove that line from `nextflow.config`.

## Resuming gives "Process ... input file not found"

Never delete files inside `work/`. If you must clean up, delete the whole
`work/` directory and the `.nextflow*` logs together, so the cache is rebuilt
consistently.