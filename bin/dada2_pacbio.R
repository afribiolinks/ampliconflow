#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# dada2_pacbio.R — DADA2 ASV inference for PacBio HiFi (CCS) full-length amplicons
# ---------------------------------------------------------------------------
# Inputs  (--input-dir): <sample>.filtered.fastq.gz (primer-trimmed, EE/length filtered)
# Outputs:       <prefix>_asv_seqs.fasta, <prefix>_asv_counts.tsv (long),
#                <prefix>_read_tracking.tsv, versions.yml
# Uses the PacBio CCS error model (PacBioErrfun); no truncation is applied
# because reads are full-length amplicons.
# ---------------------------------------------------------------------------

.args <- commandArgs(trailingOnly = TRUE)
arg_val <- function(flag, default = NULL) {
  # accepts both "--flag value" (what the modules pass) and "--flag=value"
  key <- paste0("--", flag)
  for (i in seq_along(.args)) {
    a <- .args[i]
    if (identical(a, key)) {
      if (i < length(.args) && !startsWith(.args[i + 1], "--")) {
        v <- .args[i + 1]
        return(if (is.na(v) || v == "") default else v)
      }
      return(default)
    }
    if (startsWith(a, paste0(key, "="))) {
      v <- substring(a, nchar(key) + 2)
      return(if (is.na(v) || v == "") default else v)
    }
  }
  default
}
arg_num <- function(flag, default) suppressWarnings(as.numeric(arg_val(flag, as.character(default))))

prefix  <- arg_val("prefix", "pacbio")
in_dir  <- arg_val("input-dir", ".")
minlen  <- arg_num("min-len", 1000)
maxlen  <- arg_num("max-len", 0)
omegaA  <- arg_num("omega-a", 1e-40)
threads <- max(1L, suppressWarnings(as.integer(arg_val("threads", "1"))))
maxee   <- arg_num("max-ee", 10)   # permissive: reads are already CCS-filtered

suppressPackageStartupMessages(library(dada2))

message("dada2_pacbio.R | dada2 ", as.character(packageVersion("dada2")),
        " | R ", paste(R.version$major, R.version$minor, sep = "."))

fns <- sort(Sys.glob(file.path(in_dir, "*.fastq.gz")))
if (length(fns) == 0) stop("No *.fastq.gz files found in ", in_dir)
samples <- sub("(\\.filtered)?\\.fastq\\.gz$", "", basename(fns))

dir.create("filt", showWarnings = FALSE)
filt <- file.path("filt", paste0(samples, ".fastq.gz"))
# Callahan et al. 2019 (full-length 16S HiFi): minQ = 3, no truncation, no phiX screen
filt_args <- list(fnFs = fns, filFs = filt, minQ = 3, maxN = 0, maxEE = maxee,
                  rm.phix = FALSE, compress = TRUE, multithread = threads, verbose = TRUE)
if (minlen > 0) filt_args$minLen <- minlen
if (maxlen > 0) filt_args$maxLen <- maxlen
out <- do.call(dada2::filterAndTrim, filt_args)
rownames(out) <- samples

keep <- out[, "reads.out"] > 0
if (!any(keep)) stop("No PacBio reads survived filtering — check --lr_min_len/--lr_max_len/--lr_maxee")
filt_k <- filt[keep]; samples_k <- samples[keep]

err <- dada2::learnErrors(filt_k, errorEstimationFunction = dada2::PacBioErrfun,
                          multithread = threads)
derep <- dada2::derepFastq(filt_k, verbose = TRUE)
if (length(filt_k) == 1) derep <- list(derep)   # a single file returns a bare derep object
names(derep) <- samples_k
dd <- dada2::dada(derep, err = err, multithread = threads, pool = TRUE, OMEGA_A = omegaA,
                  BAND_SIZE = 32)
if (inherits(dd, "dada")) { dd <- list(dd); names(dd) <- samples_k }   # single sample
seqtab <- dada2::makeSequenceTable(dd)
seqtab <- dada2::removeBimeraDenovo(seqtab, method = "pooled", multithread = threads, verbose = TRUE)

if (ncol(seqtab) == 0) stop("DADA2 produced zero ASVs from the PacBio branch")

getN <- function(x) sum(dada2::getUniques(x))
nD <- rep(0L, length(samples)); names(nD) <- samples
nD[samples_k] <- sapply(dd[samples_k], getN)
nC <- rep(0L, length(samples)); names(nC) <- samples
nC[rownames(seqtab)] <- rowSums(seqtab)
track <- cbind(out, denoised = nD, nonchim = nC)
write.table(track, paste0(prefix, "_read_tracking.tsv"), sep = "\t", quote = FALSE, col.names = NA)

tot <- colSums(seqtab); ord <- order(-tot)
seqs <- colnames(seqtab)
ids <- sprintf("%s_asv_%05d", prefix, seq_along(seqs))
writeLines(
  c(rbind(paste0(">", ids[ord]), gsub("(.{80})", "\\1\n", seqs[ord], perl = TRUE))),
  paste0(prefix, "_asv_seqs.fasta"))

cnt <- which(seqtab > 0, arr.ind = TRUE)
long <- data.frame(asv_id = ids[cnt[, "col"]],
                   sample = rownames(seqtab)[cnt[, "row"]],
                   count = as.integer(seqtab[cnt]), stringsAsFactors = FALSE)
long <- long[order(long$asv_id, long$sample), ]
write.table(long, paste0(prefix, "_asv_counts.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

message(sprintf("PacBio branch: %d ASVs across %d samples.", length(seqs), nrow(seqtab)))

writeLines(c(
  "DADA2_PACBIO:",
  paste("  r:", paste(R.version$major, R.version$minor, sep = ".")),
  paste("  dada2:", as.character(packageVersion("dada2")))
), "versions.yml")