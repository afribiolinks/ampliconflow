#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# dada2_illumina.R — DADA2 ASV inference for Illumina paired-end amplicons
# ---------------------------------------------------------------------------
# Inputs  (--input-dir, default "."):  <sample>.trimmed_R1.fastq.gz / <sample>.trimmed_R2.fastq.gz
#                                     (plain <sample>_R1.fastq.gz / _R2 also accepted)
# Outputs:                           <prefix>_asv_seqs.fasta
#                                    <prefix>_asv_counts.tsv   (long: asv_id, sample, count)
#                                    <prefix>_read_tracking.tsv
#                                    <prefix>_error_profile.png
#                                    versions.yml
# Local ASV ids are branch-local; the pipeline re-addresses them by content hash
# in the merge step, so they only need to be unique within this task.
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
arg_num  <- function(flag, default) suppressWarnings(as.numeric(arg_val(flag, as.character(default))))
arg_bool <- function(flag, default) toupper(arg_val(flag, as.character(default))) %in% c("TRUE", "T", "1", "YES", "Y")

prefix   <- arg_val("prefix", "illumina")
in_dir   <- arg_val("input-dir", ".")
truncF   <- arg_num("trunc-len-f", 0)
truncR   <- arg_num("trunc-len-r", 0)
maxeeF   <- arg_num("max-ee-f", 2)
maxeeR   <- arg_num("max-ee-r", 2)
truncQ   <- arg_num("trunc-q", 2)
minlen   <- arg_num("min-len", 20)
maxlen   <- arg_num("max-len", 0)
pool_arg <- tolower(arg_val("pooling", "true"))
pooling  <- if (pool_arg == "pseudo") "pseudo" else pool_arg %in% c("true", "t", "1", "yes")
omegaA   <- arg_num("omega-a", 1e-40)
threads  <- max(1L, suppressWarnings(as.integer(arg_val("threads", "1"))))
minov    <- arg_num("min-overlap", 12)

suppressPackageStartupMessages({
  library(dada2)
  library(ggplot2)
})

message("dada2_illumina.R | dada2 ", as.character(packageVersion("dada2")),
        " | R ", paste(R.version$major, R.version$minor, sep = "."))

fnsF <- sort(Sys.glob(file.path(in_dir, "*_R1.fastq.gz")))
fnsR <- sort(Sys.glob(file.path(in_dir, "*_R2.fastq.gz")))
if (length(fnsF) == 0) stop("No *_R1.fastq.gz files found in ", in_dir)
if (length(fnsF) != length(fnsR)) stop("Unequal numbers of R1/R2 files")
samples  <- sub("(\\.trimmed)?_R1\\.fastq\\.gz$", "", basename(fnsF))
samplesR <- sub("(\\.trimmed)?_R2\\.fastq\\.gz$", "", basename(fnsR))
if (!identical(samples, samplesR)) stop("R1/R2 file names do not pair up: ",
                                        paste(setdiff(union(samples, samplesR), intersect(samples, samplesR)), collapse = ", "))

dir.create("filt", showWarnings = FALSE)
filtFs <- file.path("filt", paste0(samples, "_F.fastq.gz"))
filtRs <- file.path("filt", paste0(samples, "_R.fastq.gz"))

filt_args <- list(
  fwd = fnsF, filt = filtFs, rev = fnsR, filt.rev = filtRs,
  truncQ = truncQ, maxN = 0, maxEE = c(maxeeF, maxeeR),
  rm.phix = TRUE, compress = TRUE, multithread = threads, verbose = TRUE
)
if (truncF > 0 && truncR > 0) filt_args$truncLen <- c(truncF, truncR)
if (minlen > 0) filt_args$minLen <- minlen
if (maxlen > 0) filt_args$maxLen <- maxlen

out <- do.call(dada2::filterAndTrim, filt_args)
rownames(out) <- samples
if (sum(out[, "reads.out"]) == 0) {
  stop(paste0("No reads survived quality filtering (truncLen=",
             truncF, "/", truncR, ", maxEE=", maxeeF, "/", maxeeR,
             "). Try relaxing --trunc_len_f/--trunc_len_r or --max_ee_f/--max_ee_r."))
}

# Drop empty samples from downstream processing (kept as zeros in the tracking table)
keep <- out[, "reads.out"] > 0
filtFs_k <- filtFs[keep]; filtRs_k <- filtRs[keep]; samples_k <- samples[keep]
message(sprintf("Quality filter: %d/%d samples retain reads", sum(keep), length(keep)))

# ---- error learning -------------------------------------------------------
errF <- dada2::learnErrors(filtFs_k, multithread = threads)
errR <- dada2::learnErrors(filtRs_k, multithread = threads)

png(paste0(prefix, "_error_profile.png"), width = 1800, height = 1200, res = 130)
p1 <- plotErrors(errF, nominal = TRUE) + ggtitle("Forward reads")
p2 <- plotErrors(errR, nominal = TRUE) + ggtitle("Reverse reads")
print(gridExtra::grid.arrange(p1, p2, ncol = 2))
dev.off()

# ---- denoise --------------------------------------------------------------
derepFs <- dada2::derepFastq(filtFs_k, verbose = TRUE)
derepRs <- dada2::derepFastq(filtRs_k, verbose = TRUE)
if (length(samples_k) == 1) { derepFs <- list(derepFs); derepRs <- list(derepRs) }  # single sample
names(derepFs) <- samples_k; names(derepRs) <- samples_k

ddF <- dada2::dada(derepFs, err = errF, multithread = threads, pool = pooling, OMEGA_A = omegaA)
ddR <- dada2::dada(derepRs, err = errR, multithread = threads, pool = pooling, OMEGA_A = omegaA)

if (length(samples_k) == 1) {  # dada() returns a bare object for a single sample
  if (inherits(ddF, "dada")) { ddF <- list(ddF); names(ddF) <- samples_k }
  if (inherits(ddR, "dada")) { ddR <- list(ddR); names(ddR) <- samples_k }
}
mergers <- dada2::mergePairs(ddF, derepFs, ddR, derepRs,
                             minOverlap = minov, maxMismatch = 0, verbose = TRUE)
if (length(samples_k) == 1 && is.data.frame(mergers)) { mergers <- list(mergers); names(mergers) <- samples_k }
seqtab <- dada2::makeSequenceTable(mergers)
if (ncol(seqtab) == 0) stop("No read pairs merged (mergePairs needs >= ", minov, " bp overlap). ",
                           "Truncation lengths may be too short for this amplicon: lower or disable ",
                           "--trunc_len_f/--trunc_len_r so R1 + R2 still overlap.")
# pooled inference -> pooled bimera detection; otherwise DADA2's per-sample consensus
bimera_method <- if (isTRUE(pooling)) "pooled" else "consensus"
seqtab <- dada2::removeBimeraDenovo(seqtab, method = bimera_method, multithread = threads, verbose = TRUE)

if (ncol(seqtab) == 0) stop("DADA2 produced zero ASVs — inspect the error profile and read tracking table.")

# ---- read tracking --------------------------------------------------------
getN <- function(x) sum(dada2::getUniques(x))
nF <- rep(0L, length(samples)); names(nF) <- samples
nR <- nF; nM <- nF
nF[samples_k] <- sapply(ddF[samples_k], getN)
nR[samples_k] <- sapply(ddR[samples_k], getN)
nM[samples_k] <- sapply(mergers[samples_k], getN)
nC <- rep(0L, length(samples)); names(nC) <- samples
nC[rownames(seqtab)] <- rowSums(seqtab)
track <- cbind(out, denoisedF = nF, denoisedR = nR, merged = nM, nonchim = nC)
write.table(track, paste0(prefix, "_read_tracking.tsv"), sep = "\t",
            quote = FALSE, col.names = NA)

# ---- outputs (branch-local ids) -------------------------------------------
tot <- colSums(seqtab)
ord <- order(-tot)
seqs <- colnames(seqtab)
ids <- sprintf("%s_asv_%05d", prefix, seq_along(seqs))

writeLines(
  c(rbind(paste0(">", ids[ord]), gsub("(.{80})", "\\1\n", seqs[ord], perl = TRUE))),
  paste0(prefix, "_asv_seqs.fasta")
)

cnt <- which(seqtab > 0, arr.ind = TRUE)
long <- data.frame(
  asv_id = ids[cnt[, "col"]],
  sample = rownames(seqtab)[cnt[, "row"]],
  count  = as.integer(seqtab[cnt]),
  stringsAsFactors = FALSE
)
long <- long[order(long$asv_id, long$sample), ]
write.table(long, paste0(prefix, "_asv_counts.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

message(sprintf("Wrote %d ASVs across %d samples.", length(seqs), nrow(seqtab)))

writeLines(c(
  "DADA2_ILLUMINA:",
  paste("  r:", paste(R.version$major, R.version$minor, sep = ".")),
  paste("  dada2:", as.character(packageVersion("dada2"))),
  paste("  ggplot2:", as.character(packageVersion("ggplot2"))),
  paste("  gridExtra:", as.character(packageVersion("gridExtra")))
), "versions.yml")
