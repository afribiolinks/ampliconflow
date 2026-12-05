#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# decontam_contamination.R — identify contaminant ASVs with the decontam package
# ---------------------------------------------------------------------------
# Input metadata is the table written by PREPARE_METADATA: columns
#   sample, platform, control_type (negative | positive | empty), covariates...
#
# Methods
#   frequency : contaminant frequency is inversely related to input DNA
#               concentration. Needs a per-sample DNA concentration column in
#               the metadata (dna_conc, conc, concentration, quant_reading,
#               dna_concentration or qubit). Skipped, with a note, otherwise.
#   prevalence: contaminants are more prevalent in negative controls. Needs
#               samples with control_type = negative.
#   both      : union of the two.
# Positive controls (mock communities) are excluded from the test itself.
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

counts_path <- arg_val("counts", "asv_counts_wide.tsv")
tax_path    <- arg_val("taxonomy", "asv_taxonomy.tsv")
meta_path   <- arg_val("metadata", NULL)
run_flag    <- toupper(arg_val("run", "TRUE")) %in% c("TRUE", "T", "1", "YES")
method      <- tolower(arg_val("method", "both"))
threshold   <- as.numeric(arg_val("threshold", 0.1))
prev_thresh <- as.numeric(arg_val("prev-thresh", 0.5))

RANKS <- c("kingdom","phylum","class","order","family","genus","species")

read_wide <- function(path) {
  x <- read.delim(path, check.names = FALSE, sep = "\t")
  ids <- as.character(x[[1]])
  mat <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(mat) <- "integer"
  rownames(mat) <- ids
  mat
}

suppressPackageStartupMessages({
  library(ggplot2); library(decontam)
})

write_placeholder <- function(note) {
  hdr <- paste(c("asv_id", RANKS, "contaminant"), collapse = "\t")
  writeLines(c(hdr, paste0("# ", note)), "contaminants.tsv")
  writeLines(note, "decontam_summary.txt")
  png("decontam_plots.png", width = 800, height = 400, res = 120)
  plot.new(); text(0.5, 0.5, "decontam not run / not applicable", cex = 1.4); dev.off()
  writeLines(c("DECONTAM:", "  status: skipped"), "versions.yml")
}

counts <- read_wide(counts_path)
tax_in <- tryCatch(read.delim(tax_path, sep = "\t", check.names = FALSE, colClasses = "character",
                              na.strings = character(0), comment.char = ""),
                   error = function(e) NULL)
tax <- matrix("", nrow = nrow(counts), ncol = length(RANKS), dimnames = list(rownames(counts), RANKS))
if (!is.null(tax_in) && nrow(tax_in)) {
  rownames(tax_in) <- tax_in[[1]]
  common <- intersect(rownames(counts), rownames(tax_in))
  for (r in intersect(RANKS, colnames(tax_in))) tax[common, r] <- tax_in[common, r]
}

CONC_COLS <- c("dna_conc", "conc", "concentration", "dna_concentration", "quant_reading", "qubit")

meta <- NULL
if (!is.null(meta_path) && file.exists(meta_path) && file.size(meta_path) > 0) {
  meta <- read.delim(meta_path, sep = "\t", check.names = FALSE, comment.char = "",
                     colClasses = "character", na.strings = character(0))
  rownames(meta) <- meta$sample
}

if (!run_flag) { write_placeholder("decontam disabled (--run_decontam false)"); quit(save = "no", status = 0) }
if (nrow(counts) == 0 || ncol(counts) == 0) { write_placeholder("empty ASV table"); quit(save = "no", status = 0) }

samples_all <- colnames(counts)
ctrl <- if (!is.null(meta) && "control_type" %in% colnames(meta)) meta[samples_all, "control_type"] else rep("", length(samples_all))
ctrl[is.na(ctrl)] <- ""
names(ctrl) <- samples_all
pos_ids <- samples_all[ctrl == "positive"]
neg_ids <- samples_all[ctrl == "negative"]

# test on true samples + negative controls; drop positives and empty libraries
use <- samples_all[ctrl != "positive" & colSums(counts) > 0]
cnt <- counts[, use, drop = FALSE]
cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]
neg_vec <- ctrl[use] == "negative"
notes <- character(0)

conc_col <- NULL; conc <- NULL
if (!is.null(meta)) {
  hit <- intersect(CONC_COLS, tolower(colnames(meta)))
  if (length(hit)) {
    conc_col <- colnames(meta)[match(hit[1], tolower(colnames(meta)))]
    conc <- suppressWarnings(as.numeric(meta[use, conc_col]))
  }
}

freq_res <- prev_res <- NULL
if (method %in% c("frequency", "both")) {
  if (is.null(conc)) {
    notes <- c(notes, "frequency method skipped: no DNA-concentration column in the metadata (e.g. dna_conc)")
  } else if (any(is.na(conc) | conc <= 0)) {
    notes <- c(notes, sprintf("frequency method skipped: column '%s' has missing or non-positive values", conc_col))
  } else {
    freq_res <- tryCatch(
      decontam::isContaminant(t(cnt), method = "frequency", conc = conc, threshold = threshold),
      error = function(e) { notes <<- c(notes, paste("frequency method failed:", conditionMessage(e))); NULL })
  }
}
if (method %in% c("prevalence", "both")) {
  if (!any(neg_vec)) {
    notes <- c(notes, "prevalence method skipped: no negative controls (control_type = negative)")
  } else if (all(neg_vec)) {
    notes <- c(notes, "prevalence method skipped: every sample is a negative control")
  } else {
    prev_res <- tryCatch(
      decontam::isContaminant(t(cnt), method = "prevalence", neg = neg_vec, threshold = prev_thresh),
      error = function(e) { notes <<- c(notes, paste("prevalence method failed:", conditionMessage(e))); NULL })
  }
}

ids <- rownames(counts)
pick <- function(res, col, fill) {
  v <- rep(fill, length(ids)); names(v) <- ids
  if (!is.null(res)) v[rownames(res)] <- res[[col]]
  v
}
freq_cont <- pick(freq_res, "contaminant", FALSE); freq_p <- pick(freq_res, "p", NA_real_)
prev_cont <- pick(prev_res, "contaminant", FALSE); prev_p <- pick(prev_res, "p", NA_real_)
contaminant <- (as.logical(freq_cont) %in% TRUE) | (as.logical(prev_cont) %in% TRUE)

out <- data.frame(asv_id = ids,
                  as.data.frame(tax[ids, , drop = FALSE], stringsAsFactors = FALSE),
                  freq_p = round(as.numeric(freq_p), 5),
                  prev_p = round(as.numeric(prev_p), 5),
                  contaminant = ifelse(contaminant, "yes", "no"),
                  total_counts = as.integer(rowSums(counts)),
                  stringsAsFactors = FALSE, check.names = FALSE)
out <- out[order(-out$total_counts), ]
write.table(out, "contaminants.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")

n_cont <- sum(contaminant)
reads_cont <- sum(counts[contaminant, , drop = FALSE])
reads_all <- sum(counts)
pct_reads <- if (reads_all > 0) 100 * reads_cont / reads_all else 0

lines <- c(
  sprintf("ASVs examined             : %d", nrow(cnt)),
  sprintf("samples tested            : %d (positive controls excluded: %d)", length(use), length(pos_ids)),
  sprintf("negative controls         : %s", if (length(neg_ids)) paste(neg_ids, collapse = ", ") else "none declared"),
  sprintf("DNA concentration column  : %s", if (is.null(conc_col)) "none" else conc_col),
  sprintf("method requested          : %s", method),
  sprintf("methods run               : %s", paste(c(if (!is.null(freq_res)) "frequency", if (!is.null(prev_res)) "prevalence"), collapse = " + ")),
  sprintf("frequency threshold       : %s", threshold),
  sprintf("prevalence threshold      : %s", prev_thresh),
  "",
  sprintf("contaminant ASVs          : %d (%.2f%% of ASVs)", n_cont, 100 * n_cont / max(1, nrow(counts))),
  sprintf("reads in contaminant ASVs : %d (%.2f%% of all reads)", reads_cont, pct_reads))
if (length(notes)) lines <- c(lines, "", paste("NOTE:", notes))
top <- head(out[out$contaminant == "yes", ], 20)
lines <- c(lines, "", "Top flagged ASVs:",
           if (nrow(top)) sprintf("  %s  %s|%s|%s  freq_p=%s prev_p=%s  reads=%d",
                                  top$asv_id, top$phylum, top$genus, top$species,
                                  top$freq_p, top$prev_p, top$total_counts)
           else "  (none)")
writeLines(lines, "decontam_summary.txt")
for (n in notes) message("NOTE: ", n)

p1 <- NULL
if (!is.null(freq_res)) {
  rel <- sweep(cnt, 2, colSums(cnt), "/")
  df <- data.frame(conc = rep(conc, each = nrow(rel)), freq = as.vector(rel),
                   contaminant = rep(contaminant[rownames(cnt)], times = ncol(rel)))
  df <- df[df$freq > 0, ]
  p1 <- ggplot(df, aes(x = conc, y = freq, color = contaminant)) +
    geom_point(size = 1.2, alpha = 0.6) + scale_x_log10() + scale_y_log10() +
    scale_color_manual(values = c(`FALSE` = "grey40", `TRUE` = "firebrick"), name = "contaminant") +
    labs(x = "DNA concentration (log10)", y = "ASV frequency (log10)", title = "decontam: frequency") +
    theme_minimal(base_size = 11)
}
p2 <- NULL
if (!is.null(prev_res)) {
  pa <- cnt > 0
  df2 <- data.frame(neg = rowMeans(pa[, neg_vec, drop = FALSE]),
                    smp = rowMeans(pa[, !neg_vec, drop = FALSE]),
                    contaminant = contaminant[rownames(cnt)])
  p2 <- ggplot(df2, aes(x = neg, y = smp, color = contaminant)) +
    geom_jitter(width = 0.01, height = 0.01, size = 1.6) +
    scale_color_manual(values = c(`FALSE` = "grey40", `TRUE` = "firebrick"), name = "contaminant") +
    labs(x = "Prevalence in negative controls", y = "Prevalence in samples",
         title = "decontam: prevalence") +
    theme_minimal(base_size = 11)
}
png("decontam_plots.png", width = if (!is.null(p1) && !is.null(p2)) 1600 else 800,
    height = 600, res = 130)
if (!is.null(p1) && !is.null(p2)) {
  gridExtra::grid.arrange(p1, p2, ncol = 2)
} else if (!is.null(p1)) { print(p1) } else if (!is.null(p2)) { print(p2) } else {
  plot.new(); text(0.5, 0.5, "no decontam method could run — see decontam_summary.txt")
}
invisible(dev.off())

writeLines(c("DECONTAM:",
  paste("  r:", paste(R.version$major, R.version$minor, sep = ".")),
  paste("  decontam:", as.character(packageVersion("decontam")))),
  "versions.yml")
