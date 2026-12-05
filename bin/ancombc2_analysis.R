#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# ancombc2_analysis.R — bias-corrected differential abundance (ANCOM-BC2)
# ---------------------------------------------------------------------------
# --formula is an R model formula, e.g. "~ batch + condition"; its variables
# must be metadata columns (validated in main.nf). Control samples and samples
# with a missing value in any formula variable are excluded.
#
# Output ancombc2_results.tsv — one row per taxon x model term:
#   taxon, kingdom..species, term, log_fold_change (natural log, bias-corrected),
#   se, W, p_value, q_value, significant, passed_sensitivity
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

counts_path <- arg_val("counts", "asv_table_final.tsv")
tax_path    <- arg_val("taxonomy", "asv_taxonomy.tsv")
meta_path   <- arg_val("metadata", NULL)
run_flag    <- toupper(arg_val("run", "FALSE")) %in% c("TRUE", "T", "1", "YES")
formula_str <- trimws(arg_val("formula", ""))
prev_cut    <- as.numeric(arg_val("prev-cut", 0.10))
lib_cut     <- as.numeric(arg_val("lib-cut", 0))
threads     <- max(1L, suppressWarnings(as.integer(arg_val("threads", "1"))))

RANKS <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")
RES_COLS <- c("taxon", RANKS, "term", "log_fold_change", "se", "W", "p_value", "q_value",
              "significant", "passed_sensitivity")
LOG_LINES <- character(0)
logline <- function(...) { m <- paste0(...); LOG_LINES <<- c(LOG_LINES, m); message(m) }

placeholder <- function(note) {
  logline(note)
  writeLines(paste(RES_COLS, collapse = "\t"), "ancombc2_results.tsv")
  writeLines(c("note", note), "ancombc2_global_results.tsv")
  png("ancombc2_volcano.png", width = 800, height = 500, res = 120)
  plot.new(); text(0.5, 0.5, note); invisible(dev.off())
  writeLines(LOG_LINES, "ancombc2_log.txt")
  writeLines(c("ANCOMBC2:", "  status: skipped"), "versions.yml")
  quit(save = "no", status = 0)
}

if (!run_flag) placeholder("differential abundance not requested (--run_diffabund false)")
if (formula_str == "") placeholder("no --da_formula given")
if (is.null(meta_path) || !file.exists(meta_path)) placeholder("no metadata available")

suppressPackageStartupMessages({ library(ANCOMBC); library(ggplot2) })

fix_formula <- trimws(sub("^~", "", formula_str))
vars <- all.vars(stats::as.formula(paste("~", fix_formula)))
logline("ANCOM-BC2 ", as.character(packageVersion("ANCOMBC")), " | formula: ~ ", fix_formula)

x <- read.delim(counts_path, check.names = FALSE, sep = "\t")
counts <- as.matrix(x[, -1, drop = FALSE]); storage.mode(counts) <- "integer"
rownames(counts) <- as.character(x[[1]])

meta <- read.delim(meta_path, sep = "\t", check.names = FALSE, comment.char = "",
                   colClasses = "character", na.strings = character(0))
rownames(meta) <- meta$sample
miss <- setdiff(vars, colnames(meta))
if (length(miss)) placeholder(paste("formula variables missing from metadata:", paste(miss, collapse = ", ")))

smp <- intersect(colnames(counts), rownames(meta))
ctrl <- meta[smp, "control_type"]
smp <- smp[is.na(ctrl) | ctrl == ""]
complete <- vapply(smp, function(s) all(!is.na(meta[s, vars]) & meta[s, vars] != ""), logical(1))
if (any(!complete)) logline("excluded (missing value in a formula variable): ", paste(smp[!complete], collapse = ", "))
smp <- smp[complete]
if (length(smp) < 4) placeholder(sprintf("only %d usable samples — ANCOM-BC2 needs more", length(smp)))

md <- meta[smp, vars, drop = FALSE]
for (v in vars) {
  num <- suppressWarnings(as.numeric(md[[v]]))
  if (all(!is.na(num))) { md[[v]] <- num } else {
    md[[v]] <- factor(md[[v]])
    if (nlevels(md[[v]]) < 2) placeholder(sprintf("variable '%s' has a single level among usable samples", v))
  }
}
cnt <- counts[, smp, drop = FALSE]
cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]

tax <- tryCatch({
  t <- read.delim(tax_path, sep = "\t", check.names = FALSE, colClasses = "character",
                  na.strings = character(0), comment.char = "")
  rownames(t) <- t[[1]]; t
}, error = function(e) NULL)

# one categorical variable with >= 3 levels -> also run the global test
cat_vars <- vars[vapply(vars, function(v) is.factor(md[[v]]), logical(1))]
group_var <- if (length(cat_vars) >= 1 && nlevels(md[[cat_vars[length(cat_vars)]]]) >= 3) cat_vars[length(cat_vars)] else NULL

fm <- names(formals(ANCOMBC::ancombc2))
bc_args <- list(fix_formula = fix_formula, rand_formula = NULL, p_adj_method = "holm",
                prv_cut = prev_cut, lib_cut = lib_cut, s0_perc = 0.05,
                group = group_var, struc_zero = FALSE, neg_lb = FALSE, alpha = 0.05,
                n_cl = threads, verbose = TRUE, global = !is.null(group_var),
                pairwise = FALSE, dunnet = FALSE, trend = FALSE, pseudo_sens = TRUE)
if ("meta_data" %in% fm) {
  # ANCOMBC >= 2.4 accepts a plain matrix + data.frame
  bc_args <- c(list(data = cnt, taxa_are_rows = TRUE, meta_data = md), bc_args)
} else {
  suppressPackageStartupMessages(library(phyloseq))
  bc_args <- c(list(data = phyloseq(otu_table(cnt, taxa_are_rows = TRUE), sample_data(md)),
                    tax_level = NULL), bc_args)
}
bc_args <- bc_args[intersect(names(bc_args), fm)]
set.seed(12345)
res <- tryCatch(do.call(ANCOMBC::ancombc2, bc_args),
                error = function(e) { logline("ancombc2 failed: ", conditionMessage(e)); NULL })
if (is.null(res) || !is.data.frame(res$res)) placeholder("ANCOM-BC2 failed — see ancombc2_log.txt")

r <- res$res
add_tax <- function(taxa) {
  m <- matrix("", nrow = length(taxa), ncol = length(RANKS), dimnames = list(NULL, RANKS))
  if (!is.null(tax)) {
    hit <- taxa %in% rownames(tax)
    for (k in intersect(RANKS, colnames(tax))) m[hit, k] <- tax[taxa[hit], k]
  }
  as.data.frame(m, stringsAsFactors = FALSE)
}
terms <- sub("^lfc_", "", grep("^lfc_", colnames(r), value = TRUE))
terms <- terms[terms != "(Intercept)"]
col_or <- function(prefix, term, fill) {
  nm <- paste0(prefix, term); if (nm %in% colnames(r)) r[[nm]] else rep(fill, nrow(r))
}
long <- do.call(rbind, lapply(terms, function(tm) {
  data.frame(taxon = r$taxon, add_tax(r$taxon), term = tm,
             log_fold_change = round(col_or("lfc_", tm, NA), 5),
             se = round(col_or("se_", tm, NA), 5),
             W = round(col_or("W_", tm, NA), 5),
             p_value = signif(col_or("p_", tm, NA), 5),
             q_value = signif(col_or("q_", tm, NA), 5),
             significant = as.logical(col_or("diff_", tm, FALSE)),
             passed_sensitivity = as.logical(col_or("passed_ss_", tm, NA)),
             stringsAsFactors = FALSE, check.names = FALSE)
}))
if (is.null(long) || !nrow(long)) placeholder("ANCOM-BC2 returned no per-taxon estimates")
long <- long[order(long$term, long$q_value, long$p_value), RES_COLS]
write.table(long, "ancombc2_results.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")
logline(sprintf("taxa tested: %d | terms: %s | significant (q < 0.05) rows: %d",
                length(unique(long$taxon)), paste(terms, collapse = ", "), sum(long$significant, na.rm = TRUE)))

if (!is.null(res$res_global) && is.data.frame(res$res_global)) {
  g <- res$res_global
  write.table(cbind(taxon = g$taxon, add_tax(g$taxon), g[, setdiff(colnames(g), "taxon"), drop = FALSE]),
              "ancombc2_global_results.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")
} else {
  writeLines(c("note", "global test not run (needs one categorical variable with >= 3 levels)"),
             "ancombc2_global_results.tsv")
}

long$sig <- ifelse(long$significant %in% TRUE, "q < 0.05", "n.s.")
p <- ggplot(long, aes(x = log_fold_change, y = -log10(pmax(p_value, 1e-300)), color = sig)) +
  geom_point(size = 1.8, alpha = 0.85) +
  facet_wrap(~ term, scales = "free") +
  scale_color_manual(values = c("n.s." = "grey55", "q < 0.05" = "firebrick"), name = NULL) +
  labs(x = "bias-corrected log fold change (natural log)", y = expression(-log[10]~p),
       title = "ANCOM-BC2 differential abundance") +
  theme_minimal(base_size = 11)
ggsave("ancombc2_volcano.png", p, width = 8, height = 5, dpi = 150)

writeLines(LOG_LINES, "ancombc2_log.txt")
writeLines(c("ANCOMBC2:",
  paste("  r:", paste(R.version$major, R.version$minor, sep = ".")),
  paste("  ANCOMBC:", as.character(packageVersion("ANCOMBC")))), "versions.yml")
