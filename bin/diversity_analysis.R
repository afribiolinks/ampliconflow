#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# diversity_analysis.R — alpha/beta diversity, ordination, rarefaction
# ---------------------------------------------------------------------------
# Inputs : --counts   final wide ASV x sample table
#          --tree     newick (empty file = no phylogeny)
#          --metadata table from PREPARE_METADATA (sample, platform, control_type, ...)
# Outputs: alpha_diversity.tsv, beta_<metric>_distmat.tsv, beta_<metric>_pcoa.tsv,
#          diversity_rarefaction.png, diversity_alpha.png, diversity_pcoa_<metric>.png,
#          phyloseq_object.Rds, diversity_log.txt, versions.yml
#
# Two tracks, as the community expects:
#   rarefied      : counts subsampled without replacement to --depth with a
#                   fixed --seed (vegan::rrarefy). Alpha metrics, Bray-Curtis,
#                   Jaccard, UniFrac and Faith's PD use this track.
#   compositional : Aitchison distance = Euclidean distance of CLR-transformed
#                   raw counts (pseudo-count 0.5), no rarefaction.
# Negative/positive controls are excluded from diversity analyses.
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

counts_path  <- arg_val("counts", "asv_table_final.tsv")
tree_path    <- arg_val("tree", NULL)
meta_path    <- arg_val("metadata", NULL)
run_flag     <- toupper(arg_val("run", "TRUE")) %in% c("TRUE", "T", "1", "YES")
depth_opt    <- suppressWarnings(as.numeric(arg_val("depth", "0")))
seed_val     <- suppressWarnings(as.integer(arg_val("seed", "12345")))
alpha_mets   <- trimws(strsplit(arg_val("alpha", "observed,shannon,simpson,chao1,ace"), ",")[[1]])
beta_mets    <- trimws(strsplit(arg_val("beta", "bray,jaccard,aitchison"), ",")[[1]])
unifrac_vars <- trimws(strsplit(arg_val("unifrac", "unweighted,weighted"), ",")[[1]])

suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(ggplot2); library(ape)
})

LOG_LINES <- character(0)
logline <- function(...) { m <- paste0(...); LOG_LINES <<- c(LOG_LINES, m); message(m) }

write_versions <- function(extra = character(0)) {
  writeLines(c("DIVERSITY:",
    paste("  r:", paste(R.version$major, R.version$minor, sep = ".")),
    paste("  phyloseq:", as.character(packageVersion("phyloseq"))),
    paste("  vegan:", as.character(packageVersion("vegan"))),
    paste("  ape:", as.character(packageVersion("ape"))),
    extra), "versions.yml")
}

placeholder <- function(note) {
  logline(note)
  writeLines("sample\tnote", "alpha_diversity.tsv")
  png("diversity_rarefaction.png", width = 800, height = 500, res = 120)
  plot.new(); text(0.5, 0.5, note); invisible(dev.off())
  saveRDS(NULL, "phyloseq_object.Rds")
  writeLines(LOG_LINES, "diversity_log.txt")
  write_versions("  status: skipped")
  quit(save = "no", status = 0)
}

read_wide <- function(path) {
  x <- read.delim(path, check.names = FALSE, sep = "\t")
  ids <- as.character(x[[1]]); mat <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(mat) <- "integer"; rownames(mat) <- ids; mat
}

if (!run_flag) placeholder("diversity disabled (--run_diversity false)")

counts <- read_wide(counts_path)

meta <- NULL
if (!is.null(meta_path) && file.exists(meta_path) && file.size(meta_path) > 0) {
  meta <- read.delim(meta_path, sep = "\t", check.names = FALSE, comment.char = "",
                     colClasses = "character", na.strings = character(0))
  rownames(meta) <- meta$sample
}

# ---- sample selection ----------------------------------------------------
ctrl <- rep("", ncol(counts)); names(ctrl) <- colnames(counts)
if (!is.null(meta) && "control_type" %in% colnames(meta)) {
  hit <- intersect(colnames(counts), rownames(meta)); ctrl[hit] <- meta[hit, "control_type"]
}
if (any(ctrl != "")) logline("excluded control samples: ", paste(names(ctrl)[ctrl != ""], collapse = ", "))
cnt <- counts[, ctrl == "", drop = FALSE]
cnt <- cnt[, colSums(cnt) > 0, drop = FALSE]
cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]
if (ncol(cnt) == 0 || nrow(cnt) == 0) placeholder("no non-control samples with reads — diversity skipped")
samples <- colnames(cnt)
tot <- colSums(cnt)

# ---- tree ------------------------------------------------------------------
tree <- NULL
if (!is.null(tree_path) && file.exists(tree_path) && file.size(tree_path) > 0) {
  tree <- tryCatch(ape::read.tree(tree_path), error = function(e) {
    logline("WARNING: could not parse tree: ", conditionMessage(e)); NULL })
}
if (!is.null(tree)) {
  missing_tips <- setdiff(rownames(cnt), tree$tip.label)
  if (length(missing_tips)) {
    logline("WARNING: ", length(missing_tips), " ASVs are not in the tree — Faith's PD / UniFrac skipped.")
    tree <- NULL
  } else {
    tree <- ape::keep.tip(tree, rownames(cnt))
    tree <- if (requireNamespace("phangorn", quietly = TRUE)) phangorn::midpoint(tree)
            else ape::root(tree, outgroup = tree$tip.label[1], resolve.root = TRUE)
    tree$edge.length[is.na(tree$edge.length)] <- 0
  }
}
has_tree <- !is.null(tree) && ape::Ntip(tree) >= 3

# ---- rarefaction -----------------------------------------------------------
depth <- if (is.na(depth_opt) || depth_opt <= 0) min(tot) else floor(depth_opt)
depth <- max(1, depth)
logline(sprintf("rarefaction depth: %d (library sizes %d-%d, %d samples)", depth, min(tot), max(tot), length(tot)))
if (depth < 1000) logline("WARNING: rarefaction depth < 1000 reads; consider --diversity_depth to drop shallow samples")
keep <- tot >= depth
if (any(!keep)) logline("samples below depth (excluded from the rarefied track): ", paste(samples[!keep], collapse = ", "))
set.seed(seed_val)
rare <- t(vegan::rrarefy(t(cnt[, keep, drop = FALSE]), depth))
rare <- rare[rowSums(rare) > 0, , drop = FALSE]

# ---- alpha diversity -------------------------------------------------------
alpha <- data.frame(sample = samples, total_counts = as.integer(tot), rarefied = keep,
                    stringsAsFactors = FALSE)
est <- if (ncol(rare)) vegan::estimateR(t(rare)) else NULL
alpha_fun <- list(
  observed   = function(m) colSums(m > 0),
  shannon    = function(m) vegan::diversity(t(m), index = "shannon"),
  simpson    = function(m) vegan::diversity(t(m), index = "simpson"),
  invsimpson = function(m) vegan::diversity(t(m), index = "invsimpson"),
  chao1      = function(m) est["S.chao1", ],
  ace        = function(m) est["S.ACE", ])
for (m in alpha_mets) {
  v <- rep(NA_real_, length(samples)); names(v) <- samples
  if (ncol(rare)) v[colnames(rare)] <- alpha_fun[[m]](rare)
  alpha[[m]] <- round(unname(v), 5)
}
if (has_tree && ncol(rare)) {
  if (requireNamespace("picante", quietly = TRUE)) {
    pd <- picante::pd(t(rare), tree, include.root = TRUE)
    v <- rep(NA_real_, length(samples)); names(v) <- samples
    v[rownames(pd)] <- pd[, "PD"]
    alpha[["faith_pd"]] <- round(unname(v), 5)
    logline("Faith's PD computed on the rarefied table (midpoint-rooted tree).")
  } else logline("WARNING: picante not installed — Faith's PD skipped.")
}
alpha[["observed_raw"]] <- unname(colSums(cnt > 0))
alpha[["shannon_raw"]]  <- round(unname(vegan::diversity(t(cnt), index = "shannon")), 5)
write.table(alpha, "alpha_diversity.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ---- rarefaction curves (expected richness, analytic) ----------------------
dseq <- unique(floor(seq(1, max(tot), length.out = 30)))
rdf <- do.call(rbind, lapply(samples, function(s) {
  v <- cnt[, s]; d <- dseq[dseq <= sum(v)]
  data.frame(sample = s, depth = d, richness = as.numeric(vegan::rarefy(v, sample = d)))
}))
p_rare <- ggplot(rdf, aes(x = depth, y = richness, group = sample)) +
  geom_line(color = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = depth, linetype = "dashed", color = "firebrick") +
  labs(x = "Sequencing depth (reads)", y = "Expected ASV richness",
       title = sprintf("Rarefaction curves (dashed: depth = %d)", depth)) +
  theme_minimal(base_size = 11)
ggsave("diversity_rarefaction.png", p_rare, width = 8, height = 5, dpi = 150)

# ---- grouping variable for plots -------------------------------------------
grp_col <- NULL
if (!is.null(meta)) {
  skip <- c("sample", "control_type", "dna_conc", "conc", "concentration", "dna_concentration",
            "quant_reading", "qubit")
  cands <- setdiff(colnames(meta), skip)
  cands <- c(setdiff(cands, "platform"), intersect(cands, "platform"))
  for (cc in cands) {
    v <- meta[samples, cc]; v <- v[!is.na(v) & v != ""]
    nl <- length(unique(v))
    if (nl >= 2 && nl < length(samples)) { grp_col <- cc; break }
  }
}
grp_of <- function(s) if (is.null(grp_col)) rep("all", length(s)) else {
  v <- meta[s, grp_col]; v[is.na(v) | v == ""] <- "NA"; v }
if (!is.null(grp_col)) logline("plots coloured by metadata column: ", grp_col)

# ---- beta diversity --------------------------------------------------------
make_dist <- function(metric) {
  if (metric %in% c("bray", "jaccard")) {
    if (ncol(rare) < 3) return(NULL)
    return(vegan::vegdist(t(rare), method = metric, binary = (metric == "jaccard")))
  }
  if (metric == "aitchison") {
    if (ncol(cnt) < 3) return(NULL)
    lc <- log(t(cnt) + 0.5)
    return(stats::dist(lc - rowMeans(lc)))
  }
  if (grepl("_unifrac$", metric)) {
    if (!has_tree || ncol(rare) < 3) return(NULL)
    ps <- phyloseq(otu_table(rare, taxa_are_rows = TRUE), phy_tree(ape::keep.tip(tree, rownames(rare))))
    return(phyloseq::UniFrac(ps, weighted = startsWith(metric, "weighted"), normalized = TRUE, fast = TRUE))
  }
  NULL
}
all_beta <- c(beta_mets, if (has_tree) paste0(unifrac_vars, "_unifrac"))
for (bm in unique(all_beta[all_beta != ""])) {
  d <- tryCatch(make_dist(bm), error = function(e) { logline("beta metric ", bm, " failed: ", conditionMessage(e)); NULL })
  if (is.null(d)) { logline("skipping beta metric ", bm, " (needs >= 3 samples", if (grepl("unifrac", bm)) " and a tree", ")"); next }
  dm <- as.matrix(d)
  write.table(dm, sprintf("beta_%s_distmat.tsv", bm), sep = "\t", quote = FALSE, col.names = NA)
  pc <- ape::pcoa(dm)
  vec <- pc$vectors
  if (is.null(dim(vec)) || ncol(vec) < 2) { logline("PCoA for ", bm, " has < 2 axes; plot skipped"); next }
  eig <- pc$values$Relative_eig
  df <- data.frame(sample = rownames(vec), PC1 = vec[, 1], PC2 = vec[, 2], group = grp_of(rownames(vec)))
  write.table(data.frame(df[, c("sample", "PC1", "PC2")],
                         var_PC1 = round(eig[1] * 100, 2), var_PC2 = round(eig[2] * 100, 2)),
              sprintf("beta_%s_pcoa.tsv", bm), sep = "\t", quote = FALSE, row.names = FALSE)
  p <- ggplot(df, aes(x = PC1, y = PC2, color = group)) + geom_point(size = 3) +
    labs(x = sprintf("PC1 (%.1f%%)", eig[1] * 100), y = sprintf("PC2 (%.1f%%)", eig[2] * 100),
         color = if (is.null(grp_col)) NULL else grp_col, title = sprintf("PCoA — %s", bm)) +
    theme_minimal(base_size = 11)
  if (is.null(grp_col)) p <- p + guides(color = "none")
  ggsave(sprintf("diversity_pcoa_%s.png", bm), p, width = 7, height = 5, dpi = 150)
}

# ---- alpha plot ---------------------------------------------------------------
y_col <- intersect(c("shannon", "observed", alpha_mets), names(alpha))[1]
if (is.na(y_col)) y_col <- "shannon_raw"
adf <- alpha[!is.na(alpha[[y_col]]), ]
adf$group <- grp_of(adf$sample)
p_alpha <- ggplot(adf, aes(x = group, y = .data[[y_col]])) +
  geom_boxplot(outlier.shape = NA, fill = "grey92") +
  geom_jitter(width = 0.15, height = 0, size = 2, color = "steelblue") +
  labs(x = if (is.null(grp_col)) NULL else grp_col, y = y_col,
       title = sprintf("Alpha diversity (rarefied to %d reads)", depth)) +
  theme_minimal(base_size = 11)
ggsave("diversity_alpha.png", p_alpha, width = 7, height = 5, dpi = 150)

# ---- phyloseq object (all samples, raw counts) -----------------------------------
ps <- phyloseq(otu_table(counts, taxa_are_rows = TRUE))
if (!is.null(meta)) sample_data(ps) <- sample_data(meta[colnames(counts), , drop = FALSE])
if (has_tree && all(rownames(counts) %in% tree$tip.label)) ps <- merge_phyloseq(ps, phy_tree(tree))
saveRDS(ps, "phyloseq_object.Rds")

logline("Diversity analysis complete.")
writeLines(LOG_LINES, "diversity_log.txt")
write_versions(c(paste("  seed:", seed_val), paste("  depth:", depth)))
