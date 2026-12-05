# diversity with the standard R tools: phyloseq UniFrac, vegan Bray-Curtis + adonis2, Faith's PD by path sums
suppressMessages({ library(phyloseq); library(ape); library(vegan) })
args <- commandArgs(TRUE); tabf <- args[1]; treef <- args[2]; out <- args[3]; rare <- args[4] == "rare"; idcol <- args[5]
d <- read.csv(tabf, check.names = FALSE)
ids <- d[[idcol]]; samp <- c("F3D0","F3D1","F3D141","F3D142","F3D143","F3D144","F3D145","F3D146","F3D147","F3D148","F3D149","F3D150","F3D2","F3D3","F3D5","F3D6","F3D7","F3D8","F3D9")
m <- as.matrix(d[, samp]); rownames(m) <- ids
tr <- read.tree(treef); tr <- phangorn::midpoint(tr)
ps <- phyloseq(otu_table(m, taxa_are_rows = TRUE), phy_tree(tr))
if (rare) ps <- rarefy_even_depth(ps, sample.size = min(sample_sums(ps)), rngseed = 1, replace = FALSE, verbose = FALSE)
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
er <- estimate_richness(ps, measures = c("Observed", "Shannon"))
pd <- sapply(sample_names(ps), function(s) { x <- as.vector(otu_table(ps)[, s]); keep <- taxa_names(ps)[x > 0]
  t2 <- phy_tree(ps); tips <- match(keep, t2$tip.label); root <- length(t2$tip.label) + 1
  edges <- unique(unlist(lapply(tips, function(tp) { p <- nodepath(t2, root, tp); match(p[-1], t2$edge[, 2]) }))); sum(t2$edge.length[edges]) })
write.tree(phy_tree(ps), file.path(out, "tree_used.nwk")); write.csv(as.matrix(otu_table(ps)), file.path(out, "otu_used.csv"))
grp <- ifelse(as.integer(sub("F3D", "", sample_names(ps))) > 100, "Late", "Early")
write.csv(data.frame(sample = sample_names(ps), observed = er$Observed, shannon = er$Shannon, faith_pd = pd), file.path(out, "alpha.csv"), row.names = FALSE)
res <- list()
for (k in c("bray", "unifrac", "wunifrac")) {
  D <- if (k == "bray") vegdist(t(otu_table(ps)), "bray") else UniFrac(ps, weighted = k == "wunifrac", normalized = TRUE)
  write.csv(as.matrix(D), file.path(out, paste0(k, ".csv")))
  a <- adonis2(D ~ grp, permutations = 9999); res[[k]] <- c(R2 = a$R2[1], p = a$`Pr(>F)`[1])
}
write.csv(do.call(rbind, res), file.path(out, "permanova.csv"))
print(do.call(rbind, res))
