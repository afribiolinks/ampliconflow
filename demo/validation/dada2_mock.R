# Standard DADA2 workflow on the mothur MiSeq SOP data (parameters of the official DADA2 tutorial),
# taxonomy with the same reference set the app uses; tree with MAFFT + FastTree (as QIIME 2 align-to-tree-mafft-fasttree);
# UniFrac with phyloseq, Faith's PD by direct summation (as picante::pd with include.root = TRUE).
suppressMessages({ library(dada2); library(phyloseq); library(ape) })
args <- commandArgs(TRUE); path <- args[1]; ref <- args[2]; out <- args[3]
set.seed(100)
fnFs <- sort(list.files(path, pattern = "_R1.fastq.gz", full.names = TRUE)); fnRs <- sort(list.files(path, pattern = "_R2.fastq.gz", full.names = TRUE))
sn <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
filtFs <- file.path(out, "filtered", paste0(sn, "_F_filt.fastq.gz")); filtRs <- file.path(out, "filtered", paste0(sn, "_R_filt.fastq.gz"))
names(filtFs) <- sn; names(filtRs) <- sn
t0 <- Sys.time()
filt <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, trimLeft = c(19, 20), truncLen = c(240, 160), maxN = 0, maxEE = c(2, 2), truncQ = 2, rm.phix = TRUE, compress = TRUE, multithread = 4)
errF <- learnErrors(filtFs, multithread = 4, verbose = FALSE); errR <- learnErrors(filtRs, multithread = 4, verbose = FALSE)
dadaFs <- dada(filtFs, err = errF, multithread = 4, verbose = FALSE); dadaRs <- dada(filtRs, err = errR, multithread = 4, verbose = FALSE)
if (inherits(dadaFs, "dada")) { dadaFs <- list(dadaFs); dadaRs <- list(dadaRs); names(dadaFs) <- names(dadaRs) <- sn }
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs)
if (is.data.frame(mergers)) { mergers <- list(mergers); names(mergers) <- sn }
seqtab <- makeSequenceTable(mergers)
seqtab <- seqtab[, nchar(colnames(seqtab)) %in% 250:256, drop = FALSE]
nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = 4)
if (is.null(dim(nochim))) nochim <- matrix(nochim, nrow = 1, dimnames = list(rownames(seqtab), names(nochim)))
cat("DADA2 time", format(Sys.time() - t0), "\n")
getN <- function(x) sum(getUniques(x))
track <- cbind(filt, sapply(dadaFs, getN), sapply(mergers, getN), rowSums(nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "merged", "nonchim"); write.csv(track, file.path(out, "track.csv"))
cat("ASVs:", ncol(nochim), " chimeric share of reads:", 1 - sum(nochim) / sum(seqtab), "\n")
ids <- sprintf("D%04d", seq_len(ncol(nochim)))
writeLines(paste0(">", ids, "\n", colnames(nochim)), file.path(out, "asvs.fasta"))
tab <- t(nochim); rownames(tab) <- ids; write.csv(tab, file.path(out, "seqtab.csv"))
t1 <- Sys.time()
for (mb in c(50, 80)) {
  tx <- assignTaxonomy(nochim, file.path(ref, "dada2_train.fa"), minBoot = mb, multithread = 4)
  rownames(tx) <- ids; write.csv(tx, file.path(out, paste0("taxa_boot", mb, ".csv")))
}
cat("assignTaxonomy time (2 runs)", format(Sys.time() - t1), "\n")
