#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# taxonomy_dada2.R — naive Bayesian taxonomic assignment (DADA2 assignTaxonomy)
# ---------------------------------------------------------------------------
# Input : --seqs  FASTA whose headers are the canonical ASV ids (asv_<hash>)
# Output: asv_taxonomy.tsv  (asv_id, kingdom, phylum, class, order, family,
#                           genus, species) — unassigned ranks are empty strings
#
# assignTaxonomy()/addSpecies() key their result rows by *sequence*; this
# script maps them back to the ASV ids so downstream joins work.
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

seqs_path <- arg_val("seqs", "asv_seqs.fasta")
ref_path  <- arg_val("ref", NULL)
spp_path  <- arg_val("species", NULL)
threads   <- max(1L, suppressWarnings(as.integer(arg_val("threads", "1"))))
try_rc    <- toupper(arg_val("try-rc", "FALSE")) %in% c("TRUE", "T", "1", "YES")

RANKS <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")

if (is.null(ref_path) || !file.exists(ref_path) || file.size(ref_path) == 0) {
  stop("A non-empty reference taxonomy FASTA is required (--ref)")
}

suppressPackageStartupMessages({ library(dada2); library(Biostrings) })
set.seed(12345)  # assignTaxonomy bootstraps; fix the RNG state

message("taxonomy_dada2.R | dada2 ", as.character(packageVersion("dada2")))
message("reference: ", ref_path)

write_tax <- function(df) {
  write.table(df, "asv_taxonomy.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
}

asv <- Biostrings::readDNAStringSet(seqs_path)
ids <- sub("\\s.*$", "", names(asv))
sq  <- toupper(as.character(asv, use.names = FALSE))

if (length(sq) == 0) {
  empty <- data.frame(asv_id = character(0))
  for (r in RANKS) empty[[r]] <- character(0)
  write_tax(empty)
} else {
  uniq <- unique(sq)
  tax <- dada2::assignTaxonomy(uniq, ref_path, multithread = threads,
                               tryRC = try_rc, verbose = TRUE)
  tax <- as.matrix(tax)                          # rownames = sequences

  has_species_col <- any(tolower(colnames(tax)) == "species")
  if (!is.null(spp_path) && file.exists(spp_path) && file.size(spp_path) > 0) {
    if (has_species_col) {
      message("reference already assigns species; skipping addSpecies")
    } else {
      message("adding species-level assignment (exact match only)")
      tax <- as.matrix(dada2::addSpecies(tax, spp_path, verbose = TRUE, allowMultiple = FALSE,
                                         tryRC = try_rc))
    }
  }
  colnames(tax) <- tolower(colnames(tax))
  # UNITE / some trainsets use domain instead of kingdom
  colnames(tax)[colnames(tax) == "domain"] <- "kingdom"

  out <- data.frame(asv_id = ids, stringsAsFactors = FALSE)
  row_of <- match(sq, rownames(tax))
  for (r in RANKS) {
    v <- if (r %in% colnames(tax)) as.character(tax[row_of, r]) else rep("", length(ids))
    v[is.na(v)] <- ""
    # strip rank prefixes (k__, p__, d__ ...) used by UNITE/GTDB/Greengenes2 trainsets
    v <- sub("^[a-z]__", "", v)
    v[v %in% c("unidentified", "Unidentified", "Ambiguous_taxa", "unknown", "Unknown")] <- ""
    out[[r]] <- v
  }
  # species from addSpecies is the epithet only; prefix the genus for readability
  sp_only <- out$species != "" & !grepl("[ _]", out$species) & out$genus != ""
  out$species[sp_only] <- paste(out$genus[sp_only], out$species[sp_only])
  out <- out[order(out$asv_id), ]
  write_tax(out)
  message(sprintf("Assigned at least kingdom-level taxonomy to %d/%d ASVs",
                  sum(out$kingdom != ""), nrow(out)))
}

writeLines(c(
  "TAXONOMY_DADA2:",
  paste("  r:", paste(R.version$major, R.version$minor, sep = ".")),
  paste("  dada2:", as.character(packageVersion("dada2"))),
  paste("  reference:", basename(ref_path)),
  paste("  tryRC:", try_rc)
), "versions.yml")
