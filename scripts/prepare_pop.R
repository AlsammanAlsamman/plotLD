## prepare_pop.R --------------------------------------------------------------
## Convert a PLINK bed/bim/fam fileset into a bigsnpr backing file (.rds/.bk).
suppressPackageStartupMessages(library(bigsnpr))

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

bed     <- snakemake@input[["bed"]]
out_rds <- snakemake@output[["rds"]]
out_bk  <- snakemake@output[["bk"]]

dir.create(dirname(out_rds), showWarnings = FALSE, recursive = TRUE)

prefix <- sub("\\.rds$", "", out_rds)
## bigsnpr will refuse to overwrite -> clear stale files first
for (f in c(paste0(prefix, ".rds"), paste0(prefix, ".bk"))) {
  if (file.exists(f)) file.remove(f)
}

cat("Reading", bed, "->", prefix, "\n")
snp_readBed(bed, backingfile = prefix)
cat("Done.\n")
