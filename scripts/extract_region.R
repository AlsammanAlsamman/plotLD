## extract_region.R -----------------------------------------------------------
## Subset the population bigSNP to SNPs within +/- window bp of the index SNP.
suppressPackageStartupMessages(library(bigsnpr))

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

in_rds  <- snakemake@input[["rds"]]
out_rds <- snakemake@output[["rds"]]
out_bk  <- snakemake@output[["bk"]]
target  <- snakemake@params[["snp"]]
window  <- as.integer(snakemake@params[["window"]])

dir.create(dirname(out_rds), showWarnings = FALSE, recursive = TRUE)

obj <- snp_attach(in_rds)
map <- obj$map

idx <- which(map$marker.ID == target)
if (length(idx) == 0L) {
  stop(sprintf("Index SNP '%s' not found in panel %s", target, in_rds))
}
if (length(idx) > 1L) idx <- idx[1L]

chr <- map$chromosome[idx]
pos <- map$physical.pos[idx]

keep <- which(map$chromosome    == chr &
              map$physical.pos  >= pos - window &
              map$physical.pos  <= pos + window)

cat(sprintf("Index %s -> chr %s : %d (%d SNPs in +/- %d bp window)\n",
            target, chr, pos, length(keep), window))

prefix <- sub("\\.rds$", "", out_rds)
for (f in c(paste0(prefix, ".rds"), paste0(prefix, ".bk"))) {
  if (file.exists(f)) file.remove(f)
}

snp_subset(obj, ind.col = keep, backingfile = prefix)
cat("Wrote", prefix, "{.rds,.bk}\n")
