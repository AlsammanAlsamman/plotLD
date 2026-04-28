## compute_ld.R ---------------------------------------------------------------
## For every SNP in the region: r^2 against the index SNP. Keep those above
## the threshold and also save the pairwise r^2 matrix among kept SNPs.
suppressPackageStartupMessages(library(bigsnpr))

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

in_rds  <- snakemake@input[["rds"]]
out_tsv <- snakemake@output[["tsv"]]
out_mat <- snakemake@output[["mat"]]
target  <- snakemake@params[["snp"]]
ld_thr  <- as.numeric(snakemake@params[["ld_thr"]])

obj <- snp_attach(in_rds)
G   <- obj$genotypes
map <- obj$map

idx_target <- which(map$marker.ID == target)
if (length(idx_target) == 0L) stop("Index SNP missing from region: ", target)
idx_target <- idx_target[1L]

## Pull region into memory (small by construction) and mean-impute NAs.
mat <- G[]
na_cols <- which(colSums(is.na(mat)) > 0L)
for (k in na_cols) {
  m <- mean(mat[, k], na.rm = TRUE)
  mat[is.na(mat[, k]), k] <- if (is.nan(m)) 0 else m
}

## Drop monomorphic SNPs (sd == 0) but always keep the index SNP.
sds <- apply(mat, 2, stats::sd)
poly <- which(sds > 0)
poly <- sort(unique(c(poly, idx_target)))
mat  <- mat[, poly, drop = FALSE]
map  <- map[poly, , drop = FALSE]
idx_target <- which(map$marker.ID == target)

## r^2 vs. index SNP (signed r kept too, useful downstream)
r  <- as.numeric(stats::cor(mat[, idx_target], mat))
r2 <- r^2
r2[is.na(r2)] <- 0
r[is.na(r)]   <- 0

## Allele frequency of allele1 (coded as dosage); MAF = min(p, 1-p)
p1  <- colMeans(mat) / 2
maf <- pmin(p1, 1 - p1)

keep <- sort(unique(c(which(r2 >= ld_thr), idx_target)))

ld_df <- data.frame(
  rsid      = map$marker.ID[keep],
  chr       = map$chromosome[keep],
  pos       = map$physical.pos[keep],
  allele1   = map$allele1[keep],
  allele2   = map$allele2[keep],
  maf       = round(maf[keep], 6),
  r         = round(r[keep], 6),
  r2        = round(r2[keep], 6),
  is_target = map$marker.ID[keep] == target,
  stringsAsFactors = FALSE
)
ld_df <- ld_df[order(ld_df$pos), ]

cat(sprintf("Kept %d / %d SNPs (r^2 >= %g vs %s)\n",
            nrow(ld_df), ncol(mat), ld_thr, target))

write.table(ld_df, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

## Pairwise r^2 matrix among kept SNPs (ordered by position)
sub_mat <- mat[, match(ld_df$rsid, map$marker.ID), drop = FALSE]
ld_mat  <- stats::cor(sub_mat)^2
ld_mat[is.na(ld_mat)] <- 0
rownames(ld_mat) <- colnames(ld_mat) <- ld_df$rsid

saveRDS(ld_mat, out_mat)
cat("Wrote", out_tsv, "and", out_mat, "\n")
