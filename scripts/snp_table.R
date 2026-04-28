## snp_table.R ----------------------------------------------------------------
## Build an Excel workbook listing every SNP that passed the r^2 threshold,
## sorted by r^2 (descending), enriched with overlapping/nearest gene from
## the GFF3 and basic SNP info (alleles, MAF, position, distance to target).
suppressPackageStartupMessages({
  library(openxlsx)
  library(rtracklayer)
  library(GenomicRanges)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

ld_df    <- read.table(snakemake@input[["tsv"]], header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE)
gff_path <- snakemake@input[["gff"]]
target   <- snakemake@params[["snp"]]
window   <- as.integer(snakemake@params[["window"]])
ld_thr   <- as.numeric(snakemake@params[["ld_thr"]])
pop      <- snakemake@wildcards[["population"]]
out_xlsx <- snakemake@output[["xlsx"]]

if (nrow(ld_df) == 0L) stop("Empty ld.tsv: ", snakemake@input[["tsv"]])

chrom       <- as.character(ld_df$chr[1])
chrom_label <- if (startsWith(chrom, "chr")) chrom else paste0("chr", chrom)
target_pos  <- ld_df$pos[ld_df$rsid == target]

ld_df$distance_to_target <- ld_df$pos - target_pos

## --- gene annotation per SNP -------------------------------------------------
cat("Loading GFF3:", gff_path, "\n")
gff  <- rtracklayer::import(gff_path)
seqn <- as.character(seqnames(gff))
gff_has_chr <- any(startsWith(seqn, "chr"))
target_seq  <- if (gff_has_chr) chrom_label else sub("^chr", "", chrom_label)

is_gene <- !is.na(gff$type) & gff$type == "gene"
genes_chr <- gff[is_gene & seqn == target_seq]

mc <- mcols(genes_chr)
gene_name <- if ("gene_name" %in% names(mc)) mc$gene_name else NULL
if (is.null(gene_name) && "Name"    %in% names(mc)) gene_name <- mc$Name
if (is.null(gene_name) && "gene_id" %in% names(mc)) gene_name <- mc$gene_id
if (is.null(gene_name)) gene_name <- rep(NA_character_, length(genes_chr))

gene_type <- if ("gene_type" %in% names(mc)) {
  as.character(mc$gene_type)
} else if ("biotype" %in% names(mc)) {
  as.character(mc$biotype)
} else {
  rep(NA_character_, length(genes_chr))
}

cat(sprintf("Loaded %d genes on %s for annotation\n",
            length(genes_chr), target_seq))

snp_gr <- GRanges(seqnames = target_seq,
                  ranges = IRanges(start = ld_df$pos, end = ld_df$pos))

## All overlapping genes per SNP (collapsed)
ov  <- findOverlaps(snp_gr, genes_chr)
ov_genes <- tapply(gene_name[subjectHits(ov)], queryHits(ov),
                   function(v) paste(unique(v), collapse = "; "))
ov_types <- tapply(gene_type[subjectHits(ov)], queryHits(ov),
                   function(v) paste(unique(v), collapse = "; "))

ld_df$overlapping_gene  <- NA_character_
ld_df$gene_biotype      <- NA_character_
ld_df$overlapping_gene[as.integer(names(ov_genes))] <- as.character(ov_genes)
ld_df$gene_biotype    [as.integer(names(ov_types))] <- as.character(ov_types)

## Nearest gene + signed distance for SNPs with no overlap
need_nearest <- which(is.na(ld_df$overlapping_gene))
if (length(need_nearest) > 0L && length(genes_chr) > 0L) {
  nrst <- distanceToNearest(snp_gr[need_nearest], genes_chr,
                            ignore.strand = TRUE)
  ld_df$nearest_gene          <- NA_character_
  ld_df$nearest_gene_distance <- NA_integer_
  if (length(nrst) > 0L) {
    qh <- queryHits(nrst); sh <- subjectHits(nrst)
    ld_df$nearest_gene[need_nearest[qh]]          <- gene_name[sh]
    ld_df$nearest_gene_distance[need_nearest[qh]] <- mcols(nrst)$distance
  }
} else {
  ld_df$nearest_gene          <- NA_character_
  ld_df$nearest_gene_distance <- NA_integer_
}

## --- final table -------------------------------------------------------------
out <- data.frame(
  rank                  = NA_integer_,
  rsid                  = ld_df$rsid,
  is_target             = ld_df$is_target,
  chr                   = chrom_label,
  pos                   = ld_df$pos,
  distance_to_target_bp = ld_df$distance_to_target,
  allele1               = ld_df$allele1,
  allele2               = ld_df$allele2,
  maf                   = ld_df$maf,
  r                     = ld_df$r,
  r2                    = ld_df$r2,
  overlapping_gene      = ld_df$overlapping_gene,
  gene_biotype          = ld_df$gene_biotype,
  nearest_gene          = ld_df$nearest_gene,
  nearest_gene_distance = ld_df$nearest_gene_distance,
  stringsAsFactors = FALSE
)

## Sort by r^2 desc; target always first
out <- out[order(-out$is_target, -out$r2, out$pos), , drop = FALSE]
out$rank <- seq_len(nrow(out))

cat(sprintf("Writing %d rows to %s\n", nrow(out), out_xlsx))

## --- write Excel -------------------------------------------------------------
wb <- createWorkbook()
sheet <- sprintf("LD_%s_%s", pop, target)
sheet <- substr(sheet, 1, 31)  ## Excel sheet-name limit
addWorksheet(wb, sheet)

writeData(wb, sheet, out, headerStyle = createStyle(
  textDecoration = "bold", fgFill = "#D9E1F2",
  border = "TopBottom", borderColour = "#4F81BD"))

## Highlight the target SNP row
target_row <- which(out$is_target) + 1L  ## +1 for header
if (length(target_row) > 0L) {
  addStyle(wb, sheet,
           style = createStyle(fgFill = "#FFE699", textDecoration = "bold"),
           rows = target_row, cols = seq_len(ncol(out)),
           gridExpand = TRUE)
}

## Conditional format on r^2 column
r2_col <- which(names(out) == "r2")
conditionalFormatting(
  wb, sheet,
  cols = r2_col, rows = 2:(nrow(out) + 1L),
  style = c("#F7FBFF", "#6BAED6", "#08306B"),
  type  = "colourScale"
)

setColWidths(wb, sheet, cols = seq_len(ncol(out)), widths = "auto")
freezePane(wb, sheet, firstActiveRow = 2, firstActiveCol = 3)

## Metadata sheet
meta <- data.frame(
  field = c("target_snp", "population", "chromosome", "target_position",
            "window_bp", "ld_threshold_r2", "n_snps_kept",
            "generated_at"),
  value = c(target, pop, chrom_label, format(target_pos, big.mark = ","),
            format(window, big.mark = ","),
            ld_thr, nrow(out), format(Sys.time())),
  stringsAsFactors = FALSE
)
addWorksheet(wb, "metadata")
writeData(wb, "metadata", meta)
setColWidths(wb, "metadata", cols = 1:2, widths = "auto")

saveWorkbook(wb, out_xlsx, overwrite = TRUE)
cat("Wrote", out_xlsx, "\n")
