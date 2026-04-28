## plot_ld.R ------------------------------------------------------------------
## Rotated LD triangle on top, gene-annotation track on the bottom.
## Always renders on a white background. When too few SNPs pass the LD
## threshold to draw a triangle, still plots the gene track and the index SNP.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(rtracklayer)
  library(GenomicRanges)
  library(ggrepel)
})

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "output")
sink(log_con, type = "message")

ld_df    <- read.table(snakemake@input[["tsv"]], header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE)
ld_mat   <- readRDS(snakemake@input[["mat"]])
gff_path <- snakemake@input[["gff"]]
target   <- snakemake@params[["snp"]]
window   <- as.integer(snakemake@params[["window"]])
ld_thr   <- as.numeric(snakemake@params[["ld_thr"]])
out_png  <- snakemake@output[["png"]]

ld_df       <- ld_df[order(ld_df$pos), ]
n           <- nrow(ld_df)
chrom       <- as.character(ld_df$chr[1])
chrom_label <- if (startsWith(chrom, "chr")) chrom else paste0("chr", chrom)
target_pos  <- ld_df$pos[ld_df$rsid == target]

## x-window for gene track and any genomic-axis panel: always +/- `window`
xmin <- target_pos - window
xmax <- target_pos + window

white_bg <- theme(
  panel.background  = element_rect(fill = "white", color = NA),
  plot.background   = element_rect(fill = "white", color = NA),
  legend.background = element_rect(fill = "white", color = NA),
  legend.key        = element_rect(fill = "white", color = NA)
)

## --- gene track from GFF3 ----------------------------------------------------
build_gene_track <- function(gff_path, chrom_label, xmin, xmax, target_pos) {
  cat("Loading GFF3:", gff_path, "\n")
  gff  <- rtracklayer::import(gff_path)
  seqn <- as.character(seqnames(gff))
  gff_has_chr <- any(startsWith(seqn, "chr"))
  target_seq  <- if (gff_has_chr) chrom_label else sub("^chr", "", chrom_label)

  is_gene <- !is.na(gff$type) & gff$type == "gene"
  in_chr  <- seqn == target_seq
  in_win  <- end(gff) >= xmin & start(gff) <= xmax
  genes   <- gff[is_gene & in_chr & in_win]
  cat(sprintf("Found %d genes overlapping %s:%d-%d\n",
              length(genes), target_seq, xmin, xmax))

  mc <- mcols(genes)
  gene_name <- if ("gene_name" %in% names(mc)) mc$gene_name else NULL
  if (is.null(gene_name) && "Name"    %in% names(mc)) gene_name <- mc$Name
  if (is.null(gene_name) && "gene_id" %in% names(mc)) gene_name <- mc$gene_id
  if (is.null(gene_name)) gene_name <- rep(NA_character_, length(genes))

  if (length(genes) == 0L) {
    return(
      ggplot() +
        geom_vline(xintercept = target_pos, linetype = "dashed",
                   color = "red", linewidth = 0.4) +
        annotate("text", x = (xmin + xmax) / 2, y = 0.5,
                 label = "No genes overlap this region in the GFF3",
                 size = 3) +
        scale_x_continuous(limits = c(xmin, xmax),
                           labels = function(x) paste0(round(x / 1e6, 3), " Mb"),
                           expand = c(0.005, 0.005)) +
        labs(x = paste0(chrom_label, " position"), y = NULL) +
        theme_classic(base_size = 10) +
        white_bg +
        theme(axis.text.y = element_blank(),
              axis.ticks.y = element_blank(),
              axis.line.y  = element_blank())
    )
  }

  gene_df <- data.frame(
    start  = pmax(start(genes), xmin),
    end    = pmin(end(genes),   xmax),
    strand = as.character(strand(genes)),
    name   = as.character(gene_name),
    stringsAsFactors = FALSE
  )
  gene_df <- gene_df[order(gene_df$start), ]

  ## greedy lane assignment so labels don't overlap
  lane_ends <- numeric(0)
  gene_df$lane <- NA_integer_
  for (i in seq_len(nrow(gene_df))) {
    placed <- FALSE
    for (lv in seq_along(lane_ends)) {
      if (gene_df$start[i] > lane_ends[lv]) {
        gene_df$lane[i] <- lv
        lane_ends[lv]   <- gene_df$end[i]
        placed <- TRUE; break
      }
    }
    if (!placed) {
      lane_ends <- c(lane_ends, gene_df$end[i])
      gene_df$lane[i] <- length(lane_ends)
    }
  }

  gene_df$x    <- ifelse(gene_df$strand == "-", gene_df$end,   gene_df$start)
  gene_df$xend <- ifelse(gene_df$strand == "-", gene_df$start, gene_df$end)

  ggplot(gene_df) +
    geom_vline(xintercept = target_pos, linetype = "dashed",
               color = "red", linewidth = 0.4) +
    geom_segment(aes(x = x, xend = xend, y = lane, yend = lane,
                     color = strand),
                 linewidth = 3,
                 arrow = arrow(length = unit(0.12, "inches"),
                               type = "closed")) +
    ggrepel::geom_text_repel(
      aes(x = (start + end) / 2, y = lane, label = name),
      size = 3.4, color = "black", fontface = "italic",
      nudge_y = 0.45, direction = "x",
      segment.size = 0.25, segment.color = "grey60",
      min.segment.length = 0, box.padding = 0.25,
      point.padding = 0.1, max.overlaps = Inf,
      seed = 1) +
    scale_color_manual(values = c(`+` = "#1f77b4", `-` = "#d62728",
                                  `*` = "grey50"),
                       name = "Strand") +
    scale_x_continuous(limits = c(xmin, xmax), expand = c(0.005, 0.005),
                       labels = function(x) paste0(round(x / 1e6, 3), " Mb")) +
    scale_y_continuous(limits = c(0.3, max(gene_df$lane) + 1.4),
                       expand = c(0, 0)) +
    labs(x = paste0(chrom_label, " position"), y = NULL) +
    theme_classic(base_size = 10) +
    white_bg +
    theme(axis.text.y  = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line.y  = element_blank(),
          legend.position = "bottom",
          plot.margin = margin(2, 6, 6, 6))
}

p_gene <- build_gene_track(gff_path, chrom_label, xmin, xmax, target_pos)

title_str <- sprintf("LD around %s (%s : %s, +/- %s bp, r^2 >= %s)",
                     target, chrom_label,
                     format(target_pos, big.mark = ","),
                     format(window,     big.mark = ","),
                     ld_thr)

## --- top panel ---------------------------------------------------------------
if (n < 2) {
  ## No neighbours passed -> draw an info strip with the index marker only.
  p_top <- ggplot() +
    geom_vline(xintercept = target_pos, linetype = "dashed",
               color = "red", linewidth = 0.4) +
    geom_point(aes(x = target_pos, y = 0.5), shape = 23,
               fill = "red", color = "black", size = 4, stroke = 0.4) +
    geom_text(aes(x = target_pos, y = 0.85, label = target),
              fontface = "bold", color = "red", size = 3.2) +
    annotate("text", x = (xmin + xmax) / 2, y = 0.15,
             label = sprintf(
               "Only %d SNP passed r^2 >= %g around %s\n(no neighbour reached the threshold; lower `ld:` to see more)",
               n, ld_thr, target),
             size = 3, color = "grey25") +
    scale_x_continuous(limits = c(xmin, xmax), expand = c(0.005, 0.005)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(title = title_str, x = NULL, y = NULL) +
    theme_classic(base_size = 10) +
    white_bg +
    theme(axis.text.y  = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line.y  = element_blank(),
          axis.text.x  = element_blank(),
          axis.ticks.x = element_blank(),
          plot.title   = element_text(hjust = 0.5, face = "bold"),
          plot.margin  = margin(6, 6, 0, 6))
} else {
  ## --- rotated LD triangle (index space) ---------------------------------
  ## Each pair (i,j), i<j, becomes a unit diamond centred at
  ##   (cx, cy) = ((i+j)/2, -(j-i)/2) with half-diagonal = 0.5
  pairs <- which(upper.tri(ld_mat), arr.ind = TRUE)
  i_vec <- pairs[, 1]; j_vec <- pairs[, 2]
  cx <- (i_vec + j_vec) / 2
  cy <- -(j_vec - i_vec) / 2
  r2v <- ld_mat[pairs]
  id  <- seq_along(cx)

  t_idx <- which(ld_df$rsid == target)
  is_target_pair <- (i_vec == t_idx) | (j_vec == t_idx)

  diamond_df <- data.frame(
    id = rep(id, each = 4),
    x  = as.vector(rbind(cx - 0.5, cx,        cx + 0.5, cx)),
    y  = as.vector(rbind(cy,       cy + 0.5,  cy,       cy - 0.5)),
    r2 = rep(r2v, each = 4),
    is_target_pair = rep(is_target_pair, each = 4)
  )

  centres_df <- data.frame(
    cx = cx, cy = cy, r2 = r2v, is_target_pair = is_target_pair,
    label = sprintf("%.2f", r2v)
  )

  tick_df <- data.frame(idx = seq_len(n),
                        rsid = ld_df$rsid,
                        pos  = ld_df$pos,
                        r2   = ld_df$r2,
                        is_target = ld_df$rsid == target)

  ## Make rsid labels as big as the per-SNP horizontal slot allows.
  fig_w_in    <- max(14, min(34, 10 + max(n, 1) * 0.34))
  fig_h_in    <- 16
  slot_mm     <- (fig_w_in * 25.4) / n
  label_size  <- max(3, min(7.5, slot_mm / 0.55))
  ## r2 cell text size: shrinks with n so it fits inside a unit diamond
  cell_size   <- max(1.6, min(3.6, slot_mm / 1.6))
  max_chars   <- max(nchar(as.character(tick_df$rsid)))
  ## y-headroom (in y-units) needed for the longest vertical label.
  ## Approx: label length in inches = chars * size * 0.353 / 25.4.
  ## Top panel takes ~3/4 of fig height in our patchwork layout.
  top_panel_in <- fig_h_in * 0.75
  triangle_y   <- n / 2 + 1
  label_in     <- max_chars * label_size * 0.353 / 25.4
  ## Solve for top_y_units so that label_in inches fits in the label band:
  ## label_in / top_panel_in = top_y_units / (triangle_y + top_y_units)
  frac         <- min(0.5, label_in / top_panel_in)
  top_y_units  <- max(4, triangle_y * frac / (1 - frac) + 2)

  ## High-contrast text colour: dark on light fills, white on dark fills.
  centres_df$txt_color <- ifelse(centres_df$r2 >= 0.55, "white", "grey5")

  p_top <- ggplot() +
    geom_polygon(data = subset(diamond_df, !is_target_pair),
                 aes(x = x, y = y, group = id, fill = r2),
                 color = "white", linewidth = 0.05) +
    ## target-slice diamonds: same size, red outline
    geom_polygon(data = subset(diamond_df, is_target_pair),
                 aes(x = x, y = y, group = id, fill = r2),
                 color = "red", linewidth = 0.6) +
    ## r2 numeric labels (2 decimals); target-slice cells in bold
    geom_text(data = subset(centres_df, !is_target_pair),
              aes(x = cx, y = cy, label = label, color = txt_color),
              size = cell_size, fontface = "plain") +
    geom_text(data = subset(centres_df, is_target_pair),
              aes(x = cx, y = cy, label = label, color = txt_color),
              size = cell_size, fontface = "bold") +
    scale_color_identity() +
    geom_segment(data = tick_df,
                 aes(x = idx, xend = idx, y = 0, yend = 0.4),
                 color = ifelse(tick_df$is_target, "red", "grey50"),
                 linewidth = 0.4) +
    geom_point(data = tick_df,
               aes(x = idx, y = 0.7, fill = r2, size = r2,
                   shape = is_target),
               color = "black", stroke = 0.3) +
    geom_text(data = subset(tick_df, !is_target),
              aes(x = idx, y = 1.1, label = rsid),
              angle = 90, hjust = 0, vjust = 0.5, size = label_size,
              color = "grey25") +
    geom_text(data = subset(tick_df, is_target),
              aes(x = idx, y = 1.1, label = rsid),
              angle = 90, hjust = 0, vjust = 0.5,
              size = label_size * 1.25,
              color = "red", fontface = "bold") +
    scale_fill_gradientn(
      colours = c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
      limits = c(0, 1), name = expression(r^2)) +
    scale_shape_manual(values = c(`TRUE` = 23, `FALSE` = 21), guide = "none") +
    scale_size_continuous(range = c(1.5, 6),
                          limits = c(0, 1),
                          name = expression(r^2~"vs target"),
                          breaks = c(0.3, 0.5, 0.7, 0.9)) +
    scale_x_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-(n / 2 + 1), top_y_units),
                       expand = c(0.02, 0.02)) +
    theme_void(base_size = 10) +
    white_bg +
    theme(legend.position = "right",
          plot.title  = element_text(hjust = 0.5, face = "bold"),
          plot.margin = margin(6, 6, 0, 6)) +
    labs(title = title_str)
}

## --- compose -----------------------------------------------------------------
final <- p_top / p_gene + plot_layout(heights = c(3, 1)) & white_bg

## scale figure size with number of SNPs (use the values computed for the
## triangle panel when present; fallback for the no-neighbour case)
if (!exists("fig_w_in")) {
  fig_w_in <- max(14, min(34, 10 + max(n, 1) * 0.34))
  fig_h_in <- 16
}
ggsave(out_png, final, width = fig_w_in, height = fig_h_in,
       dpi = 200, bg = "white", limitsize = FALSE)
cat("Wrote", out_png, "\n")
