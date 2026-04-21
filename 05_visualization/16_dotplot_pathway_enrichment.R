#!/usr/bin/env Rscript
# ------------------------------------------------------------
# scripts/03_statistics/02_visualization/15_dotplot_pathway_enrichment.R
#
# PURPOSE
#   Dot plot of pathway enrichment results for eoCRC and loCRC,
#   Panel D in Figure 5.
#
#   - x-axis   : group (eoCRC | loCRC)
#   - y-axis   : pathway name
#   - dot size  : -log10(p-value)
#   - dot shape : filled circle (19) = FDR < 0.1; open circle (21) = p < 0.05 only
#   - dot color : group color from color_palette_japan.R
#   - star (*)  : above FDR-significant dots
#
#   Pathway ordering:
#     1) eoCRC pathways sorted by p ascending (most significant at top)
#     2) loCRC-only pathways appended below, sorted by loCRC p ascending
#
# INPUT FILES (TSV, no header):
#   col 1: pathway ID   col 2: pathway name   col 3: p   col 4: FDR
#
# USAGE:
#   Rscript 15_dotplot_pathway_enrichment.R \
#     --project_root /Users/nofinska/yCRC/multiomics \
#     --eocrc_file   enrichment_eocrc.tsv \
#     --locrc_file   enrichment_locrc.tsv \
#     --p_threshold  0.05 \
#     --fdr_threshold 0.1 \
#     --out_dir      results/03_statistics/02_visualization/enrichment \
#     --width        7 \
#     --height       8
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(ggplot2)
})

# Parse command-line arguments
option_list <- list(
  make_option("--project_root",  type = "character", default = NA_character_),
  make_option("--eocrc_file",    type = "character", default = "data/enrichment/enrichment_eocrc.tsv"),
  make_option("--locrc_file",    type = "character", default = "data/enrichment/enrichment_locrc.tsv"),
  make_option("--p_threshold",   type = "double",    default = 0.05),
  make_option("--fdr_threshold", type = "double",    default = 0.1),
  make_option("--out_dir",       type = "character", default = "results/03_statistics/02_visualization/enrichment"),
  make_option("--width",         type = "double",    default = 7),
  make_option("--height",        type = "double",    default = 8)
)

opt <- parse_args(OptionParser(option_list = option_list))

if (!is.na(opt$project_root) && nzchar(opt$project_root)) {
  if (!dir.exists(opt$project_root))
    stop("--project_root does not exist: ", opt$project_root, call. = FALSE)
  setwd(opt$project_root)
  message("Working directory: ", opt$project_root)
}

dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

# Load color palette
safe_pal <- function(pal, key) {
  val <- pal[key][[1]]
  if (is.null(val) || (length(val) == 1 && is.na(val))) NULL else val
}
`%||%` <- function(a, b) if (!is.null(a)) a else b

pal_obj <- tryCatch({
  source("scripts/utils/color_palette_japan.R", local = TRUE)
  if (!exists("color_palette")) stop("not found")
  list(four = color_palette$four_group)
}, error = function(e) {
  message("color_palette_japan.R not loaded, using fallback colors")
  NULL
})

pal <- c(
  eoCRC = if (!is.null(pal_obj)) safe_pal(pal_obj$four, "eoCRC") %||% "#C94C6A" else "#C94C6A",
  loCRC = if (!is.null(pal_obj)) safe_pal(pal_obj$four, "loCRC") %||% "#534AB7" else "#534AB7"
)

# Read and filter enrichment results
read_enrichment <- function(path, group_label, p_thresh) {
  read_tsv(path, col_names = c("id", "pathway", "p", "fdr"),
           col_types = cols(.default = col_character()),
           show_col_types = FALSE) %>%
    mutate(p = as.numeric(p), fdr = as.numeric(fdr), group = group_label) %>%
    filter(p < p_thresh) %>%
    arrange(p)
}

eo <- read_enrichment(opt$eocrc_file, "eoCRC", opt$p_threshold)
lo <- read_enrichment(opt$locrc_file, "loCRC", opt$p_threshold)

if (nrow(eo) == 0 && nrow(lo) == 0)
  stop("No pathways pass p < ", opt$p_threshold, " in either file.", call. = FALSE)

message("eoCRC pathways: ", nrow(eo), "   loCRC pathways: ", nrow(lo))

# Order pathways: eoCRC (by p) then loCRC-only (by p)
eo_order      <- eo %>% arrange(p) %>% pull(pathway)
lo_only_order <- lo %>% filter(!pathway %in% eo_order) %>% arrange(p) %>% pull(pathway)
pathway_order <- c(eo_order, lo_only_order)

# Combine and prepare data for plotting
df <- bind_rows(eo, lo) %>%
  mutate(
    neg_log10p = -log10(p),
    sig_fdr    = fdr < opt$fdr_threshold,
    group      = factor(group, levels = c("eoCRC", "loCRC")),
    pathway    = factor(pathway, levels = rev(pathway_order))
  )

# Create dot plot
size_range <- c(2, 8)

p <- ggplot(df, aes(x = group, y = pathway)) +

  # Open circles: nominally significant only (p < 0.05)
  geom_point(
    data     = filter(df, !sig_fdr),
    aes(size = neg_log10p, color = group),
    shape    = 21,
    fill     = "white",
    stroke   = 0.8,
    alpha    = 0.8
  ) +

  # Filled circles: FDR-significant (FDR < 0.1)
  geom_point(
    data    = filter(df, sig_fdr),
    aes(size = neg_log10p, color = group),
    shape   = 19,
    alpha   = 0.9
  ) +

  # Star labels for FDR-significant pathways
  geom_text(
    data        = filter(df, sig_fdr),
    aes(label   = "*", color = group),
    size        = 3.5,
    vjust       = -1.0,
    fontface    = "bold",
    show.legend = FALSE
  ) +

  scale_color_manual(values = pal, name = "Group") +
  scale_size_continuous(
    name   = expression(-log[10](italic(p))),
    range  = size_range,
    breaks = c(1, 2, 3, 4),
    labels = c("1", "2", "3", "4")
  ) +

  theme_classic(base_size = 11) +
  theme(
    axis.title.x       = element_blank(),
    axis.title.y       = element_blank(),
    axis.text.x        = element_text(size = 11, face = "bold",
                                      color = unname(pal[c("eoCRC", "loCRC")])),
    axis.text.y        = element_text(size = 8.5, color = "grey20"),
    axis.ticks.y       = element_blank(),
    axis.line.y        = element_blank(),
    axis.line.x        = element_line(color = "grey70", linewidth = 0.4),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    legend.position    = "right",
    legend.title       = element_text(size = 9),
    legend.text        = element_text(size = 9),
    legend.key.size    = unit(0.45, "cm"),
    plot.caption       = element_text(size = 7.5, color = "grey50",
                                      hjust = 0, margin = margin(t = 6)),
    plot.margin        = margin(6, 6, 6, 6)
  ) +

  guides(
    color = guide_legend(
      title        = "Group",
      override.aes = list(size = 4, shape = 19)
    ),
    size = guide_legend(
      title = expression(-log[10](italic(p)))
    )
  ) +

  labs(caption = "Filled = FDR < 0.1   Open = p-raw < 0.05 only   * = FDR < 0.1")

# Save plot
n_paths <- length(levels(df$pathway))
auto_h  <- max(opt$height, n_paths * 0.28 + 1.5)

out_pdf <- file.path(opt$out_dir, "dotplot_pathway_enrichment_panel_D.pdf")
ggsave(out_pdf, p, width = opt$width, height = auto_h, bg = "white")

message("Saved: ", out_pdf)
message("Done.")
