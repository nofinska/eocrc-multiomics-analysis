#!/usr/bin/env Rscript
# ------------------------------------------------------------
# 02_EDA / 01_composition_stacked_barplot.R
#
# PURPOSE:
# - Stacked barplot composition across 4 age groups:
#     eoCRC, loCRC, yHC, oHC
# - Two ranks in one run:
#     phylum + genus
#
# INPUT:
# - data/processed/<cohort>/metag_relab_<rank>_clean.csv
# - data/processed/<cohort>/<cohort>_<layer>_all.csv  (or subset file)
#
# PREVALENCE THRESHOLD (prev):
# - mode=unfiltered -> prev_thr=0
# - mode=filtered:
#   - default prev_thr = 0.05
#   - override with --prev <0..1>
#
# OUTPUT:
# results/02_EDA/<cohort>/01_composition/<rank>/<layer>/<mode>/prev_<thr>/
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(scales)
})

# -------------------------
# CLI (simple args; consistent with other scripts)
# -------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  if (length(args) == 0) return(default)
  if (!(key %in% args)) return(default)
  i <- match(key, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

cohort <- tolower(get_arg("--cohort", "japan"))
layer  <- tolower(get_arg("--layer", "matched"))        # unmatched|matched|subset
mode   <- tolower(get_arg("--mode", "filtered"))        # filtered|unfiltered

# Manual prevalence threshold:
prev_default  <- suppressWarnings(as.numeric(get_arg("--prev_default", "0.05")))
prev_override <- suppressWarnings(as.numeric(get_arg("--prev", NA)))

# Top taxa settings
top_genus  <- suppressWarnings(as.integer(get_arg("--top_genus", "15")))
top_phylum <- suppressWarnings(as.integer(get_arg("--top_phylum", "12")))

if (!cohort %in% c("japan","china")) stop("Cohort must be 'japan' or 'china'.")
if (!layer %in% c("unmatched","matched","subset")) stop("--layer must be unmatched|matched|subset")
if (!mode %in% c("filtered","unfiltered")) stop("--mode must be filtered|unfiltered")

if (!is.finite(prev_default) || prev_default < 0 || prev_default > 1) {
  stop("--prev_default must be numeric in [0,1]. (default is 0.05)")
}
if (!is.na(prev_override) && (prev_override < 0 || prev_override > 1)) {
  stop("--prev must be numeric in [0,1].")
}
if (!is.finite(top_genus) || top_genus < 3) stop("--top_genus must be >= 3")
if (!is.finite(top_phylum) || top_phylum < 3) stop("--top_phylum must be >= 3")

# -------------------------
# Palettes (FROM utils)
# -------------------------
load_color_palette <- function(cohort){
  pal_path <- file.path("scripts","utils", paste0("color_palette_", cohort, ".R"))
  if (!file.exists(pal_path)) {
    stop(
      "Palette file not found: ", pal_path, "\n",
      "Expected repo-relative path. Please ensure it exists and defines `color_palette`."
    )
  }
  source(pal_path)
  if (!exists("color_palette")) stop("Palette file did not define `color_palette`: ", pal_path)
  color_palette
}
color_palette <- load_color_palette(cohort)

# -------------------------
# Paths (GitHub-friendly)
# -------------------------
processed_dir <- file.path("data","processed",cohort)

layer_path <- switch(
  layer,
  unmatched = file.path(processed_dir, paste0(cohort, "_unmatched_all.csv")),
  matched   = file.path(processed_dir, paste0(cohort, "_matched_all.csv")),
  subset    = file.path(processed_dir, paste0(cohort, "_subset_metag_metab_available.csv"))
)

if (!file.exists(layer_path)) stop("Layer/metadata file not found: ", layer_path)

# Resolve prev threshold
prev_thr <- if (mode == "unfiltered") 0 else {
  if (!is.na(prev_override)) prev_override else prev_default
}
prev_tag <- if (mode == "unfiltered") "prev_0" else paste0("prev_", format(prev_thr, scientific = FALSE, trim = TRUE))

# -------------------------
# Output directories
# -------------------------
out_root <- file.path("results","02_EDA",cohort,"01_composition")
dir.create(out_root, recursive=TRUE, showWarnings=FALSE)

# -------------------------
# Load metadata
# -------------------------
meta <- readr::read_csv(layer_path, show_col_types = FALSE)
names(meta) <- trimws(names(meta))

if (!"sample_id" %in% names(meta)) stop("Layer/metadata must contain 'sample_id'.")
if (!"age_groups" %in% names(meta)) stop("Layer/metadata must contain 'age_groups'.")

meta <- meta %>%
  mutate(
    sample_id  = trimws(as.character(sample_id)),
    age_groups = factor(as.character(age_groups), levels = c("eoCRC","loCRC","yHC","oHC"))
  ) %>%
  filter(!is.na(age_groups))

if (nrow(meta) == 0) stop("No samples with valid age_groups (eoCRC/loCRC/yHC/oHC) found.")

# -------------------------
# Helpers
# -------------------------
theme_publication_classic <- function(base_size = 14){
  theme_classic(base_size = base_size) +
    theme(
      legend.position = "right",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      axis.line = element_line(color = "black", linewidth = 0.4),
      axis.ticks = element_line(color = "black", linewidth = 0.4),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      plot.title = element_text(size = 12),
      legend.title = element_text(size = 11),
      legend.text  = element_text(size = 10)
    )
}

# Deterministic taxa palette generator (stable colors across runs)
make_taxa_palette <- function(taxa_levels){
  # stable order -> stable colors
  taxa_levels <- as.character(taxa_levels)
  n <- length(taxa_levels)
  cols <- scales::hue_pal(l = 60, c = 120)(n)  # clean, publication-friendly
  stats::setNames(cols, taxa_levels)
}

prep_long_abund <- function(rank_name){
  abund_path <- file.path(processed_dir, paste0("metag_relab_", rank_name, "_clean.csv"))
  if (!file.exists(abund_path)) stop("Abundance file not found: ", abund_path)
  
  metag <- readr::read_csv(abund_path, show_col_types = FALSE)
  if (!"sample_id" %in% names(metag)) stop("Abundance table must contain 'sample_id': ", abund_path)
  
  metag$sample_id <- trimws(as.character(metag$sample_id))
  common <- intersect(meta$sample_id, metag$sample_id)
  if (length(common) < 4) stop("Too few common samples between meta and abund for rank=", rank_name)
  
  meta2 <- meta %>% filter(sample_id %in% common) %>% arrange(sample_id)
  metag2 <- metag %>% filter(sample_id %in% common) %>% arrange(sample_id)
  stopifnot(all(meta2$sample_id == metag2$sample_id))
  
  feat <- metag2 %>% select(-any_of(c("sample_id","metagenome_run_id")))
  feat[] <- lapply(feat, function(x) suppressWarnings(as.numeric(x)))
  mat0 <- as.matrix(feat)
  mat0[is.na(mat0)] <- 0
  
  # drop zero-variance
  keep_var <- apply(mat0, 2, function(x) stats::var(x) > 0)
  mat0 <- mat0[, keep_var, drop=FALSE]
  if (ncol(mat0) < 2) stop("Too few features after removing zero-variance features: ", rank_name)
  
  # prevalence filter
  if (mode == "filtered") {
    prev <- colMeans(mat0 > 0)
    mat <- mat0[, prev >= prev_thr, drop=FALSE]
  } else {
    mat <- mat0
  }
  if (ncol(mat) < 2) stop("Too few features after prevalence filtering: ", rank_name)
  
  df <- as.data.frame(mat) %>%
    mutate(sample_id = meta2$sample_id) %>%
    left_join(meta2 %>% select(sample_id, age_groups), by = "sample_id") %>%
    pivot_longer(cols = -c(sample_id, age_groups),
                 names_to = "taxon", values_to = "relab") %>%
    mutate(
      taxon = as.character(taxon),
      relab = as.numeric(relab)
    )
  
  df
}

summarize_by_agegroup <- function(long_df){
  long_df %>%
    group_by(age_groups, taxon) %>%
    summarize(mean_relab = mean(relab, na.rm = TRUE), .groups = "drop")
}

collapse_to_topN <- function(sum_df, top_n){
  # pick top taxa by overall mean
  top_taxa <- sum_df %>%
    group_by(taxon) %>%
    summarize(overall_mean = mean(mean_relab, na.rm=TRUE), .groups="drop") %>%
    arrange(desc(overall_mean)) %>%
    slice_head(n = top_n) %>%
    pull(taxon)
  
  out <- sum_df %>%
    mutate(taxon2 = ifelse(taxon %in% top_taxa, taxon, "Others")) %>%
    group_by(age_groups, taxon2) %>%
    summarize(mean_relab = sum(mean_relab, na.rm=TRUE), .groups="drop") %>%
    mutate(
      taxon2 = factor(taxon2, levels = c(top_taxa, "Others"))
    )
  out
}

plot_stacked <- function(df_top, rank_name, out_dir){
  # normalize to 1 per group (safety)
  df_plot <- df_top %>%
    group_by(age_groups) %>%
    mutate(mean_relab = mean_relab / sum(mean_relab + 1e-12)) %>%
    ungroup()
  
  taxa_levels <- levels(df_plot$taxon2)
  taxa_pal <- make_taxa_palette(taxa_levels)
  
  p <- ggplot(df_plot, aes(x = age_groups, y = mean_relab, fill = taxon2)) +
    geom_col(width = 0.75, color = "black", linewidth = 0.2) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    scale_fill_manual(values = taxa_pal, drop = FALSE) +
    labs(
      x = NULL,
      y = "Mean relative abundance",
      fill = str_to_title(rank_name),
      title = paste0("Microbiome composition (", rank_name, ") — ", cohort, " — ", layer, " — ", mode, " — ", prev_tag)
    ) +
    theme_publication_classic(base_size = 14) +
    theme(
      legend.key.height = unit(0.35, "cm"),
      legend.key.width  = unit(0.35, "cm")
    )
  
  fn_pdf <- file.path(out_dir, paste0("composition_stacked_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".pdf"))
  fn_png <- file.path(out_dir, paste0("composition_stacked_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".png"))
  
  ggsave(fn_pdf, p, width = 8.5, height = 4.5, dpi = 300)
  ggsave(fn_png, p, width = 8.5, height = 4.5, dpi = 300)
  
  p
}

# -------------------------
# Run: PHYLUM + GENUS
# -------------------------
cat("== 01_composition_stacked_barplot ==\n")
cat("cohort   :", cohort, "\n")
cat("layer    :", layer, "\n")
cat("mode     :", mode, "\n")
cat("prev_thr :", prev_thr, "\n")
cat("meta     :", layer_path, "\n")
cat("outroot  :", out_root, "\n\n")

# PHYLUM
rank_name <- "phylum"
out_dir_phylum <- file.path(out_root, rank_name, layer, mode, prev_tag)
dir.create(out_dir_phylum, recursive=TRUE, showWarnings=FALSE)

ph_long <- prep_long_abund("phylum")
ph_sum  <- summarize_by_agegroup(ph_long)
ph_top  <- collapse_to_topN(ph_sum, top_phylum)
plot_stacked(ph_top, "phylum", out_dir_phylum)

# GENUS
rank_name <- "genus"
out_dir_genus <- file.path(out_root, rank_name, layer, mode, prev_tag)
dir.create(out_dir_genus, recursive=TRUE, showWarnings=FALSE)

ge_long <- prep_long_abund("genus")
ge_sum  <- summarize_by_agegroup(ge_long)
ge_top  <- collapse_to_topN(ge_sum, top_genus)
plot_stacked(ge_top, "genus", out_dir_genus)

# provenance
writeLines(
  c(
    paste("timestamp:", Sys.time()),
    paste("command:", paste(commandArgs(), collapse = " ")),
    paste("cohort:", cohort),
    paste("layer:", layer),
    paste("mode:", mode),
    paste("prev_thr:", prev_thr),
    paste("top_phylum:", top_phylum),
    paste("top_genus:", top_genus),
    paste("layer_file:", layer_path)
  ),
  file.path(out_root, paste0("run_info_", cohort, "_composition_", layer, "_", mode, "_", prev_tag, ".txt"))
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_root, paste0("sessionInfo_", cohort, "_composition_", layer, "_", mode, "_", prev_tag, ".txt"))
)

message("Composition plots completed: ", cohort, " / ", layer, " / ", mode, " (prev=", prev_thr, ")")
message("Outputs saved under: ", out_root)