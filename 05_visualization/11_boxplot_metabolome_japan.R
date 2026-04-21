#!/usr/bin/env Rscript
# ------------------------------------------------------------
# scripts/03_statistics/02_visualization/08_boxplot_metabolome_japan_log2.R
#
# PURPOSE
#   Log10 boxplots for significant metabolites from Japan MWU summaries.
#   Panel types per layer:
#     A) Pairwise age: eoCRC vs yHC  /  loCRC vs oHC  (one PDF per feature)
#     B) Four-group:   eoCRC / yHC / loCRC / oHC  (x-axis order)
#        Sig bars: eoCRC_vs_yHC, loCRC_vs_oHC, eoCRC_vs_loCRC, yHC_vs_oHC
#     C) Stage-wise EO: eoCRC(all) / S0 / SI/II / SIII/IV / yHC
#        x1=eoCRC from age summary; x2-4 from stage summary; x5=yHC
#     D) Stage-wise LO: loCRC(all) / S0 / SI/II / SIII/IV / oHC
#        Same structure for loCRC vs oHC
#
# FILE STRUCTURE (02_summary layout)
#   {root}/japan/02_summary/metab/metab/{layer}/
#     summary_two_sided_age_metab_japan_metab_{layer}.csv
#     summary_two_sided_stage_metab_japan_metab_{layer}.csv
#
#   Wide-format columns expected:
#     age   CSV: feature, p_eoCRC_vs_yHC, cliff_eoCRC_vs_yHC,
#                         p_loCRC_vs_oHC,  cliff_loCRC_vs_oHC,
#                         p_eoCRC_vs_loCRC, cliff_eoCRC_vs_loCRC,
#                         p_yHC_vs_oHC,     cliff_yHC_vs_oHC
#     stage CSV: feature, p_eoCRC_S0_vs_yHC,      cliff_eoCRC_S0_vs_yHC,
#                         p_eoCRC_SI_II_vs_yHC,   cliff_eoCRC_SI_II_vs_yHC,
#                         p_eoCRC_SIII_IV_vs_yHC, cliff_eoCRC_SIII_IV_vs_yHC,
#                         p_loCRC_S0_vs_oHC,      cliff_loCRC_S0_vs_oHC,
#                         p_loCRC_SI_II_vs_oHC,   cliff_loCRC_SI_II_vs_oHC,
#                         p_loCRC_SIII_IV_vs_oHC, cliff_loCRC_SIII_IV_vs_oHC
#
# USAGE:
#   Rscript scripts/03_statistics/02_visualization/08_boxplot_metabolome_japan_log2.R \
#     --project_root /Users/nofinska/yCRC/multiomics \
#     --layers       matched,subset                   \
#     --top_n        100
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
})

# Parse command-line arguments
option_list <- list(
  make_option("--project_root", type = "character", default = NA_character_,
              help = "Absolute path to project root (sets working dir)"),
  make_option("--root", type = "character",
              default = "results/03_statistics",
              help = "Root statistics dir [default: results/03_statistics]"),
  make_option("--out_root", type = "character",
              default = "results/03_statistics/02_visualization",
              help = "Root output directory [default: results/03_statistics/02_visualization]"),
  make_option("--layers", type = "character", default = "matched,subset",
              help = "Comma-separated layers to process [default: matched,subset]"),
  make_option("--top_n", type = "integer", default = 100,
              help = "Top metabolites per panel [default: 100]"),
  make_option("--width", type = "double", default = 6,
              help = "Plot width in inches [default: 6]"),
  make_option("--height", type = "double", default = 9,
              help = "Plot height in inches [default: 9]"),
  make_option("--pseudocount", type = "double", default = 1,
              help = "Pseudocount added before log2 transform [default: 1]")
)

opt <- parse_args(OptionParser(option_list = option_list))

# Set working directory if provided
if (!is.na(opt$project_root) && nzchar(opt$project_root)) {
  if (!dir.exists(opt$project_root))
    stop("--project_root does not exist: ", opt$project_root, call. = FALSE)
  setwd(opt$project_root)
  message("Working directory: ", opt$project_root)
}

if (!dir.exists(opt$root))
  stop("--root not found: ", opt$root, call. = FALSE)
if (!is.finite(opt$pseudocount) || opt$pseudocount < 0)
  stop("--pseudocount must be >= 0", call. = FALSE)

layers <- str_trim(str_split(opt$layers, ",")[[1]])
layers <- layers[nzchar(layers)]

# Helper functions
to_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

read_wide <- function(path) {
  if (grepl("\\.csv$", path, ignore.case = TRUE))
    read_csv(path, show_col_types = FALSE)
  else
    read_tsv(path, show_col_types = FALSE)
}

symfun <- function(p, cliff) {
  if (is.na(p) || p >= 0.05 || is.na(cliff)) return("")
  level <- if (p < 0.001) 3 else if (p < 0.01) 2 else 1
  if      (cliff > 0) paste(rep("+", level), collapse = "")
  else if (cliff < 0) paste(rep("-", level), collapse = "")
  else ""
}

# Safe palette lookup (avoids subscript-out-of-bounds for missing keys)
safe_pal <- function(pal, key) {
  val <- pal[key][[1]]
  if (is.null(val) || (length(val) == 1 && is.na(val))) NULL else val
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# Load color palettes
load_palettes <- function() {
  source("scripts/utils/color_palette_japan.R", local = TRUE)
  if (!exists("color_palette"))
    stop("color_palette not found in scripts/utils/color_palette_japan.R")
  if (is.null(color_palette$four_group))
    stop("color_palette$four_group not found")
  if (is.null(color_palette$stage))
    stop("color_palette$stage not found")
  list(four = color_palette$four_group, stage = color_palette$stage)
}

# Resolve file paths
resolve_summary <- function(root, layer, category) {
  fname <- paste0("summary_two_sided_", category, "_metab_japan_metab_", layer, ".csv")
  fpath <- file.path(root, "japan", "02_summary", "metab", "metab", layer, fname)
  if (!file.exists(fpath)) {
    message("  [not found] ", fpath)
    return(NULL)
  }
  message("  Found: ", fpath)
  fpath
}

resolve_metabolome <- function() {
  for (p in c("data/raw/metabolome_japan.tsv", "data/raw/metabolome_japan.csv")) {
    if (file.exists(p)) return(p)
  }
  stop("Missing metabolome_japan.tsv or metabolome_japan.csv in data/raw/", call. = FALSE)
}

resolve_metadata <- function(layer) {
  layer <- tolower(layer)
  if (layer == "subset") {
    p <- "data/processed/japan/japan_subset_metag_metab_available.csv"
    if (file.exists(p)) return(p)
  }
  p <- file.path("data", "processed", "japan", paste0("japan_", layer, "_all.csv"))
  if (!file.exists(p)) stop("Missing metadata: ", p, call. = FALSE)
  p
}

# ============================================================
# 4)  Read summary CSV (wide format) + extract p/cliff per pair
# ============================================================
read_summary_wide <- function(path) {
  df <- read_csv(path, show_col_types = FALSE)
  df %>%
    mutate(feature = as.character(feature)) %>%
    mutate(across(starts_with("p_"),     ~ to_numeric(.x))) %>%
    mutate(across(starts_with("cliff_"), ~ to_numeric(.x)))
}

# Get top_n features ranked by minimum p across a set of p-columns
get_top_features_wide <- function(df, p_cols, top_n) {
  p_cols_present <- intersect(p_cols, names(df))
  if (length(p_cols_present) == 0) return(character(0))
  df %>%
    select(feature, all_of(p_cols_present)) %>%
    rowwise() %>%
    mutate(min_p = min(c_across(all_of(p_cols_present)), na.rm = TRUE)) %>%
    ungroup() %>%
    filter(is.finite(min_p)) %>%
    arrange(min_p) %>%
    slice_head(n = top_n) %>%
    pull(feature)
}

# Get p and cliff for one pair from wide-format summary row
get_pair_stats <- function(df, sp, pair) {
  pcol  <- paste0("p_",     pair)
  ccol  <- paste0("cliff_", pair)
  row   <- df %>% filter(feature == sp)
  if (nrow(row) == 0) return(list(p = NA_real_, cliff = NA_real_))
  list(
    p     = if (pcol %in% names(row)) row[[pcol]][1] else NA_real_,
    cliff = if (ccol %in% names(row)) row[[ccol]][1] else NA_real_
  )
}

# ============================================================
# 5)  Dedup metabolome
# ============================================================
dedup_metab <- function(df) {
  if (!"sample_id" %in% names(df)) stop("Metabolome table must contain sample_id")
  num_cols <- setdiff(names(df), "sample_id")
  df %>%
    rowwise() %>%
    mutate(
      nonzero  = sum(c_across(all_of(num_cols)) != 0, na.rm = TRUE),
      totalsum = sum(c_across(all_of(num_cols)),       na.rm = TRUE)
    ) %>%
    ungroup() %>%
    group_by(sample_id) %>%
    slice_max(order_by = nonzero,   n = 1, with_ties = TRUE) %>%
    slice_max(order_by = totalsum,  n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(-nonzero, -totalsum)
}

# ============================================================
# 6)  Plot functions
# ============================================================

clean_metab_label <- function(x) sub("^[^_]*_", "", x)

# Keep +/++/+++ (or -/--/---) directly from symfun — no conversion to *
sym_to_plus <- function(sym) {
  if (is.null(sym) || sym == "") return("")
  sym   # pass through as-is: "+", "++", "+++", "-", "--", "---"
}

# Significance bar: horizontal bracket between x1 and x2 with +/- label above
# y positions computed from nonzero data on the raw (pre-log) scale
add_sig_bars <- function(p, sub_nz, group_col, comps) {
  active <- Filter(function(z) nzchar(sym_to_plus(z$sym %||% "")), comps)
  if (length(active) == 0) return(p)

  # One global ymax from all nonzero values, then stack bars upward
  global_max <- max(sub_nz$plot_value, na.rm = TRUE)
  if (!is.finite(global_max) || global_max <= 0) return(p)

  # Step size: 30% of global_max on raw scale (log10 axis handles visual spacing)
  step <- global_max * 0.30

  for (i in seq_along(active)) {
    cmp   <- active[[i]]
    label <- sym_to_plus(cmp$sym)
    x1    <- cmp$x1
    x2    <- cmp$x2
    y_bar <- global_max + step * i
    y_txt <- y_bar * 1.10

    # Horizontal bracket line
    p <- p +
      annotate("segment",
               x = x1, xend = x2, y = y_bar, yend = y_bar,
               linewidth = 0.9, colour = "black") +
      # Left tick
      annotate("segment",
               x = x1, xend = x1, y = y_bar * 0.95, yend = y_bar,
               linewidth = 0.9, colour = "black") +
      # Right tick
      annotate("segment",
               x = x2, xend = x2, y = y_bar * 0.95, yend = y_bar,
               linewidth = 0.9, colour = "black") +
      # Label
      annotate("text",
               x = mean(c(x1, x2)), y = y_txt,
               label = label, size = 9, fontface = "bold", colour = "black")
  }
  p
}

# Clean white panel, no gridlines, portrait
theme_boxplot <- function(base_size = 14) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      plot.title        = element_text(size = 25, hjust = 0.5, face = "bold.italic",
                                       margin = margin(b = 18)),   # push title up from frame
      axis.title.y      = element_text(size = 23, face = "bold", angle = 90,
                                       vjust = 0.5, margin = margin(r = 10)),
      axis.title.x      = element_text(size = 23, face = "bold"),
      axis.text.x       = element_text(size = 21, colour = "black",
                                       angle = 0, hjust = 0.5),
      axis.text.y       = element_text(size = 21, colour = "black"),
      panel.grid        = element_blank(),
      panel.background  = element_rect(fill = "white", colour = "black", linewidth = 0.8),
      plot.background   = element_rect(fill = "white", colour = NA),
      legend.position   = "none",
      plot.margin       = margin(40, 20, 20, 20)   # extra top margin for bars + title
    )
}

# Core builder:
#   - boxplot fill = white, outline/median line = palette colour
#   - all jitter dots solid (shape=16), coloured by group — zeros at pseudo level too
build_boxplot <- function(sub, group_col, levels_vec, pal, ylab,
                           feature_label, x_labels = NULL) {
  pos    <- sub$abundance[is.finite(sub$abundance) & sub$abundance > 0]
  pseudo <- if (length(pos) > 0) min(pos) / 2 else 1e-6

  sub <- sub %>%
    mutate(
      grp_f      = factor(.data[[group_col]], levels = levels_vec),
      is_nonzero = is.finite(abundance) & abundance > 0,
      plot_value = ifelse(is_nonzero, abundance, pseudo)
    ) %>%
    filter(!is.na(grp_f), is.finite(plot_value))

  sub_nz <- filter(sub, is_nonzero)
  sub_z  <- filter(sub, !is_nonzero)

  if (is.null(x_labels))
    x_labels <- setNames(levels_vec, levels_vec)

  # Build palette-mapped colour scale (outline) — fill always white
  p <- ggplot() +
    # Boxplot: white fill, coloured outline + median line
    geom_boxplot(
      data    = sub_nz,
      mapping = aes(x = grp_f, y = plot_value, colour = grp_f),
      fill    = "white",
      width   = 0.55,
      linewidth = 0.9,
      outlier.shape = NA   # jitter handles all dots below
    ) +
    # All nonzero dots — solid, coloured
    geom_jitter(
      data    = sub_nz,
      mapping = aes(x = grp_f, y = plot_value, colour = grp_f),
      width   = 0.20, size = 2.5, alpha = 0.85, shape = 16
    ) +
    # Zero dots — spread horizontally only, y stays fixed at pseudo
    { if (nrow(sub_z) > 0)
        geom_jitter(
          data     = sub_z,
          mapping  = aes(x = grp_f, y = plot_value, colour = grp_f),
          width    = 0.25, height = 0,   # x-spread only, y perfectly fixed
          size = 2.0, alpha = 0.65, shape = 16
        )
      else list()
    } +
    scale_y_continuous(trans = "log10") +
    scale_colour_manual(values = pal) +
    scale_x_discrete(labels = x_labels, drop = FALSE) +
    theme_boxplot() +
    labs(title = feature_label, x = NULL, y = ylab)

  list(p = p, sub_nz = sub_nz, group_col = "grp_f")
}

# ---- Two-group: eoCRC vs yHC  /  loCRC vs oHC ----
make_two_group_plot_with_stars <- function(sub, feature_label, groups, group_col,
                                           pal, pseudocount, ylab, comps) {
  res <- build_boxplot(sub, group_col, groups, pal, ylab, feature_label)
  add_sig_bars(res$p, res$sub_nz, res$group_col, comps)
}

# ---- Stage panel: EO or LO (3 stages + HC reference) ----
# Explicit label map: strips eoCRC_/loCRC_ prefix and formats _ as /
# e.g. eoCRC_SI_II → "SI/II",  yHC → "yHC",  oHC → "oHC"
make_stage_plot <- function(sub, feature_label, stage_levels, pal_stage,
                            pseudocount, ylab, comps) {
  display <- sapply(stage_levels, function(x) {
    if (x %in% c("eoCRC", "loCRC")) return(paste0(x, "(all)"))
    x2 <- sub("^(eo|lo)CRC_", "", x)   # strip group prefix
    gsub("_", "/", x2)                  # SI_II → SI/II, SIII_IV → SIII/IV
  })
  x_labels <- setNames(display, stage_levels)
  res <- build_boxplot(sub, "stage_plot", stage_levels, pal_stage,
                       ylab, feature_label, x_labels)
  add_sig_bars(res$p, res$sub_nz, res$group_col, comps)
}

# ---- Stage-wise plot: eoCRC(all) / S0 / SI/II / SIII/IV / yHC (or oHC) ----
# stage_levels: 5-element vector e.g. c("eoCRC","eoCRC_S0","eoCRC_SI_II","eoCRC_SIII_IV","yHC")
# Display labels: eoCRC→"eoCRC", eoCRC_S0→"S0", eoCRC_SI_II→"SI/II",
#                 eoCRC_SIII_IV→"SIII/IV", yHC→"yHC"  (same logic for loCRC/oHC)
make_stagewise_plot <- function(sub, feature_label, stage_levels, pal_sw,
                                ylab, comps) {
  display <- sapply(stage_levels, function(x) {
    x2 <- sub("^(eo|lo)CRC_", "", x)   # strip group prefix
    gsub("_", "/", x2)                  # SI_II → SI/II, SIII_IV → SIII/IV
  })
  x_labels <- setNames(display, stage_levels)
  res <- build_boxplot(sub, "stage_plot", stage_levels, pal_sw,
                       ylab, feature_label, x_labels)
  add_sig_bars(res$p, res$sub_nz, res$group_col, comps)
}

# Merge age + stage summary tables on feature.
# Returns wide df with columns from both, used for unified feature ranking.
merge_age_stage <- function(age_df, stage_df) {
  if (is.null(age_df) && is.null(stage_df)) return(NULL)
  if (is.null(age_df))    return(stage_df)
  if (is.null(stage_df))  return(age_df)
  dplyr::full_join(age_df, stage_df, by = "feature")
}

# ============================================================
# 7)  Main processing loop
# ============================================================
pal <- load_palettes()

metab_path <- resolve_metabolome()
message("Metabolome: ", metab_path)
metab <- read_wide(metab_path)
metab <- dedup_metab(metab)
if (!"sample_id" %in% names(metab)) stop("Metabolome table must contain sample_id")
metab <- metab %>%
  select(-any_of(c("metagenome_run_id", "run_id"))) %>%
  mutate(sample_id = as.character(sample_id))

for (layer in layers) {
  message(strrep("=", 55))
  message("Layer: ", layer)
  message(strrep("=", 55))

  # ---- Resolve summary files ----
  age_path   <- resolve_summary(opt$root, layer, "age")
  stage_path <- resolve_summary(opt$root, layer, "stage")

  if (is.null(age_path) && is.null(stage_path)) {
    message("  [skip] No age or stage summary found for layer=", layer)
    next
  }

  # ---- Load metadata ----
  meta_path <- tryCatch(resolve_metadata(layer),
                        error = function(e) { message("  [skip] ", e$message); NULL })
  if (is.null(meta_path)) next

  meta <- read_csv(meta_path, show_col_types = FALSE) %>%
    mutate(sample_id = as.character(sample_id))

  if (!"sample_id"  %in% names(meta)) stop("Metadata must contain sample_id")
  if (!"age_groups" %in% names(meta)) stop("Metadata must contain age_groups")
  if (!"stage"      %in% names(meta)) stop("Metadata must contain stage")

  # Recode stage → prefixed stage_clean (eoCRC_S0, loCRC_SI_II, etc.)
  meta <- meta %>%
    mutate(
      stage_raw = case_when(
        stage == "Stage_0"      ~ "S0",
        stage == "Stage_I_II"   ~ "SI_II",
        stage == "Stage_III_IV" ~ "SIII_IV",
        stage == "Normal"       ~ "Normal",
        stage %in% c("S0", "SI_II", "SIII_IV", "Normal") ~ stage,
        TRUE ~ NA_character_
      ),
      # Prefix with age group so EO and LO stages are distinct
      stage_clean = case_when(
        age_groups == "eoCRC" & !is.na(stage_raw) & stage_raw != "Normal"
          ~ paste0("eoCRC_", stage_raw),
        age_groups == "loCRC" & !is.na(stage_raw) & stage_raw != "Normal"
          ~ paste0("loCRC_", stage_raw),
        age_groups == "yHC"   ~ "yHC",
        age_groups == "oHC"   ~ "oHC",
        TRUE ~ NA_character_
      )
    )

  # Overlap samples
  overlap <- intersect(metab$sample_id, meta$sample_id)
  if (length(overlap) == 0) {
    message("  [skip] No overlapping sample_id for layer=", layer)
    next
  }

  ab_sub   <- metab %>% filter(sample_id %in% overlap)
  meta_sub <- meta  %>% filter(sample_id %in% overlap)

  ab_long <- ab_sub %>%
    pivot_longer(-sample_id, names_to = "feature", values_to = "abundance") %>%
    mutate(abundance = to_numeric(abundance)) %>%
    left_join(meta_sub %>% select(sample_id, age_groups, stage_clean),
              by = "sample_id")

  # ==========================================================
  # PANEL A — eoCRC vs yHC  (individual plots)
  # ==========================================================
  if (!is.null(age_path)) {
    df_age <- read_summary_wide(age_path)

    ylab <- "Log10 Metabolite Concentration"

    # ---- A1: eoCRC vs yHC ----
    eo_feats <- get_top_features_wide(df_age, "p_eoCRC_vs_yHC", opt$top_n)

    if (length(eo_feats) > 0) {
      out_dir_eo <- file.path(opt$out_root, "japan", "boxplot",
                              paste0("metab_", layer), "eoCRC_vs_yHC_log10")
      dir.create(out_dir_eo, recursive = TRUE, showWarnings = FALSE)

      pal_eo <- c(
        eoCRC = safe_pal(pal$four, "eoCRC") %||% "#C94C6A",
        yHC   = safe_pal(pal$four, "yHC")   %||% "#9ECAE1"
      )

      for (sp in eo_feats) {
        sub <- ab_long %>%
          filter(feature == sp,
                 age_groups %in% c("eoCRC", "yHC"),
                 !is.na(abundance))

        if (nrow(sub) < 6) next

        sp_label <- clean_metab_label(sp)
        st    <- get_pair_stats(df_age, sp, "eoCRC_vs_yHC")
        comps <- list(list(pair = "eoCRC_vs_yHC", x1 = 1, x2 = 2,
                           sym = symfun(st$p, st$cliff)))

        p <- make_two_group_plot_with_stars(sub, sp_label,
                                            groups      = c("eoCRC", "yHC"),
                                            group_col   = "age_groups",
                                            pal         = pal_eo,
                                            pseudocount = opt$pseudocount,
                                            ylab        = ylab,
                                            comps       = comps)

        out_name <- paste0("boxplot_metab_japan_", layer,
                           "__", sp, "_eoCRC_vs_yHC_log10.pdf")
        ggsave(file.path(out_dir_eo, out_name), p,
               width = opt$width, height = opt$height, bg = "white")
      }
      message("  eoCRC vs yHC plots saved → ", out_dir_eo)
    }

    # ---- A2: loCRC vs oHC ----
    lo_feats <- get_top_features_wide(df_age, "p_loCRC_vs_oHC", opt$top_n)

    if (length(lo_feats) > 0) {
      out_dir_lo <- file.path(opt$out_root, "japan", "boxplot",
                              paste0("metab_", layer), "loCRC_vs_oHC_log10")
      dir.create(out_dir_lo, recursive = TRUE, showWarnings = FALSE)

      pal_lo <- c(
        loCRC = safe_pal(pal$four, "loCRC") %||% "#6A51A3",
        oHC   = safe_pal(pal$four, "oHC")   %||% "#08519C"
      )

      for (sp in lo_feats) {
        sub <- ab_long %>%
          filter(feature == sp,
                 age_groups %in% c("loCRC", "oHC"),
                 !is.na(abundance))

        if (nrow(sub) < 6) next

        sp_label <- clean_metab_label(sp)
        st    <- get_pair_stats(df_age, sp, "loCRC_vs_oHC")
        comps <- list(list(pair = "loCRC_vs_oHC", x1 = 1, x2 = 2,
                           sym = symfun(st$p, st$cliff)))

        p <- make_two_group_plot_with_stars(sub, sp_label,
                                            groups      = c("loCRC", "oHC"),
                                            group_col   = "age_groups",
                                            pal         = pal_lo,
                                            pseudocount = opt$pseudocount,
                                            ylab        = ylab,
                                            comps       = comps)

        out_name <- paste0("boxplot_metab_japan_", layer,
                           "__", sp, "_loCRC_vs_oHC_log10.pdf")
        ggsave(file.path(out_dir_lo, out_name), p,
               width = opt$width, height = opt$height, bg = "white")
      }
      message("  loCRC vs oHC plots saved → ", out_dir_lo)
    }
  }

  # ==========================================================
  # PANEL B — Stage EO: eoCRC_S0 / eoCRC_SI_II / eoCRC_SIII_IV vs yHC
  # ==========================================================
  ylab <- "Log10 Metabolite Concentration"
  if (!is.null(stage_path)) {
    df_stage <- read_summary_wide(stage_path)

    # --- EO stage panel ---
    eo_p_cols <- c("p_eoCRC_S0_vs_yHC",
                   "p_eoCRC_SI_II_vs_yHC",
                   "p_eoCRC_SIII_IV_vs_yHC")

    top_feats_eo <- get_top_features_wide(df_stage, eo_p_cols, opt$top_n)

    if (length(top_feats_eo) > 0) {
      out_dir_eo <- file.path(opt$out_root, "japan", "boxplot",
                              paste0("metab_", layer), "stage_eo_log2")
      dir.create(out_dir_eo, recursive = TRUE, showWarnings = FALSE)

      eo_levels <- c("eoCRC_S0", "eoCRC_SI_II", "eoCRC_SIII_IV", "yHC")

      pal_eo <- c(
        eoCRC_S0      = safe_pal(pal$stage, "eoCRC_S0")      %||% "#F4A3B5",
        eoCRC_SI_II   = safe_pal(pal$stage, "eoCRC_SI_II")   %||% "#E76F8A",
        eoCRC_SIII_IV = safe_pal(pal$stage, "eoCRC_SIII_IV") %||% "#C94C6A",
        yHC           = safe_pal(pal$stage, "yHC")           %||% "#74C476"
      )

      for (sp in top_feats_eo) {
        sub <- ab_long %>%
          filter(feature == sp,
                 stage_clean %in% eo_levels,
                 !is.na(abundance)) %>%
          mutate(stage_plot = stage_clean)

        if (nrow(sub) < 10) next

        sp_label <- clean_metab_label(sp)

        comps <- list(
          list(pair = "eoCRC_S0_vs_yHC",      x1 = 1, x2 = 4),
          list(pair = "eoCRC_SI_II_vs_yHC",   x1 = 2, x2 = 4),
          list(pair = "eoCRC_SIII_IV_vs_yHC", x1 = 3, x2 = 4)
        )
        comps <- lapply(comps, function(z) {
          st <- get_pair_stats(df_stage, sp, z$pair)
          z$sym <- symfun(st$p, st$cliff)
          z
        })

        p <- make_stage_plot(sub, sp_label, eo_levels, pal_eo,
                             opt$pseudocount, ylab, comps)

        out_name <- paste0("boxplot_metab_japan_metab_", layer,
                           "__", sp, "_stage_eo_log2.pdf")
        ggsave(file.path(out_dir_eo, out_name), p,
               width = opt$width, height = opt$height, bg = "white")
      }
      message("  Stage EO plots saved → ", out_dir_eo)
    }

    # --- LO stage panel ---
    lo_p_cols <- c("p_loCRC_S0_vs_oHC",
                   "p_loCRC_SI_II_vs_oHC",
                   "p_loCRC_SIII_IV_vs_oHC")

    top_feats_lo <- get_top_features_wide(df_stage, lo_p_cols, opt$top_n)

    if (length(top_feats_lo) > 0) {
      out_dir_lo <- file.path(opt$out_root, "japan", "boxplot",
                              paste0("metab_", layer), "stage_lo_log2")
      dir.create(out_dir_lo, recursive = TRUE, showWarnings = FALSE)

      lo_levels <- c("loCRC_S0", "loCRC_SI_II", "loCRC_SIII_IV", "oHC")

      pal_lo <- c(
        loCRC_S0      = safe_pal(pal$stage, "loCRC_S0")      %||% "#B9A3D6",
        loCRC_SI_II   = safe_pal(pal$stage, "loCRC_SI_II")   %||% "#8B6FB8",
        loCRC_SIII_IV = safe_pal(pal$stage, "loCRC_SIII_IV") %||% "#6A51A3",
        oHC           = safe_pal(pal$stage, "oHC")           %||% "#9ECAE1"
      )

      for (sp in top_feats_lo) {
        sub <- ab_long %>%
          filter(feature == sp,
                 stage_clean %in% lo_levels,
                 !is.na(abundance)) %>%
          mutate(stage_plot = stage_clean)

        if (nrow(sub) < 10) next

        sp_label <- clean_metab_label(sp)

        comps <- list(
          list(pair = "loCRC_S0_vs_oHC",      x1 = 1, x2 = 4),
          list(pair = "loCRC_SI_II_vs_oHC",   x1 = 2, x2 = 4),
          list(pair = "loCRC_SIII_IV_vs_oHC", x1 = 3, x2 = 4)
        )
        comps <- lapply(comps, function(z) {
          st <- get_pair_stats(df_stage, sp, z$pair)
          z$sym <- symfun(st$p, st$cliff)
          z
        })

        p <- make_stage_plot(sub, sp_label, lo_levels, pal_lo,
                             opt$pseudocount, ylab, comps)

        out_name <- paste0("boxplot_metab_japan_metab_", layer,
                           "__", sp, "_stage_lo_log2.pdf")
        ggsave(file.path(out_dir_lo, out_name), p,
               width = opt$width, height = opt$height, bg = "white")
      }
      message("  Stage LO plots saved → ", out_dir_lo)
    }
  }

  # ==========================================================
  # PANEL B — Four-group: eoCRC / yHC / loCRC / oHC
  #   Features ranked by min p across all 4 age pairs.
  #   Sig bars: eoCRC_vs_yHC (1↔2), loCRC_vs_oHC (3↔4),
  #             eoCRC_vs_loCRC (1↔3), yHC_vs_oHC (2↔4)
  # ==========================================================
  if (!is.null(age_path)) {
    df_age_fg <- read_summary_wide(age_path)

    fg_p_cols <- c("p_eoCRC_vs_yHC", "p_loCRC_vs_oHC",
                   "p_eoCRC_vs_loCRC", "p_yHC_vs_oHC")
    fg_feats <- get_top_features_wide(df_age_fg, fg_p_cols, opt$top_n)

    if (length(fg_feats) > 0) {
      out_dir_fg <- file.path(opt$out_root, "japan", "boxplot",
                              paste0("metab_", layer), "four_group")
      dir.create(out_dir_fg, recursive = TRUE, showWarnings = FALSE)

      fg_levels <- c("eoCRC", "yHC", "loCRC", "oHC")
      pal_fg <- c(
        eoCRC = safe_pal(pal$four, "eoCRC") %||% "#C94C6A",
        yHC   = safe_pal(pal$four, "yHC")   %||% "#9ECAE1",
        loCRC = safe_pal(pal$four, "loCRC") %||% "#6A51A3",
        oHC   = safe_pal(pal$four, "oHC")   %||% "#08519C"
      )

      for (sp in fg_feats) {
        sub <- ab_long %>%
          filter(feature == sp,
                 age_groups %in% fg_levels,
                 !is.na(abundance))
        if (nrow(sub) < 8) next

        sp_label <- clean_metab_label(sp)
        comps <- list(
          list(pair = "eoCRC_vs_yHC",   x1 = 1, x2 = 2),
          list(pair = "loCRC_vs_oHC",   x1 = 3, x2 = 4),
          list(pair = "eoCRC_vs_loCRC", x1 = 1, x2 = 3),
          list(pair = "yHC_vs_oHC",     x1 = 2, x2 = 4)
        )
        comps <- lapply(comps, function(z) {
          st    <- get_pair_stats(df_age_fg, sp, z$pair)
          z$sym <- symfun(st$p, st$cliff)
          z
        })

        p <- make_two_group_plot_with_stars(sub, sp_label,
                                            groups      = fg_levels,
                                            group_col   = "age_groups",
                                            pal         = pal_fg,
                                            pseudocount = opt$pseudocount,
                                            ylab        = ylab,
                                            comps       = comps)

        out_name <- paste0("boxplot_metab_japan_", layer,
                           "__", sp, "_four_group.pdf")
        ggsave(file.path(out_dir_fg, out_name), p,
               width = opt$width + 1.5, height = opt$height, bg = "white")
      }
      message("  Four-group plots saved → ", out_dir_fg)
    }
  }

  # ==========================================================
  # PANEL C — Stage-wise EO: eoCRC(all) / S0 / SI_II / SIII_IV / yHC
  #   x1 = eoCRC (all stages pooled, from age summary)
  #   x2 = eoCRC_S0, x3 = eoCRC_SI_II, x4 = eoCRC_SIII_IV (stage summary)
  #   x5 = yHC (reference)
  #   Features ranked by min p across merged age+stage columns.
  # ==========================================================
  # PANEL D — Stage-wise LO: loCRC(all) / S0 / SI_II / SIII_IV / oHC
  # ==========================================================
  if (!is.null(age_path) && !is.null(stage_path)) {
    df_age_sw   <- read_summary_wide(age_path)
    df_stage_sw <- read_summary_wide(stage_path)
    df_merged   <- merge_age_stage(df_age_sw, df_stage_sw)

    # ---- C: EO stage-wise ----
    eo_sw_p_cols <- c("p_eoCRC_vs_yHC",
                      "p_eoCRC_S0_vs_yHC",
                      "p_eoCRC_SI_II_vs_yHC",
                      "p_eoCRC_SIII_IV_vs_yHC")
    top_feats_eo_sw <- get_top_features_wide(df_merged, eo_sw_p_cols, opt$top_n)

    if (length(top_feats_eo_sw) > 0) {
      out_dir_eo_sw <- file.path(opt$out_root, "japan", "boxplot",
                                 paste0("metab_", layer), "stagewise_eo")
      dir.create(out_dir_eo_sw, recursive = TRUE, showWarnings = FALSE)

      # x-axis: eoCRC(all), eoCRC_S0, eoCRC_SI_II, eoCRC_SIII_IV, yHC
      sw_eo_levels <- c("eoCRC", "eoCRC_S0", "eoCRC_SI_II", "eoCRC_SIII_IV", "yHC")

      pal_sw_eo <- c(
        eoCRC         = safe_pal(pal$four,  "eoCRC")         %||% "#C94C6A",
        eoCRC_S0      = safe_pal(pal$stage, "eoCRC_S0")      %||% "#F4A3B5",
        eoCRC_SI_II   = safe_pal(pal$stage, "eoCRC_SI_II")   %||% "#E76F8A",
        eoCRC_SIII_IV = safe_pal(pal$stage, "eoCRC_SIII_IV") %||% "#C94C6A",
        yHC           = safe_pal(pal$four,  "yHC")           %||% "#9ECAE1"
      )

      for (sp in top_feats_eo_sw) {
        # Combine age_groups-based rows (for eoCRC all and yHC)
        # with stage_clean-based rows (for eoCRC_S0 etc.)
        sub_age <- ab_long %>%
          filter(feature == sp,
                 age_groups %in% c("eoCRC", "yHC"),
                 !is.na(abundance)) %>%
          mutate(stage_plot = age_groups)

        sub_stage <- ab_long %>%
          filter(feature == sp,
                 stage_clean %in% c("eoCRC_S0", "eoCRC_SI_II", "eoCRC_SIII_IV"),
                 !is.na(abundance)) %>%
          mutate(stage_plot = stage_clean)

        sub <- bind_rows(sub_age, sub_stage)
        if (nrow(sub) < 10) next

        sp_label <- clean_metab_label(sp)

        comps <- list(
          list(pair_src = "age",   pair = "eoCRC_vs_yHC",           x1 = 1, x2 = 5),
          list(pair_src = "stage", pair = "eoCRC_S0_vs_yHC",        x1 = 2, x2 = 5),
          list(pair_src = "stage", pair = "eoCRC_SI_II_vs_yHC",     x1 = 3, x2 = 5),
          list(pair_src = "stage", pair = "eoCRC_SIII_IV_vs_yHC",   x1 = 4, x2 = 5)
        )
        comps <- lapply(comps, function(z) {
          src_df <- if (z$pair_src == "age") df_age_sw else df_stage_sw
          st     <- get_pair_stats(src_df, sp, z$pair)
          z$sym  <- symfun(st$p, st$cliff)
          z
        })

        p <- make_stagewise_plot(sub, sp_label, sw_eo_levels,
                                 pal_sw_eo, ylab, comps)

        out_name <- paste0("boxplot_metab_japan_", layer,
                           "__", sp, "_stagewise_eo.pdf")
        ggsave(file.path(out_dir_eo_sw, out_name), p,
               width = opt$width + 2, height = opt$height, bg = "white")
      }
      message("  Stage-wise EO plots saved → ", out_dir_eo_sw)
    }

    # ---- D: LO stage-wise ----
    lo_sw_p_cols <- c("p_loCRC_vs_oHC",
                      "p_loCRC_S0_vs_oHC",
                      "p_loCRC_SI_II_vs_oHC",
                      "p_loCRC_SIII_IV_vs_oHC")
    top_feats_lo_sw <- get_top_features_wide(df_merged, lo_sw_p_cols, opt$top_n)

    if (length(top_feats_lo_sw) > 0) {
      out_dir_lo_sw <- file.path(opt$out_root, "japan", "boxplot",
                                 paste0("metab_", layer), "stagewise_lo")
      dir.create(out_dir_lo_sw, recursive = TRUE, showWarnings = FALSE)

      sw_lo_levels <- c("loCRC", "loCRC_S0", "loCRC_SI_II", "loCRC_SIII_IV", "oHC")

      pal_sw_lo <- c(
        loCRC         = safe_pal(pal$four,  "loCRC")         %||% "#6A51A3",
        loCRC_S0      = safe_pal(pal$stage, "loCRC_S0")      %||% "#B9A3D6",
        loCRC_SI_II   = safe_pal(pal$stage, "loCRC_SI_II")   %||% "#8B6FB8",
        loCRC_SIII_IV = safe_pal(pal$stage, "loCRC_SIII_IV") %||% "#6A51A3",
        oHC           = safe_pal(pal$four,  "oHC")           %||% "#08519C"
      )

      for (sp in top_feats_lo_sw) {
        sub_age <- ab_long %>%
          filter(feature == sp,
                 age_groups %in% c("loCRC", "oHC"),
                 !is.na(abundance)) %>%
          mutate(stage_plot = age_groups)

        sub_stage <- ab_long %>%
          filter(feature == sp,
                 stage_clean %in% c("loCRC_S0", "loCRC_SI_II", "loCRC_SIII_IV"),
                 !is.na(abundance)) %>%
          mutate(stage_plot = stage_clean)

        sub <- bind_rows(sub_age, sub_stage)
        if (nrow(sub) < 10) next

        sp_label <- clean_metab_label(sp)

        comps <- list(
          list(pair_src = "age",   pair = "loCRC_vs_oHC",           x1 = 1, x2 = 5),
          list(pair_src = "stage", pair = "loCRC_S0_vs_oHC",        x1 = 2, x2 = 5),
          list(pair_src = "stage", pair = "loCRC_SI_II_vs_oHC",     x1 = 3, x2 = 5),
          list(pair_src = "stage", pair = "loCRC_SIII_IV_vs_oHC",   x1 = 4, x2 = 5)
        )
        comps <- lapply(comps, function(z) {
          src_df <- if (z$pair_src == "age") df_age_sw else df_stage_sw
          st     <- get_pair_stats(src_df, sp, z$pair)
          z$sym  <- symfun(st$p, st$cliff)
          z
        })

        p <- make_stagewise_plot(sub, sp_label, sw_lo_levels,
                                 pal_sw_lo, ylab, comps)

        out_name <- paste0("boxplot_metab_japan_", layer,
                           "__", sp, "_stagewise_lo.pdf")
        ggsave(file.path(out_dir_lo_sw, out_name), p,
               width = opt$width + 2, height = opt$height, bg = "white")
      }
      message("  Stage-wise LO plots saved → ", out_dir_lo_sw)
    }
  }
}

message("\nAll metabolome boxplots finished.")
