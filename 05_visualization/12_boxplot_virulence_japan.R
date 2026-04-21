#!/usr/bin/env Rscript
# ------------------------------------------------------------
# scripts/03_statistics/02_visualization/11_boxplot_virulence_japan.R
#
# PURPOSE
#   Log10 boxplots for significant virulence factors — Japan cohort.
#   One-sided MWU (greater) since virulence factors are known CRC-enriched.
#   Cliff's delta shows direction (+/- symbols).
#
#   Panel types per layer:
#     A) Age pairwise:   eoCRC vs yHC  /  loCRC vs oHC
#     B) Four-group:     eoCRC | yHC | loCRC | oHC  (fixed order, drop=FALSE)
#     C) Stagewise EO:   eoCRC(all) | S0 | SI/II | SIII/IV | yHC
#     D) Stagewise LO:   loCRC(all) | S0 | SI/II | SIII/IV | oHC
#
# FIXES vs previous version
#   - scale_x_discrete(drop = FALSE) — prevents group reordering when a group
#     has no data (was the fada x-axis bug)
#   - Age x-order enforced: eoCRC, yHC, loCRC, oHC everywhere
#   - Stage x-order: eoCRC(all), S0, SI/II, SIII/IV, yHC  (5 groups, matches 08)
#   - merge_age_stage() used for unified feature ranking across age + stage
#   - Consistent theme, font sizes, and colour logic across all scripts
#
# USAGE:
#   Rscript scripts/03_statistics/02_visualization/11_boxplot_virulence_japan.R \
#     --project_root /path/to/multiomics \
#     --layers       matched,subset       \
#     --test_type    onesided_greater     \
#     --top_n        50
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
})

# Parse command-line arguments
option_list <- list(
  make_option("--project_root", type = "character", default = NA_character_),
  make_option("--root",     type = "character", default = "results/03_statistics"),
  make_option("--out_root", type = "character", default = "results/03_statistics/02_visualization"),
  make_option("--layers",   type = "character", default = "matched,subset"),
  make_option("--test_type",type = "character", default = "onesided_greater"),
  make_option("--top_n",    type = "integer",   default = 50),
  make_option("--width",    type = "double",    default = 4),
  make_option("--height",   type = "double",    default = 6),
  make_option("--pseudocount", type = "double", default = 1)
)
opt <- parse_args(OptionParser(option_list = option_list))

if (!is.na(opt$project_root) && nzchar(opt$project_root)) {
  if (!dir.exists(opt$project_root)) stop("--project_root not found: ", opt$project_root)
  setwd(opt$project_root)
  message("Working directory: ", opt$project_root)
}
if (!dir.exists(opt$root)) stop("--root not found: ", opt$root)
layers <- str_trim(str_split(opt$layers, ",")[[1]])
layers <- layers[nzchar(layers)]

# Helper functions
to_numeric   <- function(x) suppressWarnings(as.numeric(as.character(x)))
`%||%`       <- function(a, b) if (!is.null(a)) a else b

read_wide <- function(path) {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) read_xlsx(path)
  else if (grepl("\\.csv$", path, ignore.case = TRUE)) read_csv(path, show_col_types = FALSE)
  else read_tsv(path, show_col_types = FALSE)
}

# Cliff's delta symbols: +/++/+++ or -/--/--- for effect direction/magnitude
symfun <- function(p, cliff) {
  if (is.na(p) || p >= 0.05 || is.na(cliff)) return("")
  level <- if (p < 0.001) 3 else if (p < 0.01) 2 else 1
  if      (cliff > 0) paste(rep("+", level), collapse = "")
  else if (cliff < 0) paste(rep("-", level), collapse = "")
  else ""
}

safe_pal <- function(pal, key) {
  val <- pal[key][[1]]
  if (is.null(val) || (length(val) == 1 && is.na(val))) NULL else val
}

# Load color palettes
load_palettes <- function() {
  source("scripts/utils/color_palette_japan.R", local = TRUE)
  if (!exists("color_palette")) stop("color_palette not found")
  if (is.null(color_palette$four_group)) stop("color_palette$four_group not found")
  if (is.null(color_palette$stage))      stop("color_palette$stage not found")
  list(four = color_palette$four_group, stage = color_palette$stage)
}

# Resolve file paths
resolve_summary <- function(root, layer, category, test_type) {
  base <- file.path(root, "japan", "02_summary", "virulence", "virulence", layer)
  stem <- paste0("summary_", test_type, "_", category,
                 "_virulence_japan_virulence_", layer)
  for (ext in c(".xlsx", ".csv")) {
    fp <- file.path(base, paste0(stem, ext))
    if (file.exists(fp)) { message("  Found: ", fp); return(fp) }
  }
  message("  [not found] ", file.path(base, paste0(stem, ".xlsx")))
  NULL
}

resolve_abundance <- function() {
  p <- "data/raw/virulence_relab_japan.tsv"
  if (file.exists(p)) return(p)
  stop("Cannot find: ", p, call. = FALSE)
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

# Process summary files
read_summary_wide <- function(path) {
  df <- read_wide(path)
  df %>%
    mutate(feature = as.character(feature)) %>%
    mutate(across(starts_with("p_"),     ~ to_numeric(.x))) %>%
    mutate(across(starts_with("cliff_"), ~ to_numeric(.x)))
}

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

get_pair_stats <- function(df, sp, pair) {
  pcol <- paste0("p_",     pair)
  ccol <- paste0("cliff_", pair)
  row  <- df %>% filter(feature == sp)
  if (nrow(row) == 0) return(list(p = NA_real_, cliff = NA_real_))
  list(
    p     = if (pcol %in% names(row)) row[[pcol]][1] else NA_real_,
    cliff = if (ccol %in% names(row)) row[[ccol]][1] else NA_real_
  )
}

merge_age_stage <- function(age_df, stage_df) {
  if (is.null(age_df) && is.null(stage_df)) return(NULL)
  if (is.null(age_df))   return(stage_df)
  if (is.null(stage_df)) return(age_df)
  dplyr::full_join(age_df, stage_df, by = "feature")
}

# Theme (consistent across all boxplot scripts)
theme_boxplot <- function(base_size = 14) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      plot.title       = element_text(size = 25, hjust = 0.5, face = "bold.italic",
                                      margin = margin(b = 18)),
      axis.title.y     = element_text(size = 23, face = "bold", angle = 90,
                                      vjust = 0.5, margin = margin(r = 10)),
      axis.title.x     = element_text(size = 23, face = "bold"),
      axis.text.x      = element_text(size = 21, colour = "black",
                                      angle = 0, hjust = 0.5),
      axis.text.y      = element_text(size = 21, colour = "black"),
      panel.grid       = element_blank(),
      panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.8),
      plot.background  = element_rect(fill = "white", colour = NA),
      legend.position  = "none",
      plot.margin      = margin(40, 20, 20, 20)
    )
}

# Plot builders

# Clean stage level labels (e.g., eoCRC_SI_II → SI/II)
clean_stage_label <- function(x) {
  ifelse(
    x %in% c("eoCRC", "loCRC"),
    paste0(x, "(all)"),
    gsub("_", "/", sub("^(eo|lo)CRC_", "", x))
  )
}

# Core boxplot function — enforces factor order with drop=FALSE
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

  p <- ggplot() +
    geom_boxplot(
      data    = sub_nz,
      mapping = aes(x = grp_f, y = plot_value, colour = grp_f),
      fill = "white", width = 0.55, linewidth = 0.9, outlier.shape = NA
    ) +
    geom_jitter(
      data    = sub_nz,
      mapping = aes(x = grp_f, y = plot_value, colour = grp_f),
      width = 0.20, size = 2.5, alpha = 0.85, shape = 16
    ) +
    { if (nrow(sub_z) > 0)
        geom_jitter(
          data    = sub_z,
          mapping = aes(x = grp_f, y = plot_value, colour = grp_f),
          width = 0.25, height = 0, size = 2.0, alpha = 0.65, shape = 16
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

# Add significance bars (brackets with effect size symbols)
add_sig_bars <- function(p, sub_nz, group_col, comps) {
  active <- Filter(function(z) nzchar(z$sym %||% ""), comps)
  if (length(active) == 0) return(p)

  global_max <- max(sub_nz$plot_value, na.rm = TRUE)
  if (!is.finite(global_max) || global_max <= 0) return(p)
  step <- global_max * 0.30

  for (i in seq_along(active)) {
    cmp   <- active[[i]]
    y_bar <- global_max + step * i
    y_txt <- y_bar * 1.10
    p <- p +
      annotate("segment", x = cmp$x1, xend = cmp$x2, y = y_bar, yend = y_bar,
               linewidth = 0.9, colour = "black") +
      annotate("segment", x = cmp$x1, xend = cmp$x1,
               y = y_bar * 0.95, yend = y_bar, linewidth = 0.9, colour = "black") +
      annotate("segment", x = cmp$x2, xend = cmp$x2,
               y = y_bar * 0.95, yend = y_bar, linewidth = 0.9, colour = "black") +
      annotate("text", x = mean(c(cmp$x1, cmp$x2)), y = y_txt,
               label = cmp$sym, size = 9, fontface = "bold", colour = "black")
  }
  p
}

make_plot <- function(sub, feature_label, groups, group_col, pal, ylab,
                      comps, x_labels = NULL) {
  res <- build_boxplot(sub, group_col, groups, pal, ylab, feature_label, x_labels)
  add_sig_bars(res$p, res$sub_nz, res$group_col, comps)
}

# Generate stage x-axis labels
make_stage_x_labels <- function(levels_vec) {
  setNames(clean_stage_label(levels_vec), levels_vec)
}

# Process each layer
pal <- load_palettes()

# Canonical age x-axis order: eoCRC, yHC, loCRC, oHC
FOUR_GRP_LEVELS <- c("eoCRC", "yHC", "loCRC", "oHC")

for (layer in layers) {
  message(strrep("=", 55))
  message("Layer: ", layer)
  message(strrep("=", 55))

  age_path   <- resolve_summary(opt$root, layer, "age",   opt$test_type)
  stage_path <- resolve_summary(opt$root, layer, "stage", opt$test_type)

  if (is.null(age_path) && is.null(stage_path)) {
    message("  [skip] No summaries found for layer=", layer); next
  }

  meta_path <- tryCatch(resolve_metadata(layer),
                        error = function(e) { message("  [skip] ", e$message); NULL })
  if (is.null(meta_path)) next

  meta <- read_csv(meta_path, show_col_types = FALSE) %>%
    mutate(sample_id = as.character(sample_id))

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
      stage_clean = case_when(
        age_groups == "eoCRC" & !is.na(stage_raw) & stage_raw != "Normal"
          ~ paste0("eoCRC_", stage_raw),
        age_groups == "loCRC" & !is.na(stage_raw) & stage_raw != "Normal"
          ~ paste0("loCRC_", stage_raw),
        age_groups == "yHC" ~ "yHC",
        age_groups == "oHC" ~ "oHC",
        TRUE ~ NA_character_
      )
    )

  ab_path <- tryCatch(resolve_abundance(),
                      error = function(e) { message("  [skip] ", e$message); NULL })
  if (is.null(ab_path)) next
  message("  Abundance: ", ab_path)

  ab <- read_wide(ab_path) %>% mutate(sample_id = as.character(sample_id))

  overlap <- intersect(ab$sample_id, meta$sample_id)
  if (length(overlap) == 0) {
    message("  [skip] No overlapping sample_ids"); next
  }

  ab_long <- ab %>%
    filter(sample_id %in% overlap) %>%
    pivot_longer(-sample_id, names_to = "feature", values_to = "abundance") %>%
    mutate(abundance = to_numeric(abundance)) %>%
    left_join(meta %>% filter(sample_id %in% overlap) %>%
                select(sample_id, age_groups, stage_clean),
              by = "sample_id")

  ylab <- "Log10 Relative Abundance"

  # Palette helpers
  pal_two <- function(g1, g2) {
    c(setNames(safe_pal(pal$four, g1) %||% "#C94C6A", g1),
      setNames(safe_pal(pal$four, g2) %||% "#9ECAE1", g2))
  }
  pal_four <- c(
    eoCRC = safe_pal(pal$four, "eoCRC") %||% "#C94C6A",
    yHC   = safe_pal(pal$four, "yHC")   %||% "#9ECAE1",
    loCRC = safe_pal(pal$four, "loCRC") %||% "#6A51A3",
    oHC   = safe_pal(pal$four, "oHC")   %||% "#08519C"
  )

  # Panel A: Pairwise age comparisons
  if (!is.null(age_path)) {
    df_age <- read_summary_wide(age_path)

    for (pair_info in list(
      list(grp1 = "eoCRC", grp2 = "yHC", pair = "eoCRC_vs_yHC"),
      list(grp1 = "loCRC", grp2 = "oHC", pair = "loCRC_vs_oHC")
    )) {
      feats <- get_top_features_wide(df_age, paste0("p_", pair_info$pair), opt$top_n)
      if (length(feats) == 0) next

      out_dir <- file.path(opt$out_root, "japan", "boxplot",
                           paste0("virulence_", layer),
                           paste0(pair_info$grp1, "_vs_", pair_info$grp2))
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

      p_local <- pal_two(pair_info$grp1, pair_info$grp2)

      for (sp in feats) {
        sub <- ab_long %>%
          filter(feature == sp,
                 age_groups %in% c(pair_info$grp1, pair_info$grp2),
                 !is.na(abundance))
        if (nrow(sub) < 6) next

        st    <- get_pair_stats(df_age, sp, pair_info$pair)
        comps <- list(list(x1 = 1, x2 = 2, sym = symfun(st$p, st$cliff)))

        p <- make_plot(sub, sp,
                       groups    = c(pair_info$grp1, pair_info$grp2),
                       group_col = "age_groups",
                       pal = p_local, ylab = ylab, comps = comps)

        out_name <- paste0("boxplot_vir_japan_", layer, "__", sp,
                           "_", pair_info$grp1, "_vs_", pair_info$grp2, ".pdf")
        ggsave(file.path(out_dir, out_name), p,
               width = opt$width, height = opt$height, bg = "white")
      }
      message("  Pairwise plots saved → ", out_dir)
    }
  }

  # Panel B: Four-group comparison (fixed order)
  if (!is.null(age_path)) {
    df_age_fg <- read_summary_wide(age_path)
    fg_p_cols <- c("p_eoCRC_vs_yHC", "p_loCRC_vs_oHC",
                   "p_eoCRC_vs_loCRC", "p_yHC_vs_oHC")
    fg_feats <- get_top_features_wide(df_age_fg, fg_p_cols, opt$top_n)

    if (length(fg_feats) > 0) {
      out_dir_fg <- file.path(opt$out_root, "japan", "boxplot",
                              paste0("virulence_", layer), "four_group")
      dir.create(out_dir_fg, recursive = TRUE, showWarnings = FALSE)

      for (sp in fg_feats) {
        sub <- ab_long %>%
          filter(feature == sp, age_groups %in% FOUR_GRP_LEVELS, !is.na(abundance))
        if (nrow(sub) < 8) next

        comps <- list(
          list(pair = "eoCRC_vs_yHC",   x1 = 1, x2 = 2),
          list(pair = "loCRC_vs_oHC",   x1 = 3, x2 = 4),
          list(pair = "eoCRC_vs_loCRC", x1 = 1, x2 = 3),
          list(pair = "yHC_vs_oHC",     x1 = 2, x2 = 4)
        )
        comps <- lapply(comps, function(z) {
          st <- get_pair_stats(df_age_fg, sp, z$pair)
          z$sym <- symfun(st$p, st$cliff); z
        })

        p <- make_plot(sub, sp,
                       groups    = FOUR_GRP_LEVELS,
                       group_col = "age_groups",
                       pal = pal_four, ylab = ylab, comps = comps)

        out_name <- paste0("boxplot_vir_japan_", layer, "__", sp, "_four_group.pdf")
        ggsave(file.path(out_dir_fg, out_name), p,
               width = opt$width + 1.5, height = opt$height, bg = "white")
      }
      message("  Four-group plots saved → ", out_dir_fg)
    }
  }

  # Panels C & D: Stagewise stratification (uses merged age+stage rankings)
  if (!is.null(age_path) && !is.null(stage_path)) {
    df_age_sw   <- read_summary_wide(age_path)
    df_stage_sw <- read_summary_wide(stage_path)
    df_merged   <- merge_age_stage(df_age_sw, df_stage_sw)

    for (grp_info in list(
      list(
        crc = "eoCRC", hc = "yHC",
        sw_levels = c("eoCRC", "eoCRC_S0", "eoCRC_SI_II", "eoCRC_SIII_IV", "yHC"),
        p_cols    = c("p_eoCRC_vs_yHC", "p_eoCRC_S0_vs_yHC",
                      "p_eoCRC_SI_II_vs_yHC", "p_eoCRC_SIII_IV_vs_yHC"),
        comps_def = list(
          list(pair_src = "age",   pair = "eoCRC_vs_yHC",           x1 = 1, x2 = 5),
          list(pair_src = "stage", pair = "eoCRC_S0_vs_yHC",        x1 = 2, x2 = 5),
          list(pair_src = "stage", pair = "eoCRC_SI_II_vs_yHC",     x1 = 3, x2 = 5),
          list(pair_src = "stage", pair = "eoCRC_SIII_IV_vs_yHC",   x1 = 4, x2 = 5)
        ),
        out_tag = "stagewise_eo"
      ),
      list(
        crc = "loCRC", hc = "oHC",
        sw_levels = c("loCRC", "loCRC_S0", "loCRC_SI_II", "loCRC_SIII_IV", "oHC"),
        p_cols    = c("p_loCRC_vs_oHC", "p_loCRC_S0_vs_oHC",
                      "p_loCRC_SI_II_vs_oHC", "p_loCRC_SIII_IV_vs_oHC"),
        comps_def = list(
          list(pair_src = "age",   pair = "loCRC_vs_oHC",           x1 = 1, x2 = 5),
          list(pair_src = "stage", pair = "loCRC_S0_vs_oHC",        x1 = 2, x2 = 5),
          list(pair_src = "stage", pair = "loCRC_SI_II_vs_oHC",     x1 = 3, x2 = 5),
          list(pair_src = "stage", pair = "loCRC_SIII_IV_vs_oHC",   x1 = 4, x2 = 5)
        ),
        out_tag = "stagewise_lo"
      )
    )) {
      feats <- get_top_features_wide(df_merged, grp_info$p_cols, opt$top_n)
      if (length(feats) == 0) next

      out_dir_sw <- file.path(opt$out_root, "japan", "boxplot",
                              paste0("virulence_", layer), grp_info$out_tag)
      dir.create(out_dir_sw, recursive = TRUE, showWarnings = FALSE)

      # Build stagewise palette (5 groups)
      crc <- grp_info$crc; hc <- grp_info$hc
      pal_sw <- c(
        setNames(safe_pal(pal$four,  crc)                  %||% "#C94C6A", crc),
        setNames(safe_pal(pal$stage, paste0(crc, "_S0"))   %||% "#F4A3B5", paste0(crc, "_S0")),
        setNames(safe_pal(pal$stage, paste0(crc, "_SI_II"))%||% "#E76F8A", paste0(crc, "_SI_II")),
        setNames(safe_pal(pal$stage, paste0(crc, "_SIII_IV"))%||%"#C94C6A",paste0(crc,"_SIII_IV")),
        setNames(safe_pal(pal$four,  hc)                   %||% "#9ECAE1", hc)
      )

      x_labels <- make_stage_x_labels(grp_info$sw_levels)

      for (sp in feats) {
        # Combine all-stage CRC + staged rows + HC
        sub_age <- ab_long %>%
          filter(feature == sp, age_groups %in% c(crc, hc), !is.na(abundance)) %>%
          mutate(stage_plot = age_groups)

        stage_keys <- grp_info$sw_levels[grp_info$sw_levels != crc &
                                           grp_info$sw_levels != hc]
        sub_stage <- ab_long %>%
          filter(feature == sp, stage_clean %in% stage_keys, !is.na(abundance)) %>%
          mutate(stage_plot = stage_clean)

        sub <- bind_rows(sub_age, sub_stage)
        if (nrow(sub) < 10) next

        comps <- lapply(grp_info$comps_def, function(z) {
          src_df <- if (z$pair_src == "age") df_age_sw else df_stage_sw
          st     <- get_pair_stats(src_df, sp, z$pair)
          z$sym  <- symfun(st$p, st$cliff); z
        })

        p <- make_plot(sub, sp,
                       groups    = grp_info$sw_levels,
                       group_col = "stage_plot",
                       pal = pal_sw, ylab = ylab, comps = comps,
                       x_labels = x_labels)

        out_name <- paste0("boxplot_vir_japan_", layer, "__", sp,
                           "_", grp_info$out_tag, ".pdf")
        ggsave(file.path(out_dir_sw, out_name), p,
               width = opt$width + 2, height = opt$height, bg = "white")
      }
      message("  ", grp_info$out_tag, " plots saved → ", out_dir_sw)
    }
  }
}

message("\nAll virulence Japan boxplots finished.")
