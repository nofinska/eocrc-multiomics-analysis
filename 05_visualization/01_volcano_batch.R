#!/usr/bin/env Rscript
# Batch volcano plots (Cliff's delta vs p-value)
# from summary tables across cohorts and datasets.
# Outputs both raw p-value and FDR-based plots.
# Two-sided, enriched-only, or depleted-only modes.

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(ggrepel)
})

# Parse command-line arguments
# ============================================================
option_list <- list(
  make_option("--dataset",      type = "character", default = "metag",
              help = "Dataset: metag | ko | metab | virulence [default: metag]"),
  make_option("--rank",         type = "character", default = "species",
              help = "Taxonomic rank / feature label [default: species]"),
  make_option("--cohort",       type = "character", default = "japan",
              help = "japan | china | all [default: japan]"),
  make_option("--layer",        type = "character", default = NA_character_,
              help = "unmatched | matched | subset (required unless --run_all)"),
  make_option("--test_type",    type = "character", default = "two_sided",
              help = "two_sided | onesided_greater | onesided_less [default: two_sided]"),
  make_option("--category",     type = "character", default = "all",
              help = "age | stage | all [default: all]"),
  make_option("--run_all",      action = "store_true", default = FALSE,
              help = "Run all cohort/layer combinations"),
  make_option("--input_root",   type = "character",
              default = "results/03_statistics",
              help = "Root dir containing cohort/02_summary/... subdirs"),
  make_option("--out_root",     type = "character",
              default = "results/03_statistics/02_visualization",
              help = "Root output directory for volcano plots"),
  make_option("--project_root", type = "character", default = NA_character_,
              help = "Absolute path to project root (sets working dir)"),
  make_option("--raw_p",        type = "double",    default = 0.05,
              help = "Raw p-value significance threshold [default: 0.05]"),
  make_option("--fdr",          type = "double",    default = 0.10,
              help = "FDR significance threshold [default: 0.10]"),
  make_option("--top_n",        type = "integer",   default = 10,
              help = "Labels per side (positive/negative effect separately) [default: 10]"),
  make_option("--label_size",   type = "double",    default = 4.5,
              help = "ggrepel label size [default: 4.5]"),
  make_option("--dpi",          type = "integer",   default = 600,
              help = "PNG DPI [default: 600]")
)

opt <- parse_args(OptionParser(option_list = option_list))
opt$cohort    <- tolower(opt$cohort)
opt$test_type <- tolower(opt$test_type)
opt$category  <- tolower(opt$category)

# ---- Validation ----
valid_test_types <- c("two_sided", "onesided_greater", "onesided_less")
valid_cohorts    <- c("all", "japan", "china")
valid_categories <- c("all", "age", "stage")

if (!opt$test_type %in% valid_test_types)
  stop("--test_type must be one of: ", paste(valid_test_types, collapse = ", "))
if (!opt$cohort %in% valid_cohorts)
  stop("--cohort must be one of: ", paste(valid_cohorts, collapse = ", "))
if (!opt$category %in% valid_categories)
  stop("--category must be one of: ", paste(valid_categories, collapse = ", "))
if (!opt$run_all && is.na(opt$layer))
  stop("--layer is required when not using --run_all")

# ---- Set working directory ----
if (!is.na(opt$project_root) && nzchar(opt$project_root)) {
  if (!dir.exists(opt$project_root))
    stop("--project_root does not exist: ", opt$project_root)
  setwd(opt$project_root)
  message("Working directory set to: ", opt$project_root)
}

if (!dir.exists(opt$input_root))
  stop("--input_root does not exist: ", opt$input_root)

`%||%` <- function(a, b) if (!is.null(a)) a else b

# Build cohort/layer job table
# ============================================================
if (opt$run_all) {
  jobs <- tibble::tribble(
    ~cohort,  ~layer,
    "japan",  "unmatched",
    "japan",  "matched",
    "japan",  "subset",
    "china",  "unmatched"
  )
  if (opt$cohort != "all")
    jobs <- dplyr::filter(jobs, cohort == opt$cohort)
} else {
  jobs <- tibble::tibble(
    cohort = opt$cohort,
    layer  = opt$layer
  )
  if (opt$cohort == "all")
    stop("--cohort all requires --run_all")
}

# Color palette helpers
# ============================================================
get_palette <- function(cohort) {
  if (cohort == "china") {
    source("scripts/utils/color_palette_china.R", local = TRUE)
  } else {
    source("scripts/utils/color_palette_japan.R", local = TRUE)
  }
  color_palette
}

extract_stage_suffix <- function(x) str_remove(x, "^(eoCRC|loCRC)_")

get_stage_color <- function(label, pal_stage) {
  col <- pal_stage[[label]] %||% NA_character_
  if (!is.na(col)) return(col)
  col <- pal_stage[[extract_stage_suffix(label)]] %||% NA_character_
  if (!is.na(col)) return(col)
  "#D7301F"
}

get_pair_colors <- function(g1, g2, pair_type, color_palette) {
  pal_four  <- color_palette$four_group %||% list()
  pal_stage <- color_palette$stage      %||% list()
  if (pair_type == "stage") {
    return(c(
      g1 = get_stage_color(g1, pal_stage),
      g2 = pal_four[[g2]] %||% "grey40",
      ns = "grey80"
    ))
  }
  c(
    g1 = pal_four[[g1]] %||% "#D7301F",
    g2 = pal_four[[g2]] %||% "#08519C",
    ns = "grey80"
  )
}

# Parse summary filename to extract metadata
# Pattern: summary_{test_type}_{category}_{dataset}_{cohort}_{rank}_{layer}.csv
# ============================================================
parse_summary_filename <- function(path) {
  fn <- sub("\\.csv$", "", basename(path))
  
  # test_type may contain underscores (two_sided, onesided_greater, onesided_less)
  # category: age | stage
  # Split on known test_type prefixes
  m <- str_match(
    fn,
    "^summary_(two_sided|onesided_greater|onesided_less)_(age|stage)_([^_]+)_([^_]+)_([^_]+)_([^_]+)$"
  )
  if (any(is.na(m))) {
    message("  [skip] Cannot parse summary filename: ", basename(path))
    return(NULL)
  }
  
  list(
    test_type = m[2],
    category  = m[3],
    dataset   = m[4],
    cohort    = m[5],
    rank      = m[6],
    layer     = m[7],
    base      = fn
  )
}

# Parse comparison pair label (e.g., eoCRC_vs_yHC)
# Extract group identities and test type
# ============================================================
parse_pair <- function(pair) {
  # four-group: eoCRC_vs_yHC, loCRC_vs_oHC, yHC_vs_oHC, eoCRC_vs_loCRC
  m_four <- str_match(pair, "^(eoCRC|loCRC|yHC|oHC)_vs_(eoCRC|loCRC|yHC|oHC)$")
  if (!any(is.na(m_four)))
    return(list(g1 = m_four[2], g2 = m_four[3], type = "four"))
  
  # stage: eoCRC_S0_vs_yHC, loCRC_SIII_IV_vs_oHC, etc.
  m_stage <- str_match(
    pair,
    "^((eoCRC|loCRC)_(S0|SI_II|SIII_IV))_vs_(yHC|oHC)$"
  )
  if (!any(is.na(m_stage)))
    return(list(
      g1        = m_stage[2],
      g2        = m_stage[5],
      type      = "stage",
      crc_group = m_stage[3],
      stage     = m_stage[4]
    ))
  
  list(g1 = NULL, g2 = NULL, type = NULL)
}

# Extract one comparison pair from wide summary table
# Returns long format: feature, effect (Cliff's delta), p-values, FDR
# ============================================================
extract_pair_df <- function(summary_df, pair, has_fdr = TRUE) {
  p_col     <- paste0("p_",     pair)
  cliff_col <- paste0("cliff_", pair)
  fdr_col   <- paste0("fdr_",   pair)
  
  needed <- c("feature", p_col, cliff_col)
  if (has_fdr) needed <- c(needed, fdr_col)
  
  missing <- setdiff(needed, names(summary_df))
  if (length(missing) > 0) {
    message("    [skip pair] Missing columns for '", pair, "': ",
            paste(missing, collapse = ", "))
    return(NULL)
  }
  
  out <- summary_df %>%
    select(all_of(needed)) %>%
    rename(
      effect  = all_of(cliff_col),
      p_two   = all_of(p_col)
    )
  
  if (has_fdr) {
    out <- out %>% rename(fdr_two = all_of(fdr_col))
  } else {
    # volcano fdr mode will be unavailable — fill with NA so it gracefully skips
    out$fdr_two <- NA_real_
  }
  
  out %>%
    mutate(
      effect  = suppressWarnings(as.numeric(effect)),
      p_two   = suppressWarnings(as.numeric(p_two)),
      fdr_two = suppressWarnings(as.numeric(fdr_two))
    ) %>%
    filter(!is.na(feature), !is.na(effect), !is.na(p_two))
}

# Find all p-value columns to detect available comparisons
# ============================================================
get_pairs_from_df <- function(summary_df) {
  pcols <- grep("^p_", names(summary_df), value = TRUE)
  sub("^p_", "", pcols)
}

# Format feature labels and select top significant features
# ============================================================
format_feature_labels <- function(df, dataset, rank) {
  df$label_plot <- df$feature
  font_face <- "plain"
  if (dataset == "metag" && rank %in% c("genus", "species"))
    font_face <- "italic"
  if (dataset == "metag" && rank == "species")
    df$label_plot <- gsub("_", " ", df$label_plot)
  if (dataset %in% c("metab", "metabolome"))
    df$label_plot <- sub("^[^_]*_", "", df$label_plot)
  list(df = df, font_face = font_face)
}

pick_top_hits <- function(df, mode, top_n = 10) {
  stat_col <- if (mode == "raw") "p_two" else "fdr_two"
  
  sig_df <- df %>%
    filter(class != "NS") %>%
    arrange(.data[[stat_col]], desc(abs(effect)))
  
  if (nrow(sig_df) == 0) {
    fallback_pos <- df %>% filter(effect > 0) %>%
      arrange(.data[[stat_col]], desc(abs(effect))) %>% slice_head(n = top_n)
    fallback_neg <- df %>% filter(effect < 0) %>%
      arrange(.data[[stat_col]], desc(abs(effect))) %>% slice_head(n = top_n)
    return(bind_rows(fallback_pos, fallback_neg) %>% distinct(feature, .keep_all = TRUE))
  }
  
  pos_hits <- sig_df %>% filter(effect > 0) %>%
    arrange(.data[[stat_col]], desc(abs(effect))) %>% slice_head(n = top_n)
  neg_hits <- sig_df %>% filter(effect < 0) %>%
    arrange(.data[[stat_col]], desc(abs(effect))) %>% slice_head(n = top_n)
  
  top_hits <- bind_rows(pos_hits, neg_hits) %>% distinct(feature, .keep_all = TRUE)
  
  if (nrow(pos_hits) < top_n) {
    pos_fill <- df %>%
      filter(effect > 0, !(feature %in% top_hits$feature)) %>%
      arrange(.data[[stat_col]], desc(abs(effect))) %>%
      slice_head(n = top_n - nrow(pos_hits))
    top_hits <- bind_rows(top_hits, pos_fill) %>% distinct(feature, .keep_all = TRUE)
  }
  if (nrow(neg_hits) < top_n) {
    neg_fill <- df %>%
      filter(effect < 0, !(feature %in% top_hits$feature)) %>%
      arrange(.data[[stat_col]], desc(abs(effect))) %>%
      slice_head(n = top_n - nrow(neg_hits))
    top_hits <- bind_rows(top_hits, neg_fill) %>% distinct(feature, .keep_all = TRUE)
  }
  top_hits
}

# Build volcano plot ggplot object
# ============================================================
make_volcano <- function(df, title, mode, g1, g2, cols, dataset, rank, opt) {
  if (mode == "raw") {
    threshold <- opt$raw_p
    df$y      <- -log10(pmax(df$p_two,   1e-300))
    sig_flag  <- df$p_two   < threshold
    ylab      <- "-log10(p-value)"
  } else {
    threshold <- opt$fdr
    df$y      <- -log10(pmax(df$fdr_two, 1e-300))
    sig_flag  <- df$fdr_two < threshold
    ylab      <- "-log10(FDR)"
  }
  
  df$class <- "NS"
  df$class[sig_flag & df$effect > 0] <- paste0("Enriched in ", g1)
  df$class[sig_flag & df$effect < 0] <- paste0("Enriched in ", g2)
  
  color_values <- setNames(
    c(cols["g1"], cols["g2"], cols["ns"]),
    c(paste0("Enriched in ", g1), paste0("Enriched in ", g2), "NS")
  )
  
  top_hits <- pick_top_hits(df, mode = mode, top_n = opt$top_n)
  lab_info <- format_feature_labels(top_hits, dataset, rank)
  top_hits  <- lab_info$df
  font_face <- lab_info$font_face
  
  x_pad <- max(0.05, 0.12 * max(abs(df$effect), na.rm = TRUE))
  y_pad <- max(0.5,  0.08 * max(df$y,           na.rm = TRUE))
  x_rng <- range(df$effect, na.rm = TRUE)
  y_rng <- range(df$y,      na.rm = TRUE)
  
  p <- ggplot(df, aes(x = effect, y = y)) +
    geom_point(aes(color = class), alpha = 0.75, size = 2) +
    geom_vline(xintercept = 0,             linetype = "dotted") +
    geom_hline(yintercept = -log10(threshold), linetype = "dashed") +
    scale_color_manual(values = color_values) +
    coord_cartesian(
      xlim = c(x_rng[1] - x_pad, x_rng[2] + x_pad),
      ylim = c(0, y_rng[2] + y_pad),
      clip = "off"
    ) +
    theme_classic(base_size = 14) +
    labs(title = title, x = "Cliff's delta", y = ylab) +
    theme(
      legend.title = element_blank(),
      plot.title   = element_text(face = "bold"),
      plot.margin  = margin(10, 40, 10, 40)
    )
  
  p + geom_text_repel(
    data             = top_hits,
    aes(x = effect, y = y, label = label_plot),
    size             = opt$label_size,
    fontface         = font_face,
    max.overlaps     = Inf,
    box.padding      = 0.45,
    point.padding    = 0.25,
    min.segment.length = 0,
    force            = 2,
    force_pull       = 1,
    seed             = 1,
    segment.color    = "black",
    segment.size     = 0.35,
    segment.alpha    = 0.85,
    segment.curvature = 0,
    segment.ncp      = 1,
    segment.angle    = 90
  )
}

# Save one pair as volcano PDF and PNG files
# Creates both raw p-value and FDR versions if available
# ============================================================
save_volcano_pair <- function(pair_df, pair, meta, color_palette, opt) {
  pair_info <- parse_pair(pair)
  if (is.null(pair_info$g1)) {
    message("    [skip] Cannot parse pair: ", pair)
    return(invisible(NULL))
  }
  
  cols <- get_pair_colors(pair_info$g1, pair_info$g2, pair_info$type, color_palette)
  
  folder_name <- if (meta$dataset == "metag") {
    paste(meta$dataset, meta$rank, meta$layer, sep = "_")
  } else {
    paste(meta$dataset, meta$layer, sep = "_")
  }
  
  out_dir <- file.path(opt$out_root, meta$cohort, "volcano", folder_name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # file stem: {summary_base}_{pair}
  # e.g. summary_two_sided_age_metag_japan_species_matched_eoCRC_vs_yHC
  file_stem  <- paste0(meta$base, "_", pair)
  plot_title <- paste(meta$cohort, meta$dataset, pair, sep = " | ")
  
  # ---- raw p ----
  p_raw <- make_volcano(
    df      = pair_df,
    title   = paste0(plot_title, " (raw p)"),
    mode    = "raw",
    g1      = pair_info$g1,
    g2      = pair_info$g2,
    cols    = cols,
    dataset = meta$dataset,
    rank    = meta$rank,
    opt     = opt
  )
  ggsave(file.path(out_dir, paste0(file_stem, "_raw.png")),
         p_raw, width = 7, height = 6, dpi = opt$dpi)
  ggsave(file.path(out_dir, paste0(file_stem, "_raw.pdf")),
         p_raw, width = 7, height = 6)
  
  # ---- FDR ----
  has_fdr <- !all(is.na(pair_df$fdr_two))
  if (has_fdr) {
    p_fdr <- make_volcano(
      df      = pair_df,
      title   = paste0(plot_title, " (FDR)"),
      mode    = "fdr",
      g1      = pair_info$g1,
      g2      = pair_info$g2,
      cols    = cols,
      dataset = meta$dataset,
      rank    = meta$rank,
      opt     = opt
    )
    ggsave(file.path(out_dir, paste0(file_stem, "_fdr.png")),
           p_fdr, width = 7, height = 6, dpi = opt$dpi)
    ggsave(file.path(out_dir, paste0(file_stem, "_fdr.pdf")),
           p_fdr, width = 7, height = 6)
  } else {
    message("    [skip fdr plot] No fdr columns for pair: ", pair)
  }
  
  message("    Saved: ", file_stem, " → ", out_dir)
  invisible(out_dir)
}

# Process all jobs: read summaries, extract pairs, save plots
# ============================================================
for (job_i in seq_len(nrow(jobs))) {
  cohort <- jobs$cohort[job_i]
  layer  <- jobs$layer[job_i]
  
  # categories to process
  categories <- if (opt$category == "all") {
    if (cohort == "china") "age" else c("age", "stage")
  } else {
    opt$category
  }
  
  for (category in categories) {
    # Construct expected summary file path
    fname <- paste0(
      "summary_", opt$test_type, "_", category, "_",
      opt$dataset, "_", cohort, "_", opt$rank, "_", layer, ".csv"
    )
    fpath <- file.path(opt$input_root, cohort, "02_summary",
                       opt$dataset, opt$rank, layer, fname)
    
    if (!file.exists(fpath)) {
      message("[skip] File not found: ", fpath)
      next
    }
    
    message("\nReading: ", fname)
    
    # Parse metadata from filename
    meta <- parse_summary_filename(fpath)
    if (is.null(meta)) next
    
    # Load summary table
    summary_df <- tryCatch(
      read_csv(fpath, show_col_types = FALSE),
      error = function(e) {
        message("  [error] Cannot read: ", fname, " — ", e$message)
        NULL
      }
    )
    if (is.null(summary_df) || nrow(summary_df) == 0) next
    
    # Detect all pairs from column names
    pairs <- get_pairs_from_df(summary_df)
    if (length(pairs) == 0) {
      message("  [skip] No p_ columns found in: ", fname)
      next
    }
    
    # Check whether FDR columns are present
    has_fdr <- any(grepl("^fdr_", names(summary_df)))
    
    # Load palette once per cohort
    color_palette <- tryCatch(
      get_palette(cohort),
      error = function(e) {
        message("  [warn] Could not load palette for ", cohort,
                " — using fallback colours")
        list(
          four_group = list(eoCRC = "#D7301F", loCRC = "#08519C",
                            yHC  = "#74C476", oHC   = "#9ECAE1"),
          stage      = list(S0 = "#FEE08B", SI_II = "#FC8D59", SIII_IV = "#D73027")
        )
      }
    )
    
    message("  Pairs found: ", paste(pairs, collapse = ", "))
    
    # Generate one volcano per pair
    for (pair in pairs) {
      message("  Processing pair: ", pair)
      pair_df <- extract_pair_df(summary_df, pair, has_fdr = has_fdr)
      if (is.null(pair_df) || nrow(pair_df) == 0) {
        message("    [skip] Empty df for pair: ", pair)
        next
      }
      
      save_volcano_pair(pair_df, pair, meta, color_palette, opt)
    }
  }
}

message("\nDone. Volcano plots saved to: ", opt$out_root)