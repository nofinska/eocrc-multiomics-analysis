#!/usr/bin/env Rscript
# Four-group abundance plots: EO-CRC, yHC, LO-CRC, oHC
# Violin and boxplot saved as separate PDFs.
# Non-zero values for shapes, all values for jitter.
# Pseudo-log scale for microbiome data; linear for metabolites.
# Significance bars indicate enrichment direction by Cliff's delta.

suppressPackageStartupMessages({
  library(optparse)
  library(here)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(scales)
})

# Parse command-line arguments
# ============================================================
option_list <- list(
  make_option("--mwu_dir", type = "character", default = NA,
              help = "Directory with MWU csv outputs (required)"),
  make_option("--cohort", type = "character", default = "japan",
              help = "japan|china"),
  make_option("--out_root", type = "character", default = "results/figures",
              help = "Root output directory"),
  make_option("--top_n", type = "integer", default = 100,
              help = "Number of top features to plot"),
  make_option("--width", type = "double", default = 6,
              help = "Output PDF width"),
  make_option("--height", type = "double", default = 6,
              help = "Output PDF height")
)

opt <- parse_args(OptionParser(option_list = option_list))
if (is.na(opt$mwu_dir)) stop("Missing --mwu_dir")
opt$cohort <- tolower(opt$cohort)

# Load cohort color palette
# ============================================================
if (opt$cohort == "china") {
  source(here::here("scripts", "utils", "color_palette_china.R"))
} else {
  source(here::here("scripts", "utils", "color_palette_japan.R"))
}

if (!exists("color_palette")) stop("color_palette object not found.")
if (is.null(color_palette$four_group)) stop("color_palette$four_group not found.")
pal_four <- color_palette$four_group

# Helper functions
# ============================================================
stopifnot_dir <- function(path, label) {
  if (!dir.exists(path)) stop(label, " not found: ", path)
}

stopifnot_file <- function(path, label) {
  if (!file.exists(path)) stop(label, " not found: ", path)
}

to_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

symfun <- function(p, cliffs_delta = NA_real_) {
  if (length(p) == 0 || is.na(p) || p >= 0.05) return("")
  
  level <- if (p < 0.001) {
    3
  } else if (p < 0.01) {
    2
  } else {
    1
  }
  
  if (length(cliffs_delta) == 0 || is.na(cliffs_delta)) return("")
  
  if (cliffs_delta > 0) {
    paste(rep("+", level), collapse = "")
  } else if (cliffs_delta < 0) {
    paste(rep("-", level), collapse = "")
  } else {
    ""
  }
}

parse_mwu_universal <- function(path) {
  fn <- basename(path) |> str_remove("\\.csv$")
  m <- str_match(fn, "^mwu_([^_]+)_([^_]+)_([^_]+)_([^_]+)_(.+)$")
  if (any(is.na(m))) return(NULL)
  list(
    dataset = m[2],
    cohort  = m[3],
    rank    = m[4],
    layer   = m[5],
    pair    = m[6],
    base    = fn,
    file    = path
  )
}

resolve_abundance <- function(cohort, dataset, rank) {
  cohort <- tolower(cohort)
  dataset_is_metab_local <- dataset %in% c("metab", "metabolome")
  
  if (dataset == "metag") {
    p_csv <- here::here("data", "processed", cohort, paste0("metag_relab_", rank, "_clean.csv"))
    p_tsv <- here::here("data", "processed", cohort, paste0("metag_relab_", rank, "_clean.tsv"))
    if (file.exists(p_csv)) return(p_csv)
    if (file.exists(p_tsv)) return(p_tsv)
    stop("Cannot find metag abundance: ", p_csv, " or ", p_tsv)
  }
  
  if (dataset == "ko") {
    p <- here::here("data", "raw", paste0("ko_relab_", cohort, ".tsv"))
    if (!file.exists(p)) stop("Missing KO file: ", p)
    return(p)
  }
  
  if (dataset == "virulence") {
    p <- here::here("data", "raw", paste0("virulence_relab_", cohort, ".tsv"))
    if (!file.exists(p)) stop("Missing virulence file: ", p)
    return(p)
  }
  
  if (dataset_is_metab_local) {
    p_tsv <- here::here("data", "raw", paste0("metabolome_", cohort, ".tsv"))
    p_csv <- here::here("data", "raw", paste0("metabolome_", cohort, ".csv"))
    if (file.exists(p_tsv)) return(p_tsv)
    if (file.exists(p_csv)) return(p_csv)
    stop("Missing metabolome file: ", p_tsv, " or ", p_csv)
  }
  
  stop("Unknown dataset: ", dataset)
}

read_wide <- function(path) {
  if (str_detect(path, "\\.csv$")) {
    read_csv(path, show_col_types = FALSE)
  } else {
    read_tsv(path, show_col_types = FALSE)
  }
}

dedup_metab <- function(df) {
  if (!"sample_id" %in% names(df)) stop("metab table must have sample_id")
  num_cols <- setdiff(names(df), "sample_id")
  
  df %>%
    rowwise() %>%
    mutate(
      nonzero = sum(c_across(all_of(num_cols)) != 0, na.rm = TRUE),
      totalsum = sum(c_across(all_of(num_cols)), na.rm = TRUE)
    ) %>%
    ungroup() %>%
    group_by(sample_id) %>%
    slice_max(order_by = nonzero, n = 1, with_ties = TRUE) %>%
    slice_max(order_by = totalsum, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(-nonzero, -totalsum)
}

resolve_metadata <- function(cohort, layer) {
  cohort <- tolower(cohort)
  layer  <- tolower(layer)
  
  if (cohort == "japan" && layer == "subset") {
    p_special <- here::here("data", "processed", "japan", "japan_subset_metag_metab_available.csv")
    if (file.exists(p_special)) return(p_special)
  }
  
  p <- here::here("data", "processed", cohort, paste0(cohort, "_", layer, "_all.csv"))
  if (!file.exists(p)) stop("Missing metadata: ", p)
  return(p)
}

# Microbiome breaks: avoid crowding near zero
make_microbiome_breaks <- function(x) {
  x <- x[is.finite(x) & !is.na(x) & x >= 0]
  if (length(x) == 0) return(c(1e-6, 1e-4, 1e-2, 1))
  
  xmax <- max(x, na.rm = TRUE)
  
  if (xmax <= 1e-5) return(c(1e-8, 1e-6))
  if (xmax <= 1e-3) return(c(1e-6, 1e-4))
  if (xmax <= 1e-1) return(c(1e-6, 1e-4, 1e-2))
  c(1e-6, 1e-4, 1e-2, 1)
}

get_cliff_val <- function(row) {
  cliff_val <- NA_real_
  
  if ("cliffs_delta" %in% names(row)) {
    cliff_val <- suppressWarnings(as.numeric(row$cliffs_delta[1]))
  } else if ("cliff_delta" %in% names(row)) {
    cliff_val <- suppressWarnings(as.numeric(row$cliff_delta[1]))
  } else if ("delta" %in% names(row)) {
    cliff_val <- suppressWarnings(as.numeric(row$delta[1]))
  }
  
  cliff_val
}

make_base_theme <- function() {
  theme_classic(base_size = 17) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "italic", size = 17),
      axis.title = element_text(size = 17),
      axis.text = element_text(size = 16, colour = "black"),
      axis.line = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      aspect.ratio = 1,
      plot.margin = margin(12, 12, 12, 12)
    )
}

add_y_scale <- function(p, dataset_is_metab, abund_vec) {
  if (dataset_is_metab) {
    p + scale_y_continuous(
      expand = expansion(mult = c(0.03, 0.18))
    )
  } else {
    p + scale_y_continuous(
      trans = scales::pseudo_log_trans(base = 10, sigma = 1e-6),
      breaks = make_microbiome_breaks(abund_vec),
      labels = label_scientific(digits = 1),
      expand = expansion(mult = c(0.00, 0.10))
    )
  }
}
add_sig_bars <- function(p, sub_all, comps, sp, dataset_is_metab) {
  ymax <- max(sub_all$abundance, na.rm = TRUE)
  if (!is.finite(ymax) || is.na(ymax) || ymax <= 0) ymax <- 1
  
  if (dataset_is_metab) {
    y_positions <- seq(ymax * 2.5, ymax * 8.0, length.out = length(comps))
    y_text      <- y_positions * 1.08
  } else {
    y_positions <- ymax * c(2.2, 4.5, 9, 20)
    y_text      <- y_positions * 1.08
  }
  
  for (i in seq_along(comps)) {
    mwu <- comps[[i]][[1]]
    x1  <- comps[[i]][[2]]
    x2  <- comps[[i]][[3]]
    
    row <- mwu %>% filter(feature == sp)
    if (nrow(row) == 0) next
    
    cliff_val <- get_cliff_val(row)
    sym <- symfun(row$p_two[1], cliff_val)
    if (sym == "") next
    
    yline <- y_positions[i]
    
    p <- p +
      geom_segment(
        data = data.frame(x = x1, xend = x2, y = yline, yend = yline),
        aes(x = x, xend = xend, y = y, yend = yend),
        inherit.aes = FALSE,
        linewidth = 1.0
      ) +
      geom_text(
        data = data.frame(
          x = mean(c(x1, x2)),
          y = y_text[i],
          label = sym
        ),
        aes(x = x, y = y, label = label),
        inherit.aes = FALSE,
        size = 6,
        vjust = 0
      )
  }
  
  p
}

# Validate input directory
# ============================================================
stopifnot_dir(opt$mwu_dir, "mwu_dir")

# Detect four-group MWU files
# ============================================================
all_files <- list.files(opt$mwu_dir, pattern = "^mwu_.*\\.csv$", full.names = TRUE)
if (length(all_files) == 0) stop("No MWU files found in mwu_dir.")

meta_list <- lapply(all_files, parse_mwu_universal)
meta_list <- meta_list[!sapply(meta_list, is.null)]
if (length(meta_list) == 0) {
  stop("No parsable MWU files found.")
}

four_pairs <- c("eoCRC_vs_yHC", "loCRC_vs_oHC", "eoCRC_vs_loCRC", "yHC_vs_oHC")
four_meta <- meta_list[sapply(meta_list, function(x) x$pair %in% four_pairs)]
if (length(four_meta) == 0) {
  stop("No four-group MWU files detected.")
}

key <- sapply(four_meta, function(x) paste(x$dataset, x$rank, x$layer, sep = "|"))
groups <- split(four_meta, key)

# Process each dataset/rank combination
# ============================================================
for (k in names(groups)) {
  
  grp <- groups[[k]]
  dataset <- grp[[1]]$dataset
  rank    <- grp[[1]]$rank
  layer   <- grp[[1]]$layer
  dataset_is_metab <- dataset %in% c("metab", "metabolome")
  
  message("Processing four-group panel: dataset=", dataset, " rank=", rank, " layer=", layer)
  
  get_file <- function(pair) {
    hit <- grp[sapply(grp, function(x) x$pair == pair)]
    if (length(hit) == 0) return(NULL)
    hit[[1]]$file
  }
  
  f_ey <- get_file("eoCRC_vs_yHC")
  f_lo <- get_file("loCRC_vs_oHC")
  f_el <- get_file("eoCRC_vs_loCRC")
  f_yo <- get_file("yHC_vs_oHC")
  
  if (any(sapply(list(f_ey, f_lo, f_el, f_yo), is.null))) next
  if (!all(file.exists(c(f_ey, f_lo, f_el, f_yo)))) next
  
  mwu_ey <- read_csv(f_ey, show_col_types = FALSE)
  mwu_lo <- read_csv(f_lo, show_col_types = FALSE)
  mwu_el <- read_csv(f_el, show_col_types = FALSE)
  mwu_yo <- read_csv(f_yo, show_col_types = FALSE)
  
  abund_path <- resolve_abundance(opt$cohort, dataset, rank)
  meta_path  <- resolve_metadata(opt$cohort, layer)
  stopifnot_file(abund_path, "abundance")
  stopifnot_file(meta_path, "metadata")
  
  ab   <- read_wide(abund_path)
  meta <- read_csv(meta_path, show_col_types = FALSE)
  
  if (!("sample_id" %in% names(ab))) stop("Abundance must contain sample_id")
  if (!("sample_id" %in% names(meta))) stop("Metadata must contain sample_id")
  if (!("age_groups" %in% names(meta))) stop("Metadata must contain age_groups")
  
  drop_cols <- intersect(names(ab), c("metagenome_run_id", "run_id"))
  if (length(drop_cols) > 0) ab <- ab %>% select(-all_of(drop_cols))
  
  ab$sample_id <- as.character(ab$sample_id)
  meta$sample_id <- as.character(meta$sample_id)
  
  if (dataset_is_metab) ab <- dedup_metab(ab)
  
  overlap <- intersect(ab$sample_id, meta$sample_id)
  ab   <- ab %>% filter(sample_id %in% overlap)
  meta <- meta %>% filter(sample_id %in% overlap)
  
  ab_long <- ab %>%
    pivot_longer(-sample_id, names_to = "feature", values_to = "abundance") %>%
    mutate(abundance = to_numeric(abundance)) %>%
    left_join(meta %>% select(sample_id, age_groups), by = "sample_id") %>%
    filter(!is.na(abundance), is.finite(abundance), abundance >= 0)
  
  all_p <- bind_rows(
    mwu_ey %>% select(feature, p_two),
    mwu_lo %>% select(feature, p_two),
    mwu_el %>% select(feature, p_two),
    mwu_yo %>% select(feature, p_two)
  ) %>%
    group_by(feature) %>%
    summarise(min_p = min(p_two, na.rm = TRUE), .groups = "drop") %>%
    arrange(min_p)
  
  top_feats <- head(all_p$feature, opt$top_n)
  
  folder_name <- if (dataset == "metag") {
    paste(dataset, rank, layer, sep = "_")
  } else {
    paste(dataset, layer, sep = "_")
  }
  
  out_dir_violin <- file.path(opt$out_root, opt$cohort, "violin", folder_name, "four_group_violin_panel")
  out_dir_box    <- file.path(opt$out_root, opt$cohort, "violin", folder_name, "four_group_boxplot_panel")
  
  dir.create(out_dir_violin, recursive = TRUE, showWarnings = FALSE)
  dir.create(out_dir_box, recursive = TRUE, showWarnings = FALSE)
  
  for (sp in top_feats) {
    
    sub_all <- ab_long %>%
      filter(feature == sp) %>%
      filter(age_groups %in% c("eoCRC", "yHC", "loCRC", "oHC")) %>%
      mutate(
        age_groups = factor(age_groups, levels = c("eoCRC", "yHC", "loCRC", "oHC")),
        age_groups_label = factor(
          age_groups,
          levels = c("eoCRC", "yHC", "loCRC", "oHC"),
          labels = c("EO-CRC", "yHC", "LO-CRC", "oHC")
        )
      )
    
    if (nrow(sub_all) < 10) next
    
    sub_nonzero <- sub_all %>% filter(abundance > 0)
    if (nrow(sub_nonzero) == 0) next
    
    sp_clean <- gsub("_", " ", sp)
    
    color_vals <- c(
      "EO-CRC" = unname(pal_four["eoCRC"]),
      "yHC"    = unname(pal_four["yHC"]),
      "LO-CRC" = unname(pal_four["loCRC"]),
      "oHC"    = unname(pal_four["oHC"])
    )
    
    if (any(is.na(color_vals))) {
      color_vals <- setNames(unname(pal_four[1:4]), c("EO-CRC", "yHC", "LO-CRC", "oHC"))
    }
    
    comps <- list(
      list(mwu_ey, 1, 2),
      list(mwu_lo, 3, 4),
      list(mwu_el, 1, 3),
      list(mwu_yo, 2, 4)
    )
    
    # Violin only (non-zero values)
    p_violin <- ggplot() +
      geom_violin(
        data = sub_nonzero,
        aes(x = age_groups_label, y = abundance, colour = age_groups_label),
        trim = TRUE,
        fill = "white",
        linewidth = 0.7,
        alpha = 1,
        na.rm = TRUE
      ) +
      geom_jitter(
        data = sub_all,
        aes(x = age_groups_label, y = abundance, colour = age_groups_label),
        width = 0.12,
        size = 2,
        alpha = 0.75,
        shape = 16
      ) +
      scale_colour_manual(values = color_vals) +
      make_base_theme() +
      labs(
        title = sp_clean,
        x = NULL,
        y = if (dataset_is_metab) "Concentration (nmol/g)" else "Relative abundance"
      )
    
    p_violin <- add_y_scale(p_violin, dataset_is_metab, sub_all$abundance)
    p_violin <- add_sig_bars(p_violin, sub_all, comps, sp, dataset_is_metab)
    
    ggsave(
      filename = file.path(
        out_dir_violin,
        paste0("mwu_", dataset, "_", opt$cohort, "_", rank, "_", layer, "__", sp, ".pdf")
      ),
      plot = p_violin,
      width = opt$width,
      height = opt$height
    )
    
    # Boxplot only (non-zero values)
    p_box <- ggplot() +
      geom_boxplot(
        data = sub_nonzero,
        aes(x = age_groups_label, y = abundance, colour = age_groups_label),
        width = 0.35,
        outlier.shape = NA,
        linewidth = 0.7,
        fill = "white",
        na.rm = TRUE
      ) +
      geom_jitter(
        data = sub_all,
        aes(x = age_groups_label, y = abundance, colour = age_groups_label),
        width = 0.12,
        size = 2,
        alpha = 0.75,
        shape = 16
      ) +
      scale_colour_manual(values = color_vals) +
      make_base_theme() +
      labs(
        title = sp_clean,
        x = NULL,
        y = if (dataset_is_metab) "Concentration (nmol/g)" else "Relative abundance"
      )
    
    p_box <- add_y_scale(p_box, dataset_is_metab, sub_all$abundance)
    p_box <- add_sig_bars(p_box, sub_all, comps, sp, dataset_is_metab)
    
    ggsave(
      filename = file.path(
        out_dir_box,
        paste0("mwu_", dataset, "_", opt$cohort, "_", rank, "_", layer, "__", sp, ".pdf")
      ),
      plot = p_box,
      width = opt$width,
      height = opt$height
    )
  }
  
  message("Done: ", k)
}

message("All finished.")