#!/usr/bin/env Rscript
# Stage-stratified abundance plots: eoCRC/loCRC by stage + healthy controls.
# Violin and boxplot saved as separate PDFs.
# Non-zero values for shapes, all values for jitter.
# Pseudo-log scale for microbiome data; linear for metabolites.
# Matching style of four-group plots.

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
              help = "Currently intended for japan"),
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
pal <- color_palette$four_group

# Helper functions
# ============================================================
stopifnot_dir <- function(path, label) {
  if (!dir.exists(path)) stop(label, " not found: ", path)
}

stopifnot_file <- function(path, label) {
  if (!file.exists(path)) stop(label, " not found: ", path)
}

to_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

symfun <- function(p, delta = NA_real_) {
  if (length(p) == 0 || is.na(p) || p >= 0.05) return("")
  
  level <- if (p < 0.001) {
    3
  } else if (p < 0.01) {
    2
  } else {
    1
  }
  
  if (length(delta) == 0 || is.na(delta)) return("")
  
  if (delta > 0) {
    paste(rep("+", level), collapse = "")
  } else if (delta < 0) {
    paste(rep("-", level), collapse = "")
  } else {
    ""
  }
}

get_cliff_val <- function(df) {
  if ("cliffs_delta" %in% names(df)) {
    return(suppressWarnings(as.numeric(df$cliffs_delta[1])))
  }
  if ("cliff_delta" %in% names(df)) {
    return(suppressWarnings(as.numeric(df$cliff_delta[1])))
  }
  if ("delta" %in% names(df)) {
    return(suppressWarnings(as.numeric(df$delta[1])))
  }
  NA_real_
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

make_microbiome_breaks <- function(x) {
  x <- x[is.finite(x) & !is.na(x) & x >= 0]
  if (length(x) == 0) return(c(1e-6, 1e-4, 1e-2, 1))
  
  xmax <- max(x, na.rm = TRUE)
  
  if (xmax <= 1e-5) return(c(1e-8, 1e-6))
  if (xmax <= 1e-3) return(c(1e-6, 1e-4))
  if (xmax <= 1e-1) return(c(1e-6, 1e-4, 1e-2))
  c(1e-6, 1e-4, 1e-2, 1)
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

# Add significance bars for stage panels (3 comparisons per panel)
add_sig_bars_stage <- function(p, sub_all, mwu_list, feature_name, stage_mode = c("eo", "lo"), dataset_is_metab = FALSE) {
  stage_mode <- match.arg(stage_mode)
  
  ymax <- max(sub_all$abundance, na.rm = TRUE)
  if (!is.finite(ymax) || is.na(ymax) || ymax <= 0) ymax <- 1
  
  if (dataset_is_metab) {
    y_positions <- ymax * c(1.35, 1.80, 2.40)
    y_text      <- y_positions * 1.06
  } else {
    y_positions <- ymax * c(2.2, 4.5, 9.0)
    y_text      <- y_positions * 1.06
  }
  
  if (stage_mode == "eo") {
    x_pairs <- list(c(1, 4), c(2, 4), c(3, 4))
  } else {
    x_pairs <- list(c(1, 4), c(2, 4), c(3, 4))
  }
  
  for (i in seq_along(mwu_list)) {
    mwu <- mwu_list[[i]]
    row <- mwu %>% filter(feature == feature_name)
    if (nrow(row) == 0) next
    
    cliff_val <- get_cliff_val(row)
    sym <- symfun(row$p_two[1], cliff_val)
    if (sym == "") next
    
    x1 <- x_pairs[[i]][1]
    x2 <- x_pairs[[i]][2]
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

# Detect stage-stratified MWU files
# ============================================================
all_files <- list.files(opt$mwu_dir, pattern = "^mwu_.*\\.csv$", full.names = TRUE)
if (length(all_files) == 0) stop("No MWU files found in mwu_dir.")

meta_list <- lapply(all_files, parse_mwu_universal)
meta_list <- meta_list[!sapply(meta_list, is.null)]
if (length(meta_list) == 0) stop("No parsable MWU files found.")

eo_stage_pairs <- c("eoCRC_S0_vs_yHC", "eoCRC_SI_II_vs_yHC", "eoCRC_SIII_IV_vs_yHC")
lo_stage_pairs <- c("loCRC_S0_vs_oHC", "loCRC_SI_II_vs_oHC", "loCRC_SIII_IV_vs_oHC")
stage_pairs <- c(eo_stage_pairs, lo_stage_pairs)

stage_meta <- meta_list[sapply(meta_list, function(x) x$pair %in% stage_pairs)]
if (length(stage_meta) == 0) stop("No stage MWU files detected.")

key <- sapply(stage_meta, function(x) paste(x$dataset, x$rank, x$layer, sep = "|"))
groups <- split(stage_meta, key)

# Process each dataset/rank combination
# ============================================================
for (k in names(groups)) {
  
  grp <- groups[[k]]
  dataset <- grp[[1]]$dataset
  rank    <- grp[[1]]$rank
  layer   <- grp[[1]]$layer
  dataset_is_metab <- dataset %in% c("metab", "metabolome")
  
  message("Processing stage panel: dataset=", dataset, " rank=", rank, " layer=", layer)
  
  get_file <- function(pair) {
    hit <- grp[sapply(grp, function(x) x$pair == pair)]
    if (length(hit) == 0) return(NULL)
    hit[[1]]$file
  }
  
  f_eo_s0    <- get_file("eoCRC_S0_vs_yHC")
  f_eo_si_ii <- get_file("eoCRC_SI_II_vs_yHC")
  f_eo_siii  <- get_file("eoCRC_SIII_IV_vs_yHC")
  f_lo_s0    <- get_file("loCRC_S0_vs_oHC")
  f_lo_si_ii <- get_file("loCRC_SI_II_vs_oHC")
  f_lo_siii  <- get_file("loCRC_SIII_IV_vs_oHC")
  
  needed_files <- list(f_eo_s0, f_eo_si_ii, f_eo_siii, f_lo_s0, f_lo_si_ii, f_lo_siii)
  if (any(sapply(needed_files, is.null))) next
  if (!all(file.exists(unlist(needed_files)))) next
  
  mwu_eo_s0    <- read_csv(f_eo_s0, show_col_types = FALSE)
  mwu_eo_si_ii <- read_csv(f_eo_si_ii, show_col_types = FALSE)
  mwu_eo_siii  <- read_csv(f_eo_siii, show_col_types = FALSE)
  mwu_lo_s0    <- read_csv(f_lo_s0, show_col_types = FALSE)
  mwu_lo_si_ii <- read_csv(f_lo_si_ii, show_col_types = FALSE)
  mwu_lo_siii  <- read_csv(f_lo_siii, show_col_types = FALSE)
  
  abund_path <- resolve_abundance(opt$cohort, dataset, rank)
  meta_path  <- resolve_metadata(opt$cohort, layer)
  stopifnot_file(abund_path, "abundance")
  stopifnot_file(meta_path, "metadata")
  
  ab   <- read_wide(abund_path)
  meta <- read_csv(meta_path, show_col_types = FALSE)
  
  if (!("sample_id" %in% names(ab))) stop("Abundance must contain sample_id")
  if (!("sample_id" %in% names(meta))) stop("Metadata must contain sample_id")
  if (!("age_groups" %in% names(meta))) stop("Metadata must contain age_groups")
  if (!("stage" %in% names(meta))) stop("Metadata must contain stage")
  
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
    left_join(meta, by = "sample_id") %>%
    mutate(
      stage = case_when(
        stage %in% c("Stage_0", "S0") ~ "S0",
        stage %in% c("Stage_I_II", "SI_II") ~ "SI_II",
        stage %in% c("Stage_III_IV", "SIII_IV") ~ "SIII_IV",
        TRUE ~ as.character(stage)
      )
    ) %>%
    filter(!is.na(abundance), is.finite(abundance), abundance >= 0)
  
  all_p <- bind_rows(
    mwu_eo_s0    %>% select(feature, p_two),
    mwu_eo_si_ii %>% select(feature, p_two),
    mwu_eo_siii  %>% select(feature, p_two),
    mwu_lo_s0    %>% select(feature, p_two),
    mwu_lo_si_ii %>% select(feature, p_two),
    mwu_lo_siii  %>% select(feature, p_two)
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
  
  out_dir_eo_violin <- file.path(opt$out_root, opt$cohort, "violin", folder_name, "stage_eo_violin_panel")
  out_dir_lo_violin <- file.path(opt$out_root, opt$cohort, "violin", folder_name, "stage_lo_violin_panel")
  out_dir_eo_box    <- file.path(opt$out_root, opt$cohort, "violin", folder_name, "stage_eo_boxplot_panel")
  out_dir_lo_box    <- file.path(opt$out_root, opt$cohort, "violin", folder_name, "stage_lo_boxplot_panel")
  
  dir.create(out_dir_eo_violin, recursive = TRUE, showWarnings = FALSE)
  dir.create(out_dir_lo_violin, recursive = TRUE, showWarnings = FALSE)
  dir.create(out_dir_eo_box, recursive = TRUE, showWarnings = FALSE)
  dir.create(out_dir_lo_box, recursive = TRUE, showWarnings = FALSE)
  
  for (sp in top_feats) {
    
    sub_all <- ab_long %>% filter(feature == sp)
    if (nrow(sub_all) < 10) next
    
    sp_clean <- gsub("_", " ", sp)
    
    # Early-onset CRC stage panel (vs yHC)
    eo_data <- sub_all %>%
      filter(age_groups %in% c("eoCRC", "yHC")) %>%
      mutate(
        stage2 = case_when(
          age_groups == "yHC" ~ "yHC",
          TRUE ~ stage
        ),
        stage2 = factor(
          stage2,
          levels = c("S0", "SI_II", "SIII_IV", "yHC"),
          labels = c("EO-CRC S0", "EO-CRC SI/II", "EO-CRC SIII/IV", "yHC")
        )
      ) %>%
      filter(!is.na(stage2))
    
    eo_nonzero <- eo_data %>% filter(abundance > 0)
    
    if (nrow(eo_data) > 0 && nrow(eo_nonzero) > 0) {
      eo_cols <- c(
        "EO-CRC S0"     = unname(pal["eoCRC"]),
        "EO-CRC SI/II"  = unname(pal["eoCRC"]),
        "EO-CRC SIII/IV"= unname(pal["eoCRC"]),
        "yHC"           = unname(pal["yHC"])
      )
      
      eo_mwu_list <- list(mwu_eo_s0, mwu_eo_si_ii, mwu_eo_siii)
      
      p_eo_violin <- ggplot() +
        geom_violin(
          data = eo_nonzero,
          aes(x = stage2, y = abundance, colour = stage2),
          trim = TRUE,
          fill = "white",
          linewidth = 0.7,
          alpha = 1,
          na.rm = TRUE
        ) +
        geom_jitter(
          data = eo_data,
          aes(x = stage2, y = abundance, colour = stage2),
          width = 0.12,
          size = 2,
          alpha = 0.75,
          shape = 16
        ) +
        scale_colour_manual(values = eo_cols) +
        make_base_theme() +
        labs(
          title = sp_clean,
          x = NULL,
          y = if (dataset_is_metab) "Concentration (nmol/g)" else "Relative abundance"
        )
      
      p_eo_violin <- add_y_scale(p_eo_violin, dataset_is_metab, eo_data$abundance)
      p_eo_violin <- add_sig_bars_stage(p_eo_violin, eo_data, eo_mwu_list, sp, "eo", dataset_is_metab)
      
      ggsave(
        filename = file.path(
          out_dir_eo_violin,
          paste0("mwu_", dataset, "_", opt$cohort, "_", rank, "_", layer, "__", sp, ".pdf")
        ),
        plot = p_eo_violin,
        width = opt$width,
        height = opt$height
      )
      
      p_eo_box <- ggplot() +
        geom_boxplot(
          data = eo_nonzero,
          aes(x = stage2, y = abundance, colour = stage2),
          width = 0.35,
          outlier.shape = NA,
          linewidth = 0.7,
          fill = "white",
          na.rm = TRUE
        ) +
        geom_jitter(
          data = eo_data,
          aes(x = stage2, y = abundance, colour = stage2),
          width = 0.12,
          size = 2,
          alpha = 0.75,
          shape = 16
        ) +
        scale_colour_manual(values = eo_cols) +
        make_base_theme() +
        labs(
          title = sp_clean,
          x = NULL,
          y = if (dataset_is_metab) "Concentration (nmol/g)" else "Relative abundance"
        )
      
      p_eo_box <- add_y_scale(p_eo_box, dataset_is_metab, eo_data$abundance)
      p_eo_box <- add_sig_bars_stage(p_eo_box, eo_data, eo_mwu_list, sp, "eo", dataset_is_metab)
      
      ggsave(
        filename = file.path(
          out_dir_eo_box,
          paste0("mwu_", dataset, "_", opt$cohort, "_", rank, "_", layer, "__", sp, ".pdf")
        ),
        plot = p_eo_box,
        width = opt$width,
        height = opt$height
      )
    }
    
    # Late-onset CRC stage panel (vs oHC)
    lo_data <- sub_all %>%
      filter(age_groups %in% c("loCRC", "oHC")) %>%
      mutate(
        stage2 = case_when(
          age_groups == "oHC" ~ "oHC",
          TRUE ~ stage
        ),
        stage2 = factor(
          stage2,
          levels = c("S0", "SI_II", "SIII_IV", "oHC"),
          labels = c("LO-CRC S0", "LO-CRC SI/II", "LO-CRC SIII/IV", "oHC")
        )
      ) %>%
      filter(!is.na(stage2))
    
    lo_nonzero <- lo_data %>% filter(abundance > 0)
    
    if (nrow(lo_data) > 0 && nrow(lo_nonzero) > 0) {
      lo_cols <- c(
        "LO-CRC S0"      = unname(pal["loCRC"]),
        "LO-CRC SI/II"   = unname(pal["loCRC"]),
        "LO-CRC SIII/IV" = unname(pal["loCRC"]),
        "oHC"            = unname(pal["oHC"])
      )
      
      lo_mwu_list <- list(mwu_lo_s0, mwu_lo_si_ii, mwu_lo_siii)
      
      p_lo_violin <- ggplot() +
        geom_violin(
          data = lo_nonzero,
          aes(x = stage2, y = abundance, colour = stage2),
          trim = TRUE,
          fill = "white",
          linewidth = 0.7,
          alpha = 1,
          na.rm = TRUE
        ) +
        geom_jitter(
          data = lo_data,
          aes(x = stage2, y = abundance, colour = stage2),
          width = 0.12,
          size = 2,
          alpha = 0.75,
          shape = 16
        ) +
        scale_colour_manual(values = lo_cols) +
        make_base_theme() +
        labs(
          title = sp_clean,
          x = NULL,
          y = if (dataset_is_metab) "Concentration (nmol/g)" else "Relative abundance"
        )
      
      p_lo_violin <- add_y_scale(p_lo_violin, dataset_is_metab, lo_data$abundance)
      p_lo_violin <- add_sig_bars_stage(p_lo_violin, lo_data, lo_mwu_list, sp, "lo", dataset_is_metab)
      
      ggsave(
        filename = file.path(
          out_dir_lo_violin,
          paste0("mwu_", dataset, "_", opt$cohort, "_", rank, "_", layer, "__", sp, ".pdf")
        ),
        plot = p_lo_violin,
        width = opt$width,
        height = opt$height
      )
      
      p_lo_box <- ggplot() +
        geom_boxplot(
          data = lo_nonzero,
          aes(x = stage2, y = abundance, colour = stage2),
          width = 0.35,
          outlier.shape = NA,
          linewidth = 0.7,
          fill = "white",
          na.rm = TRUE
        ) +
        geom_jitter(
          data = lo_data,
          aes(x = stage2, y = abundance, colour = stage2),
          width = 0.12,
          size = 2,
          alpha = 0.75,
          shape = 16
        ) +
        scale_colour_manual(values = lo_cols) +
        make_base_theme() +
        labs(
          title = sp_clean,
          x = NULL,
          y = if (dataset_is_metab) "Concentration (nmol/g)" else "Relative abundance"
        )
      
      p_lo_box <- add_y_scale(p_lo_box, dataset_is_metab, lo_data$abundance)
      p_lo_box <- add_sig_bars_stage(p_lo_box, lo_data, lo_mwu_list, sp, "lo", dataset_is_metab)
      
      ggsave(
        filename = file.path(
          out_dir_lo_box,
          paste0("mwu_", dataset, "_", opt$cohort, "_", rank, "_", layer, "__", sp, ".pdf")
        ),
        plot = p_lo_box,
        width = opt$width,
        height = opt$height
      )
    }
  }
  
  message("Done: ", k)
}

message("All finished.")