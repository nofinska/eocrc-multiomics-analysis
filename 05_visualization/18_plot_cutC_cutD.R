#!/usr/bin/env Rscript
# Generate boxplots for cutC and cutD KO features
# Selectively reads target columns from abundance TSV for efficiency

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
})

option_list <- list(
  make_option("--project_root", type = "character", default = NA_character_),
  make_option("--out_dir",      type = "character", default = "results/cutC_cutD_plots"),
  make_option("--age_summary",  type = "character",
              default = "results/03_statistics/japan/02_summary/ko/ko/matched/summary_two_sided_age_ko_japan_ko_matched.xlsx"),
  make_option("--stage_summary",type = "character",
              default = "results/03_statistics/japan/02_summary/ko/ko/matched/summary_two_sided_stage_ko_japan_ko_matched.xlsx"),
  make_option("--abundance",    type = "character", default = "data/raw/ko_relab_japan.tsv"),
  make_option("--metadata",     type = "character", default = "data/processed/japan/japan_matched_all.csv"),
  make_option("--width",        type = "double",    default = 4),
  make_option("--height",       type = "double",    default = 6)
)
opt <- parse_args(OptionParser(option_list = option_list))

if (!is.na(opt$project_root) && nzchar(opt$project_root)) {
  setwd(opt$project_root)
  message("Working directory: ", opt$project_root)
}

# Define target features and color palettes
TARGET_FEATURES <- c(
  "ko.K20037_cutD.choline.trimethylamine.lyase.activating.enzyme.EC.1.97.1",
  "ko.K20038_cutC.choline.trimethylamine.lyase.EC.4.3.99.4"
)
FEATURE_LABELS <- c(
  "ko.K20037_cutD.choline.trimethylamine.lyase.activating.enzyme.EC.1.97.1" = "cutD",
  "ko.K20038_cutC.choline.trimethylamine.lyase.EC.4.3.99.4"                 = "cutC"
)
FOUR_GRP_LEVELS <- c("eoCRC", "yHC", "loCRC", "oHC")

PAL_FOUR <- c(eoCRC="#C94C6A", yHC="#9ECAE1", loCRC="#6A51A3", oHC="#08519C")
PAL_STAGE_EO <- c(eoCRC="#C94C6A", eoCRC_S0="#F4A3B5", eoCRC_SI_II="#E76F8A",
                  eoCRC_SIII_IV="#C94C6A", yHC="#9ECAE1")
PAL_STAGE_LO <- c(loCRC="#6A51A3", loCRC_S0="#B39DDB", loCRC_SI_II="#9575CD",
                  loCRC_SIII_IV="#6A51A3", oHC="#08519C")

# Helper functions
to_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))
`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0 && !is.na(a[1])) a else b

read_wide <- function(path) {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) read_xlsx(path)
  else read_csv(path, show_col_types = FALSE)
}

symfun <- function(p, cliff) {
  if (is.na(p) || p >= 0.05 || is.na(cliff)) return("")
  level <- if (p < 0.001) 3 else if (p < 0.01) 2 else 1
  paste(rep(if (cliff > 0) "+" else "-", level), collapse = "")
}

get_pair_stats <- function(df, feat, pair) {
  pcol <- paste0("p_", pair); ccol <- paste0("cliff_", pair)
  row  <- df %>% filter(feature == feat)
  if (nrow(row) == 0) return(list(p = NA_real_, cliff = NA_real_))
  list(
    p     = if (pcol %in% names(row)) row[[pcol]][1] else NA_real_,
    cliff = if (ccol %in% names(row)) row[[ccol]][1] else NA_real_
  )
}

clean_stage_label <- function(x) {
  ifelse(x %in% c("eoCRC", "loCRC"), paste0(x, "(all)"),
         gsub("_", "/", sub("^(eo|lo)CRC_", "", x)))
}

theme_boxplot <- function(base_size = 14) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      plot.title       = element_text(size=25, hjust=0.5, face="bold.italic", margin=margin(b=18)),
      axis.title.y     = element_text(size=23, face="bold", angle=90, vjust=0.5, margin=margin(r=10)),
      axis.title.x     = element_text(size=23, face="bold"),
      axis.text.x      = element_text(size=21, colour="black", angle=0, hjust=0.5),
      axis.text.y      = element_text(size=21, colour="black"),
      panel.grid       = element_blank(),
      panel.background = element_rect(fill="white", colour="black", linewidth=0.8),
      plot.background  = element_rect(fill="white", colour=NA),
      legend.position  = "none",
      plot.margin      = margin(40,20,20,20)
    )
}

build_boxplot <- function(sub, group_col, levels_vec, pal, ylab, feature_label, x_labels=NULL) {
  pos    <- sub$abundance[is.finite(sub$abundance) & sub$abundance > 0]
  pseudo <- if (length(pos) > 0) min(pos)/2 else 1e-6
  sub <- sub %>%
    mutate(grp_f      = factor(.data[[group_col]], levels=levels_vec),
           is_nonzero = is.finite(abundance) & abundance > 0,
           plot_value = ifelse(is_nonzero, abundance, pseudo)) %>%
    filter(!is.na(grp_f), is.finite(plot_value))
  sub_nz <- filter(sub, is_nonzero)
  sub_z  <- filter(sub, !is_nonzero)
  if (is.null(x_labels)) x_labels <- setNames(levels_vec, levels_vec)

  p <- ggplot() +
    geom_boxplot(data=sub_nz, aes(x=grp_f, y=plot_value, colour=grp_f),
                 fill="white", width=0.55, linewidth=0.9, outlier.shape=NA) +
    geom_jitter(data=sub_nz, aes(x=grp_f, y=plot_value, colour=grp_f),
                width=0.20, size=2.5, alpha=0.85, shape=16) +
    { if (nrow(sub_z)>0)
        geom_jitter(data=sub_z, aes(x=grp_f, y=plot_value, colour=grp_f),
                    width=0.25, height=0, size=2.0, alpha=0.65, shape=16)
      else list() } +
    scale_y_continuous(trans="log10") +
    scale_colour_manual(values=pal) +
    scale_x_discrete(labels=x_labels, drop=FALSE) +
    theme_boxplot() +
    labs(title=feature_label, x=NULL, y=ylab)

  list(p=p, sub_nz=sub_nz)
}

add_sig_bars <- function(p, sub_nz, comps) {
  active <- Filter(function(z) nzchar(z$sym %||% ""), comps)
  if (length(active)==0) return(p)
  global_max <- max(sub_nz$plot_value, na.rm=TRUE)
  if (!is.finite(global_max) || global_max<=0) return(p)
  step <- global_max * 0.30
  for (i in seq_along(active)) {
    cmp <- active[[i]]
    y_bar <- global_max + step*i; y_txt <- y_bar*1.10
    p <- p +
      annotate("segment", x=cmp$x1, xend=cmp$x2, y=y_bar, yend=y_bar, linewidth=0.9, colour="black") +
      annotate("segment", x=cmp$x1, xend=cmp$x1, y=y_bar*0.95, yend=y_bar, linewidth=0.9, colour="black") +
      annotate("segment", x=cmp$x2, xend=cmp$x2, y=y_bar*0.95, yend=y_bar, linewidth=0.9, colour="black") +
      annotate("text", x=mean(c(cmp$x1,cmp$x2)), y=y_txt,
               label=cmp$sym, size=9, fontface="bold", colour="black")
  }
  p
}

make_plot <- function(sub, feature_label, groups, group_col, pal, ylab, comps, x_labels=NULL) {
  res <- build_boxplot(sub, group_col, groups, pal, ylab, feature_label, x_labels)
  add_sig_bars(res$p, res$sub_nz, comps)
}

# Load summary statistics files
message("Loading summaries...")
df_age   <- read_wide(opt$age_summary)   %>% mutate(feature=as.character(feature))
df_stage <- read_wide(opt$stage_summary) %>% mutate(feature=as.character(feature))

# Load abundance data (read header first, then target columns only)
message("Loading abundance (selective columns)...")
header_line <- readLines(opt$abundance, n=1)
all_cols    <- strsplit(header_line, "\t")[[1]]
keep_idx    <- which(all_cols %in% c("sample_id", TARGET_FEATURES))
found_feats <- intersect(TARGET_FEATURES, all_cols)
message("  Features found: ", paste(FEATURE_LABELS[found_feats], collapse=", "))
if (length(found_feats) == 0) stop("No target features found in abundance file.")

col_classes <- rep("NULL", length(all_cols))
col_classes[keep_idx] <- NA  # NA = read with default type
ab <- read.table(opt$abundance, sep="\t", header=TRUE, stringsAsFactors=FALSE,
                 check.names=FALSE, colClasses=col_classes) %>%
  as_tibble() %>%
  mutate(sample_id=as.character(sample_id))

# Load and prepare metadata
message("Loading metadata...")
meta <- read_csv(opt$metadata, show_col_types=FALSE) %>%
  mutate(sample_id = as.character(sample_id)) %>%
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
      age_groups == "eoCRC" & !is.na(stage_raw) & stage_raw != "Normal" ~ paste0("eoCRC_", stage_raw),
      age_groups == "loCRC" & !is.na(stage_raw) & stage_raw != "Normal" ~ paste0("loCRC_", stage_raw),
      age_groups == "yHC" ~ "yHC",
      age_groups == "oHC" ~ "oHC",
      TRUE ~ NA_character_
    )
  )

overlap <- intersect(ab$sample_id, meta$sample_id)
message("Overlapping samples: ", length(overlap))

target_cols <- intersect(found_feats, names(ab))
ab_long <- ab %>%
  filter(sample_id %in% overlap) %>%
  select(sample_id, all_of(target_cols)) %>%
  pivot_longer(-sample_id, names_to = "feature", values_to = "abundance") %>%
  mutate(abundance = to_numeric(abundance)) %>%
  left_join(meta %>% filter(sample_id %in% overlap) %>%
              select(sample_id, age_groups, stage_clean),
            by = "sample_id")

ylab <- "Log10 Relative Abundance"
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

# Generate plots for each target feature
for (feat in TARGET_FEATURES) {
  if (!feat %in% target_cols) { message("Skipping (not in data): ", feat); next }
  label <- FEATURE_LABELS[[feat]] %||% feat
  message("\nPlotting: ", label)

  # Panel B: Four-group comparison
  sub_fg <- ab_long %>%
    filter(feature == feat, age_groups %in% FOUR_GRP_LEVELS, !is.na(abundance))

  if (nrow(sub_fg) >= 8) {
    comps_fg <- lapply(list(
      list(pair="eoCRC_vs_yHC",   x1=1, x2=2),
      list(pair="loCRC_vs_oHC",   x1=3, x2=4),
      list(pair="eoCRC_vs_loCRC", x1=1, x2=3),
      list(pair="yHC_vs_oHC",     x1=2, x2=4)
    ), function(z) {
      st <- get_pair_stats(df_age, feat, z$pair)
      z$sym <- symfun(st$p, st$cliff); z
    })
    p_fg <- make_plot(sub_fg, label, groups = FOUR_GRP_LEVELS, group_col = "age_groups",
                      pal = PAL_FOUR, ylab = ylab, comps = comps_fg)
    out_path <- file.path(opt$out_dir, paste0(label, "_four_group.pdf"))
    ggsave(out_path, p_fg, width = opt$width + 1.5, height = opt$height, bg = "white")
    message("  Saved: ", out_path)
  } else {
    message("  [skip] four-group: n=", nrow(sub_fg))
  }

  # Panel C: Stagewise early-onset
  SW_EO <- c("eoCRC", "eoCRC_S0", "eoCRC_SI_II", "eoCRC_SIII_IV", "yHC")
  sub_eo <- bind_rows(
    ab_long %>% filter(feature == feat, age_groups %in% c("eoCRC", "yHC"), !is.na(abundance)) %>%
      mutate(stage_plot = age_groups),
    ab_long %>% filter(feature == feat, stage_clean %in% c("eoCRC_S0", "eoCRC_SI_II", "eoCRC_SIII_IV"),
                       !is.na(abundance)) %>% mutate(stage_plot = stage_clean)
  )
  if (nrow(sub_eo) >= 10) {
    comps_eo <- lapply(list(
      list(src="age",   pair="eoCRC_vs_yHC",         x1=1, x2=5),
      list(src="stage", pair="eoCRC_S0_vs_yHC",      x1=2, x2=5),
      list(src="stage", pair="eoCRC_SI_II_vs_yHC",   x1=3, x2=5),
      list(src="stage", pair="eoCRC_SIII_IV_vs_yHC", x1=4, x2=5)
    ), function(z) {
      st <- get_pair_stats(if(z$src=="age") df_age else df_stage, feat, z$pair)
      z$sym <- symfun(st$p, st$cliff); z
    })
    p_eo <- make_plot(sub_eo, label, groups = SW_EO, group_col = "stage_plot",
                      pal = PAL_STAGE_EO, ylab = ylab, comps = comps_eo,
                      x_labels = setNames(clean_stage_label(SW_EO), SW_EO))
    out_path <- file.path(opt$out_dir, paste0(label, "_stagewise_eo.pdf"))
    ggsave(out_path, p_eo, width = opt$width + 2, height = opt$height, bg = "white")
    message("  Saved: ", out_path)
  } else {
    message("  [skip] stagewise EO: n=", nrow(sub_eo))
  }

  # Panel D: Stagewise late-onset
  SW_LO <- c("loCRC", "loCRC_S0", "loCRC_SI_II", "loCRC_SIII_IV", "oHC")
  sub_lo <- bind_rows(
    ab_long %>% filter(feature == feat, age_groups %in% c("loCRC", "oHC"), !is.na(abundance)) %>%
      mutate(stage_plot = age_groups),
    ab_long %>% filter(feature == feat, stage_clean %in% c("loCRC_S0", "loCRC_SI_II", "loCRC_SIII_IV"),
                       !is.na(abundance)) %>% mutate(stage_plot = stage_clean)
  )
  if (nrow(sub_lo) >= 10) {
    comps_lo <- lapply(list(
      list(src="age",   pair="loCRC_vs_oHC",         x1=1, x2=5),
      list(src="stage", pair="loCRC_S0_vs_oHC",      x1=2, x2=5),
      list(src="stage", pair="loCRC_SI_II_vs_oHC",   x1=3, x2=5),
      list(src="stage", pair="loCRC_SIII_IV_vs_oHC", x1=4, x2=5)
    ), function(z) {
      st <- get_pair_stats(if(z$src=="age") df_age else df_stage, feat, z$pair)
      z$sym <- symfun(st$p, st$cliff); z
    })
    p_lo <- make_plot(sub_lo, label, groups = SW_LO, group_col = "stage_plot",
                      pal = PAL_STAGE_LO, ylab = ylab, comps = comps_lo,
                      x_labels = setNames(clean_stage_label(SW_LO), SW_LO))
    out_path <- file.path(opt$out_dir, paste0(label, "_stagewise_lo.pdf"))
    ggsave(out_path, p_lo, width = opt$width + 2, height = opt$height, bg = "white")
    message("  Saved: ", out_path)
  } else {
    message("  [skip] stagewise LO: n=", nrow(sub_lo))
  }
}

message("\nDone! Plots saved to: ", opt$out_dir)
