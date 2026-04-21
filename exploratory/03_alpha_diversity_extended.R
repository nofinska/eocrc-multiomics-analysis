#!/usr/bin/env Rscript
# Alpha diversity (Shannon, Simpson, Observed) across cohorts and sample layers.
# Prevalence filtering is optional and controlled via --mode / --prev flags.
# Runs pairwise Wilcoxon tests for all group comparisons and saves plots + stats.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(vegan)
  library(ggplot2)
  library(tibble)
})

# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  if (length(args) == 0) return(default)
  if (!(key %in% args)) return(default)
  i <- match(key, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

cohort <- tolower(get_arg("--cohort", "japan"))
rank_name <- tolower(get_arg("--rank", "species"))
layer <- tolower(get_arg("--layer", "matched"))        # unmatched|matched|subset
mode <- tolower(get_arg("--mode", "filtered"))         # filtered|unfiltered

# Manual prevalence threshold:
prev_default <- suppressWarnings(as.numeric(get_arg("--prev_default", "0.05")))
prev_override <- suppressWarnings(as.numeric(get_arg("--prev", NA)))

allowed_ranks <- c("kingdom","phylum","class","order","family","genus","species","strain")
if (!cohort %in% c("japan","china")) stop("Cohort must be 'japan' or 'china'.")
if (!rank_name %in% allowed_ranks) stop("Rank must be one of: ", paste(allowed_ranks, collapse=", "))
if (!layer %in% c("unmatched","matched","subset")) stop("--layer must be unmatched|matched|subset")
if (!mode %in% c("filtered","unfiltered")) stop("--mode must be filtered|unfiltered")

if (!is.finite(prev_default) || prev_default < 0 || prev_default > 1) {
  stop("--prev_default must be numeric in [0,1]. (default is 0.05)")
}
if (!is.na(prev_override) && (prev_override < 0 || prev_override > 1)) {
  stop("--prev must be numeric in [0,1].")
}

# Load color palettes from utils
load_color_palette <- function(cohort){
  pal_path <- file.path("scripts","utils", paste0("color_palette_", cohort, ".R"))
  if (!file.exists(pal_path)) {
    stop(
      "Palette file not found: ", pal_path, "\n",
      "Expected repo-relative path. Please ensure it exists and defines `color_palette`."
    )
  }
  source(pal_path)
  if (!exists("color_palette")) {
    stop("Palette file did not define `color_palette`: ", pal_path)
  }
  color_palette
}

color_palette <- load_color_palette(cohort)

get_pal_safe <- function(x, key){
  if (is.null(x) || !is.list(x) || !key %in% names(x)) return(NULL)
  x[[key]]
}

get_palette <- function(var){
  if (var == "groups") return(get_pal_safe(color_palette, "CRC_vs_HC"))
  if (var == "age_groups") return(get_pal_safe(color_palette, "four_group"))
  if (var == "EO_vs_LO") return(get_pal_safe(color_palette, "EO_vs_LO"))
  if (var %in% c("Young_CaseControl","Old_CaseControl","yHC_vs_oHC")) return(get_pal_safe(color_palette, "four_group"))
  if (var == "stage") return(get_pal_safe(color_palette, "stage")) # NULL for China is OK
  NULL
}

# Define file paths
processed_dir <- file.path("data","processed",cohort)

abund_path <- file.path(processed_dir, paste0("metag_relab_", rank_name, "_clean.csv"))

layer_path <- switch(
  layer,
  unmatched = file.path(processed_dir, paste0(cohort, "_unmatched_all.csv")),
  matched   = file.path(processed_dir, paste0(cohort, "_matched_all.csv")),
  subset    = file.path(processed_dir, paste0(cohort, "_subset_metag_metab_available.csv"))
)

# Resolve prevalence threshold
if (mode == "unfiltered") {
  prev_thr <- 0
} else {
  prev_thr <- if (!is.na(prev_override)) prev_override else prev_default
}

prev_tag <- if (mode == "unfiltered") "prev_0" else paste0("prev_", format(prev_thr, scientific = FALSE, trim = TRUE))

out_dir <- file.path("results","02_EDA",cohort,"03_alpha_diversity",rank_name,layer,mode,prev_tag)
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

cat("== 03_alpha_diversity_by_rank ==\n")
cat("cohort   :", cohort, "\n")
cat("rank     :", rank_name, "\n")
cat("layer    :", layer, "\n")
cat("mode     :", mode, "\n")
cat("prev_thr :", prev_thr, "\n")
cat("abund    :", abund_path, "\n")
cat("meta     :", layer_path, "\n")
cat("outdir   :", out_dir, "\n\n")

# Load and process metadata
if (!file.exists(layer_path)) stop("Layer/metadata file not found: ", layer_path)
meta <- readr::read_csv(layer_path, show_col_types = FALSE)
names(meta) <- trimws(names(meta))

if (!"sample_id" %in% names(meta)) stop("Layer/metadata must contain 'sample_id'.")
if (!"groups" %in% names(meta)) stop("Layer/metadata must contain 'groups' (CRC/HC).")
has_age_groups <- "age_groups" %in% names(meta)

# Relevel groups and age_groups for consistent axis ordering
meta <- meta %>%
  mutate(
    groups = factor(as.character(groups), levels = c("CRC", "HC"))
  )

if (has_age_groups) {
  meta <- meta %>%
    mutate(
      age_groups = factor(as.character(age_groups), levels = c("eoCRC", "loCRC", "yHC", "oHC"))
    )
}

# Harmonize stage names (Japan only); will exclude Normal from CRC comparisons
if (cohort == "japan" && "stage" %in% names(meta)) {
  meta <- meta %>%
    mutate(
      stage = as.character(stage),
      stage = dplyr::recode(
        stage,
        "Stage_0" = "S0",
        "Stage_I_II" = "SI_II",
        "Stage_III_IV" = "SIII_IV",
        .default = stage
      ),
      # keep full set here; CRC-only stage comparison will drop Normal explicitly
      stage = factor(stage, levels = c("S0", "SI_II", "SIII_IV", "Normal"))
    )
}

# Load and align abundance data
if (!file.exists(abund_path)) stop("Abundance file not found: ", abund_path)
metag <- readr::read_csv(abund_path, show_col_types = FALSE)
if (!"sample_id" %in% names(metag)) stop("Abundance table must contain 'sample_id'.")

# Keep only overlapping samples
meta$sample_id <- trimws(as.character(meta$sample_id))
metag$sample_id <- trimws(as.character(metag$sample_id))

common <- intersect(meta$sample_id, metag$sample_id)
meta  <- meta  %>% filter(sample_id %in% common) %>% arrange(sample_id)
metag <- metag %>% filter(sample_id %in% common) %>% arrange(sample_id)
stopifnot(all(meta$sample_id == metag$sample_id))

# Build numeric abundance matrix
feat <- metag %>% select(-any_of(c("sample_id","metagenome_run_id")))
feat[] <- lapply(feat, function(x) suppressWarnings(as.numeric(x)))
mat0 <- as.matrix(feat)
mat0[is.na(mat0)] <- 0

keep_var <- apply(mat0, 2, function(x) stats::var(x) > 0)
mat0 <- mat0[, keep_var, drop=FALSE]
if (ncol(mat0) < 2) stop("Too few features after removing zero-variance features.")

if (mode == "filtered") {
  prev <- colMeans(mat0 > 0)
  mat <- mat0[, prev >= prev_thr, drop=FALSE]
} else {
  mat <- mat0
}

if (ncol(mat) < 2) stop("Too few features after filtering. Lower threshold or use unfiltered mode.")

# Save filtering results
readr::write_csv(
  data.frame(
    cohort=cohort, rank=rank_name, layer=layer, mode=mode, prev_threshold=prev_thr,
    n_samples=nrow(mat), n_features_before=ncol(mat0), n_features_after=ncol(mat),
    stringsAsFactors = FALSE
  ),
  file.path(out_dir, paste0("filtering_summary_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".csv"))
)

# Compute alpha diversity indices (Shannon, Simpson, Observed)
alpha_df <- data.frame(
  sample_id = meta$sample_id,
  Shannon  = as.numeric(vegan::diversity(mat, index="shannon")),
  Simpson  = as.numeric(vegan::diversity(mat, index="simpson")),
  Observed = as.numeric(rowSums(mat > 0)),
  stringsAsFactors = FALSE
) %>% left_join(meta, by="sample_id")

readr::write_csv(
  alpha_df,
  file.path(out_dir, paste0("alpha_diversity_table_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".csv"))
)

# Helper functions for significance testing and visualization
fmt_p <- function(p){
  if (is.na(p)) return("p=NA")
  if (p < 0.001) "p<0.001" else paste0("p=", signif(p, 3))
}

two_group_wilcox <- function(df, metric, group_var){
  lv <- unique(as.character(df[[group_var]]))
  if (length(lv) != 2) return(list(p=NA_real_, label=""))
  v1 <- df %>% filter(.data[[group_var]]==lv[1]) %>% pull(.data[[metric]])
  v2 <- df %>% filter(.data[[group_var]]==lv[2]) %>% pull(.data[[metric]])
  if (length(v1) < 3 || length(v2) < 3) return(list(p=NA_real_, label=""))
  p <- wilcox.test(v1, v2, exact=FALSE)$p.value
  list(p=p, label=fmt_p(p))
}

global_kw <- function(df, metric, group_var){
  lv <- unique(as.character(df[[group_var]]))
  if (length(lv) < 2) return(list(p=NA_real_, label=""))
  p <- kruskal.test(df[[metric]] ~ as.factor(df[[group_var]]))$p.value
  list(p=p, label=paste("Kruskal-Wallis", fmt_p(p)))
}

add_sig_text <- function(lbl, df, metric){
  y <- max(df[[metric]], na.rm=TRUE)
  y <- y + 0.08 * (y - min(df[[metric]], na.rm=TRUE) + 1e-9)
  annotate("text", x=Inf, y=y, hjust=1.05, vjust=1, label=lbl, size=3.5)
}

plot_metric <- function(df, metric, group_var, prefix){
  if (!group_var %in% names(df)) return(invisible(NULL))
  df2 <- df %>% filter(!is.na(.data[[group_var]]))
  
  # Enforce consistent axis ordering after filtering
  if (group_var == "groups") {
    df2$groups <- factor(as.character(df2$groups), levels = c("CRC","HC"))
  }
  if (group_var == "age_groups") {
    df2$age_groups <- factor(as.character(df2$age_groups), levels = c("eoCRC","loCRC","yHC","oHC"))
  }
  if (group_var == "stage") {
    df2$stage <- factor(as.character(df2$stage), levels = c("S0","SI_II","SIII_IV"))
  }
  
  lv <- unique(as.character(df2[[group_var]]))
  if (length(lv) < 2) return(invisible(NULL))
  
  pal <- get_palette(group_var)
  
  p <- ggplot(df2, aes(x=.data[[group_var]], y=.data[[metric]], color=.data[[group_var]])) +
    geom_boxplot(outlier.shape = NA, width=0.6) +
    geom_point(position = position_jitter(width=0.15, height=0), alpha=0.8, size=2) +
    theme_classic(base_size=14) +
    theme(
      plot.title = element_text(size=12),
      legend.position = "none",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      axis.line = element_line(color = "black", linewidth = 0.4),
      axis.ticks = element_line(color = "black", linewidth = 0.4),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black")
    ) +
    labs(
      x=NULL, y=metric,
      title=paste0("Alpha diversity (", metric, ") - ", cohort, " - ", rank_name, " - ", layer, " - ", mode, " - ", prev_tag, " - ", prefix)
    )
  
  if (!is.null(pal)) p <- p + scale_color_manual(values=pal, drop=TRUE)
  
  if (length(lv) == 2) {
    wt <- two_group_wilcox(df2, metric, group_var)
    p <- p + add_sig_text(wt$label, df2, metric)
  } else {
    kw <- global_kw(df2, metric, group_var)
    p <- p + add_sig_text(kw$label, df2, metric)
  }
  
  fn <- paste0("alpha_", metric, "_", prefix, "_", group_var, "_",
               cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".pdf")
  
  ggsave(file.path(out_dir, fn), p, width=6, height=4, dpi=300)
}

pairwise_wilcox_all <- function(df, metric, group_var, subset_label){
  if (!group_var %in% names(df)) return(NULL)
  df2 <- df %>% filter(!is.na(.data[[group_var]]))
  
  # Enforce order for consistency in output
  if (group_var == "groups") df2$groups <- factor(as.character(df2$groups), levels = c("CRC","HC"))
  if (group_var == "age_groups") df2$age_groups <- factor(as.character(df2$age_groups), levels = c("eoCRC","loCRC","yHC","oHC"))
  if (group_var == "stage") df2$stage <- factor(as.character(df2$stage), levels = c("S0","SI_II","SIII_IV"))
  
  lv <- unique(as.character(df2[[group_var]]))
  if (length(lv) < 2) return(NULL)
  
  combs <- t(combn(lv, 2))
  res <- apply(combs, 1, function(x){
    g1 <- x[1]; g2 <- x[2]
    v1 <- df2 %>% filter(.data[[group_var]]==g1) %>% pull(.data[[metric]])
    v2 <- df2 %>% filter(.data[[group_var]]==g2) %>% pull(.data[[metric]])
    if (length(v1) < 3 || length(v2) < 3) return(NULL)
    p <- wilcox.test(v1, v2, exact=FALSE)$p.value
    data.frame(
      cohort=cohort, rank=rank_name, layer=layer, mode=mode, prev_threshold=prev_thr,
      metric=metric, subset=subset_label, group_var=group_var,
      group1=g1, group2=g2, n1=length(v1), n2=length(v2),
      p_value=p, stringsAsFactors=FALSE
    )
  })
  
  res <- do.call(rbind, res)
  if (is.null(res) || nrow(res)==0) return(NULL)
  res$q_value <- p.adjust(res$p_value, method="BH")
  res
}

# Generate plots and statistical comparisons
metrics <- c("Shannon","Simpson","Observed")
all_stats <- list()

# 1) CRC vs HC
for (m in metrics) {
  plot_metric(alpha_df, m, "groups", "all")
  st <- pairwise_wilcox_all(alpha_df, m, "groups", "all")
  if (!is.null(st)) all_stats[[length(all_stats)+1]] <- st
}

# 2) 4-group (eoCRC, loCRC, yHC, oHC) in desired order
if (has_age_groups) {
  for (m in metrics) {
    plot_metric(alpha_df, m, "age_groups", "all")
    st <- pairwise_wilcox_all(alpha_df, m, "age_groups", "all")
    if (!is.null(st)) all_stats[[length(all_stats)+1]] <- st
  }
  
  # Early-onset vs late-onset CRC
  crc_df <- alpha_df %>%
    filter(groups=="CRC", age_groups %in% c("eoCRC","loCRC")) %>%
    mutate(EO_vs_LO = ifelse(age_groups=="eoCRC","EO","LO"))
  
  for (m in metrics) {
    plot_metric(crc_df, m, "EO_vs_LO", "CRC_only")
    st <- pairwise_wilcox_all(crc_df, m, "EO_vs_LO", "CRC_only")
    if (!is.null(st)) all_stats[[length(all_stats)+1]] <- st
  }
  
  # Young vs old healthy controls
  hc_age_df <- alpha_df %>%
    filter(groups=="HC", age_groups %in% c("yHC","oHC")) %>%
    mutate(yHC_vs_oHC = age_groups)
  
  for (m in metrics) {
    plot_metric(hc_age_df, m, "yHC_vs_oHC", "HC_only")
    st <- pairwise_wilcox_all(hc_age_df, m, "yHC_vs_oHC", "HC_only")
    if (!is.null(st)) all_stats[[length(all_stats)+1]] <- st
  }
  
  # Young patients: eoCRC vs young healthy controls
  young_df <- alpha_df %>%
    filter(age_groups %in% c("eoCRC","yHC")) %>%
    mutate(Young_CaseControl = age_groups)
  
  for (m in metrics) {
    plot_metric(young_df, m, "Young_CaseControl", "Young_only")
    st <- pairwise_wilcox_all(young_df, m, "Young_CaseControl", "Young_only")
    if (!is.null(st)) all_stats[[length(all_stats)+1]] <- st
  }
  
  # Older patients: loCRC vs old healthy controls
  old_df <- alpha_df %>%
    filter(age_groups %in% c("loCRC","oHC")) %>%
    mutate(Old_CaseControl = age_groups)
  
  for (m in metrics) {
    plot_metric(old_df, m, "Old_CaseControl", "Old_only")
    st <- pairwise_wilcox_all(old_df, m, "Old_CaseControl", "Old_only")
    if (!is.null(st)) all_stats[[length(all_stats)+1]] <- st
  }
}

# Stage comparison (Japan only, CRC patients only)
if (cohort == "japan" && "stage" %in% names(alpha_df)) {
  stg_df <- alpha_df %>%
    filter(groups=="CRC") %>%
    filter(!is.na(stage)) %>%
    filter(stage %in% c("S0","SI_II","SIII_IV")) %>%
    mutate(stage = factor(as.character(stage), levels = c("S0","SI_II","SIII_IV")))
  
  if (nrow(stg_df) > 0) {
    for (m in metrics) {
      plot_metric(stg_df, m, "stage", "CRC_only")
      st <- pairwise_wilcox_all(stg_df, m, "stage", "CRC_only")
      if (!is.null(st)) all_stats[[length(all_stats)+1]] <- st
    }
  } else {
    message("Stage plots skipped: no CRC stage values (S0/SI_II/SIII_IV) found.")
  }
} else {
  message("Stage plots skipped (cohort != japan or no 'stage' column).")
}

if (length(all_stats) > 0) {
  readr::write_csv(
    bind_rows(all_stats),
    file.path(out_dir, paste0("alpha_diversity_wilcoxon_pairwise_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".csv"))
  )
}

# provenance
writeLines(
  c(
    paste("timestamp:", Sys.time()),
    paste("command:", paste(commandArgs(), collapse = " ")),
    paste("cohort:", cohort),
    paste("rank:", rank_name),
    paste("layer:", layer),
    paste("mode:", mode),
    paste("prev_thr:", prev_thr),
    paste("abundance:", abund_path),
    paste("layer_file:", layer_path)
  ),
  file.path(out_dir, paste0("run_info_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".txt"))
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, paste0("sessionInfo_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".txt"))
)

message("Alpha diversity completed: ", cohort, " / ", rank_name, " / ", layer, " / ", mode, " (prev=", prev_thr, ")")
message("Outputs saved in: ", out_dir)