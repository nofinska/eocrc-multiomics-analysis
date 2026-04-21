#!/usr/bin/env Rscript
# Beta diversity analysis using Bray-Curtis, Jaccard, and Aitchison distances.
# Produces PCoA plots for all group comparisons; reports PERMANOVA R2/p and
# betadisper p to distinguish true community differences from dispersion effects.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(vegan)
  library(ggplot2)
  library(stringr)
})

# Parse command-line arguments (matches alpha diversity script)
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

permutations <- suppressWarnings(as.integer(get_arg("--permutations", "999")))
seed <- suppressWarnings(as.integer(get_arg("--seed", "1")))
pt_size <- suppressWarnings(as.numeric(get_arg("--point_size", "3")))

# Ellipse options
ellipse_on <- tolower(get_arg("--ellipse", "true"))
ellipse_on <- ellipse_on %in% c("true","t","1","yes","y")
ellipse_level <- suppressWarnings(as.numeric(get_arg("--ellipse_level", "0.95")))
ellipse_type <- tolower(get_arg("--ellipse_type", "t"))  # "t" or "norm"
if (!ellipse_type %in% c("t","norm")) ellipse_type <- "t"
if (!is.finite(ellipse_level) || ellipse_level <= 0 || ellipse_level >= 1) ellipse_level <- 0.95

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
if (!is.finite(permutations) || permutations < 99) stop("--permutations must be an integer >= 99 (suggest 999).")
if (!is.finite(seed)) seed <- 1
if (!is.finite(pt_size) || pt_size <= 0) pt_size <- 3

set.seed(seed)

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
out_dir <- file.path("results","02_EDA",cohort,"04_beta_diversity",rank_name,layer,mode,prev_tag)
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

cat("== 04_beta_diversity_multi_distance ==\n")
cat("cohort        :", cohort, "\n")
cat("rank          :", rank_name, "\n")
cat("layer         :", layer, "\n")
cat("mode          :", mode, "\n")
cat("prev_thr      :", prev_thr, "\n")
cat("permutations  :", permutations, "\n")
cat("seed          :", seed, "\n")
cat("ellipse       :", ellipse_on, "\n")
cat("ellipse_level :", ellipse_level, "\n")
cat("ellipse_type  :", ellipse_type, "\n")
cat("abund         :", abund_path, "\n")
cat("meta          :", layer_path, "\n")
cat("outdir        :", out_dir, "\n\n")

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

# Remove zero-variance features
keep_var <- apply(mat0, 2, function(x) stats::var(x) > 0)
mat0 <- mat0[, keep_var, drop=FALSE]
if (ncol(mat0) < 2) stop("Too few features after removing zero-variance features.")

# Apply prevalence filtering if requested
if (mode == "filtered") {
  prev <- colMeans(mat0 > 0)
  mat <- mat0[, prev >= prev_thr, drop=FALSE]
} else {
  mat <- mat0
}

if (ncol(mat) < 2) stop("Too few features after filtering. Lower threshold or use unfiltered mode.")
rownames(mat) <- meta$sample_id

# Save filtering results
readr::write_csv(
  data.frame(
    cohort=cohort, rank=rank_name, layer=layer, mode=mode, prev_threshold=prev_thr,
    n_samples=nrow(mat), n_features_before=ncol(mat0), n_features_after=ncol(mat),
    stringsAsFactors = FALSE
  ),
  file.path(out_dir, paste0("filtering_summary_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".csv"))
)

# Compute distance matrices (Bray-Curtis, Jaccard, Aitchison)
clr_transform <- function(x, pseudocount=1e-6){
  x <- x + pseudocount
  gm <- exp(rowMeans(log(x)))
  log(x / gm)
}

dist_bray <- vegan::vegdist(mat, method="bray")
dist_jacc <- vegan::vegdist(mat > 0, method="jaccard", binary=TRUE)
dist_ait  <- dist(clr_transform(mat, pseudocount=1e-6), method="euclidean")

# Helper functions for PCoA and statistical testing
fmt_p <- function(p){
  if (is.na(p)) return("p=NA")
  if (p < 0.001) "p<0.001" else paste0("p=", signif(p, 3))
}

subset_dist <- function(dist_obj, ids){
  m <- as.matrix(dist_obj)
  rn <- attr(dist_obj, "Labels")
  if (!is.null(rn)) {
    rownames(m) <- rn
    colnames(m) <- rn
  }
  if (!all(ids %in% rownames(m))) {
    stop("Distance subsetting failed: some sample_id not found in distance labels (check alignment).")
  }
  as.dist(m[ids, ids, drop=FALSE])
}

make_pcoa_df <- function(dist_obj, meta_df){
  pcoa <- cmdscale(dist_obj, eig=TRUE, k=2)
  var_exp <- round(100 * pcoa$eig / sum(pcoa$eig), 2)
  data.frame(
    sample_id = meta_df$sample_id,
    PCoA1 = pcoa$points[,1],
    PCoA2 = pcoa$points[,2],
    PCoA1_label = paste0("PCoA1 (", var_exp[1], "%)"),
    PCoA2_label = paste0("PCoA2 (", var_exp[2], "%)"),
    stringsAsFactors = FALSE
  ) %>% left_join(meta_df, by="sample_id")
}

run_perm_and_disp <- function(dist_obj, meta_df, group_var){
  df <- meta_df %>% filter(!is.na(.data[[group_var]]))
  if (nrow(df) < 3) return(list(ok=FALSE))
  
  ids <- df$sample_id
  dist_sub <- subset_dist(dist_obj, ids)
  
  fml <- as.formula(paste0("dist_sub ~ ", group_var))
  perm <- adonis2(fml, data=df, permutations=permutations)
  
  r2 <- as.numeric(perm$R2[1])
  perm_p <- as.numeric(perm$`Pr(>F)`[1])
  
  bd <- betadisper(dist_sub, group=df[[group_var]])
  bd_p <- as.numeric(anova(bd)$`Pr(>F)`[1])
  
  list(ok=TRUE, df=df, dist_sub=dist_sub, perm=perm, bd=bd, r2=r2, perm_p=perm_p, bd_p=bd_p)
}

theme_pcoa_clean <- function(base_size = 14, border_col = "grey60") {
  theme_classic(base_size = base_size) +
    theme(
      # Remove grid
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      # Add grey frame
      panel.border = element_rect(color = border_col, fill = NA, linewidth = 0.8),
      
      # Make sure background is clean
      panel.background = element_rect(fill = "white", color = NA),
      plot.background  = element_rect(fill = "white", color = NA),
      
      # Make ALL text at least as big as axis titles
      axis.title = element_text(size = base_size, color = "black"),
      axis.text  = element_text(size = base_size, color = "black"),
      
      legend.text  = element_text(size = base_size, color = "black"),
      legend.title = element_text(size = base_size, color = "black"),
      
      plot.title = element_text(size = base_size, face = "plain", color = "black"),
      plot.subtitle = element_text(size = base_size, color = "black"),
      
      # A bit nicer spacing
      legend.position = "right",
      legend.key = element_blank()
    )
}
# Add confidence ellipses safely (skip if insufficient samples per group)
maybe_add_ellipse <- function(p, df2, color_var, pal){
  if (!isTRUE(ellipse_on)) return(p)
  
  # Require at least 3 samples per group to fit ellipse
  tab <- table(df2[[color_var]])
  ok_groups <- names(tab)[tab >= 3]
  if (length(ok_groups) < 1) return(p)
  
  df_e <- df2 %>% filter(.data[[color_var]] %in% ok_groups)
  
  # Catch fitting errors without crashing
  out <- tryCatch({
    p +
      stat_ellipse(
        data = df_e,
        aes(x=PCoA1, y=PCoA2, color=.data[[color_var]], group=.data[[color_var]]),
        type = ellipse_type,
        level = ellipse_level,
        linewidth = 0.8
      )
  }, error = function(e) {
    p
  })
  out
}

plot_pcoa <- function(df, color_var, metric_label, tag, metric_dir, stat_label, title_prefix){
  if (!color_var %in% names(df)) return(invisible(NULL))
  df2 <- df %>% filter(!is.na(.data[[color_var]]))
  
  # Enforce order after subsetting
  if (color_var == "groups") df2$groups <- factor(as.character(df2$groups), levels = c("CRC","HC"))
  if (color_var == "age_groups") df2$age_groups <- factor(as.character(df2$age_groups), levels = c("eoCRC","loCRC","yHC","oHC"))
  if (color_var %in% c("Young_CaseControl","Old_CaseControl","yHC_vs_oHC")) {
    df2[[color_var]] <- factor(as.character(df2[[color_var]]), levels = c("eoCRC","loCRC","yHC","oHC"))
  }
  if (color_var == "stage") df2$stage <- factor(as.character(df2$stage), levels = c("S0","SI_II","SIII_IV"))
  
  pal <- get_palette(color_var)
  
  # Choose a single font size (applies to axis titles, ticks, legend, title)
  fs <- 14  # you can parameterize later if you want (e.g., --font_size)
  
  p <- ggplot(df2, aes(x=PCoA1, y=PCoA2, color=.data[[color_var]])) +
    geom_point(size=pt_size, alpha=0.85) +
    labs(
      x=df2$PCoA1_label[1],
      y=df2$PCoA2_label[1],
      title=paste0(
        "PCoA (", metric_label, ") - ", cohort, " - ", rank_name, " - ", layer,
        " - ", mode, " - ", prev_tag, " - ", title_prefix, " (", color_var, ")"
      )
    ) +
    theme_pcoa_clean(base_size = fs, border_col = "grey60") +
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1)))
  
  if (!is.null(pal)) p <- p + scale_color_manual(values=pal, drop=TRUE)
  
  # Ellipse (safe)
  p <- maybe_add_ellipse(p, df2, color_var, pal)
  
  # Stats label (top-right)
  p <- p + annotate(
    "text",
    x = Inf, y = Inf,
    hjust = 1.05, vjust = 1.2,
    size = fs/3.2,   # ggplot 'size' is not points; this scales reasonably
    label = stat_label,
    color = "black"
  )
  
  ggsave(
    file.path(metric_dir, paste0("PCoA_", tag, "_", color_var, "_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".pdf")),
    p, width=6, height=5, dpi=300
  )
}

save_text <- function(x, path){
  capture.output(x, file=path)
}

run_one_comparison <- function(dist_obj, meta_df, group_var, metric_label, metric_dir, tag, title_prefix){
  st <- run_perm_and_disp(dist_obj, meta_df, group_var)
  if (!isTRUE(st$ok)) return(invisible(NULL))
  
  stat_label <- paste0(
    "PERMANOVA: R2=", signif(st$r2, 3), ", ", fmt_p(st$perm_p),
    "\nBetadisper: ", fmt_p(st$bd_p)
  )
  
  pcoa_df <- make_pcoa_df(st$dist_sub, st$df)
  write_csv(pcoa_df, file.path(metric_dir, paste0("pcoa_scores_", tag, "_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".csv")))
  
  plot_pcoa(pcoa_df, group_var, metric_label, tag, metric_dir, stat_label, title_prefix)
  
  save_text(st$perm, file.path(metric_dir, paste0("PERMANOVA_", tag, "_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".txt")))
  save_text(anova(st$bd), file.path(metric_dir, paste0("BETADISPER_anova_", tag, "_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".txt")))
  save_text(permutest(st$bd, permutations=permutations),
            file.path(metric_dir, paste0("BETADISPER_permutest_", tag, "_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".txt")))
}

run_metric <- function(dist_obj, metric_label){
  metric_dir <- file.path(out_dir, metric_label)
  dir.create(metric_dir, recursive=TRUE, showWarnings=FALSE)
  
  # A) CRC vs HC
  run_one_comparison(dist_obj, meta, "groups", metric_label, metric_dir,
                     tag="all_groups", title_prefix="ALL")
  
  # B) 4-group
  if (has_age_groups) {
    run_one_comparison(dist_obj, meta, "age_groups", metric_label, metric_dir,
                       tag="all_age_groups", title_prefix="ALL")
  }
  
  # C) EO vs LO (CRC only)
  if (has_age_groups) {
    meta_crc <- meta %>%
      filter(groups=="CRC", age_groups %in% c("eoCRC","loCRC")) %>%
      mutate(EO_vs_LO = factor(ifelse(age_groups=="eoCRC","EO","LO"), levels=c("EO","LO")))
    if (nrow(meta_crc) >= 3) {
      run_one_comparison(dist_obj, meta_crc, "EO_vs_LO", metric_label, metric_dir,
                         tag="CRC_only_EO_vs_LO", title_prefix="CRC only")
    }
  }
  
  # D) yHC vs oHC (HC only)
  if (has_age_groups) {
    meta_hc <- meta %>%
      filter(groups=="HC", age_groups %in% c("yHC","oHC")) %>%
      mutate(yHC_vs_oHC = factor(as.character(age_groups), levels=c("yHC","oHC")))
    if (nrow(meta_hc) >= 3) {
      run_one_comparison(dist_obj, meta_hc, "yHC_vs_oHC", metric_label, metric_dir,
                         tag="HC_only_yHC_vs_oHC", title_prefix="HC only")
    }
  }
  
  # E) eoCRC vs yHC (young stratum)
  if (has_age_groups) {
    meta_young <- meta %>%
      filter(age_groups %in% c("eoCRC","yHC")) %>%
      mutate(Young_CaseControl = factor(as.character(age_groups), levels=c("eoCRC","yHC")))
    if (nrow(meta_young) >= 3) {
      run_one_comparison(dist_obj, meta_young, "Young_CaseControl", metric_label, metric_dir,
                         tag="Young_only_eoCRC_vs_yHC", title_prefix="Young stratum")
    }
  }
  
  # F) loCRC vs oHC (old stratum)
  if (has_age_groups) {
    meta_old <- meta %>%
      filter(age_groups %in% c("loCRC","oHC")) %>%
      mutate(Old_CaseControl = factor(as.character(age_groups), levels=c("loCRC","oHC")))
    if (nrow(meta_old) >= 3) {
      run_one_comparison(dist_obj, meta_old, "Old_CaseControl", metric_label, metric_dir,
                         tag="Old_only_loCRC_vs_oHC", title_prefix="Old stratum")
    }
  }
  
  # G) Stage (Japan only, CRC only) - EXCLUDE Normal
  if (cohort=="japan" && "stage" %in% names(meta)) {
    meta_st <- meta %>%
      filter(groups=="CRC") %>%
      filter(!is.na(stage)) %>%
      filter(stage %in% c("S0","SI_II","SIII_IV")) %>%
      mutate(stage = factor(as.character(stage), levels=c("S0","SI_II","SIII_IV")))
    if (nrow(meta_st) >= 3) {
      run_one_comparison(dist_obj, meta_st, "stage", metric_label, metric_dir,
                         tag="CRC_only_stage", title_prefix="CRC only")
    }
  }
}

# Run PCoA and statistics for each distance metric
run_metric(dist_bray, "bray_curtis")
run_metric(dist_jacc, "jaccard_presence_absence")
run_metric(dist_ait,  "aitchison_clr_euclidean")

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
    paste("layer_file:", layer_path),
    paste("permutations:", permutations),
    paste("seed:", seed),
    paste("ellipse:", ellipse_on),
    paste("ellipse_level:", ellipse_level),
    paste("ellipse_type:", ellipse_type)
  ),
  file.path(out_dir, paste0("run_info_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".txt"))
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, paste0("sessionInfo_", cohort, "_", rank_name, "_", layer, "_", mode, "_", prev_tag, ".txt"))
)

message("Beta diversity completed: ", cohort, " / ", rank_name, " / ", layer, " / ", mode, " (prev=", prev_thr, ")")
message("Outputs saved in: ", out_dir)