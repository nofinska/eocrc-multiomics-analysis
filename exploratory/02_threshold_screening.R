#!/usr/bin/env Rscript
# ------------------------------------------------------------
# 02_EDA / 02_threshold_screening.R
#
# PURPOSE:
# - Threshold screening for relative abundance tables (unsupervised)
# - Grid search over:
#   (1) abundance floor: values < a -> 0
#   (2) prevalence floor: keep features with prevalence >= p
#
# INPUTS (repo-relative):
# - Abundance (samples x features):
#   data/processed/<cohort>/metag_relab_<rank>_clean.csv
#   * first column: sample_id
#
# - Layer table (grouping + sample list; MUST include sample_id + age_groups):
#   data/processed/<cohort>/<cohort>_<layer>_all.csv
#   layers:
#     unmatched -> <cohort>_unmatched_all.csv
#     matched   -> <cohort>_matched_all.csv
#     subset    -> <cohort>_subset_metag_metab_available.csv
#
# OUTPUT:
# - results/02_EDA/<cohort>/02_threshold_screening/<rank>/
#   threshold_screening_<cohort>_<rank>_<layer>_<pair>.csv
#   run_info_<cohort>_<rank>_<layer>.txt
#   sessionInfo_<cohort>_<rank>_<layer>.txt
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
})

# -------------------------
# Defaults
# -------------------------
COHORT_DEFAULT <- "japan"
RANK_DEFAULT   <- "species"
PAIR_DEFAULT   <- "all"        # eoCRC_vs_yHC | loCRC_vs_oHC | all
LAYER_DEFAULT  <- "unmatched"  # unmatched | matched | subset

ABUND_FLOORS <- c(0, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4)
PREV_FLOORS  <- c(0, 0.05, 0.10, 0.20)

# -------------------------
# CLI (simple parser)
# -------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default = NULL) {
  if (length(args) == 0) return(default)
  if (!(key %in% args)) return(default)
  i <- match(key, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

cohort <- tolower(get_arg("--cohort", COHORT_DEFAULT))
rank   <- tolower(get_arg("--rank",   RANK_DEFAULT))
pair   <- get_arg("--pair",  PAIR_DEFAULT)
layer  <- tolower(get_arg("--layer", LAYER_DEFAULT))

if (!layer %in% c("unmatched", "matched", "subset")) {
  stop("Invalid --layer. Use: unmatched, matched, subset")
}

# -------------------------
# Paths
# -------------------------
processed_dir <- file.path("data", "processed", cohort)
abund_path <- file.path(processed_dir, paste0("metag_relab_", rank, "_clean.csv"))

layer_path <- switch(
  layer,
  unmatched = file.path(processed_dir, paste0(cohort, "_unmatched_all.csv")),
  matched   = file.path(processed_dir, paste0(cohort, "_matched_all.csv")),
  subset    = file.path(processed_dir, paste0(cohort, "_subset_metag_metab_available.csv"))
)

out_dir <- file.path("results", "02_EDA", cohort, "02_threshold_screening", rank)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("== 02_threshold_screening ==\n")
cat("cohort :", cohort, "\n")
cat("rank   :", rank, "\n")
cat("pair   :", pair, "\n")
cat("layer  :", layer, "\n")
cat("abund  :", abund_path, "\n")
cat("layerf :", layer_path, "\n")
cat("outdir :", out_dir, "\n\n")

# -------------------------
# Pair map (tolower-safe)
# -------------------------
pair_map <- list(
  eoCRC_vs_yHC = tolower(c("eoCRC", "yHC")),
  loCRC_vs_oHC = tolower(c("loCRC", "oHC"))
)

pairs_to_run <- if (tolower(pair) == "all") {
  names(pair_map)
} else if (pair %in% names(pair_map)) {
  pair
} else {
  stop("Invalid --pair. Use: eoCRC_vs_yHC, loCRC_vs_oHC, or all")
}

# -------------------------
# Load layer table (grouping source + sample list)
# -------------------------
if (!file.exists(layer_path)) stop("Layer file not found: ", layer_path)

layer_tbl <- readr::read_csv(layer_path, show_col_types = FALSE)

req_layer <- c("sample_id", "age_groups")
missing_layer <- setdiff(req_layer, names(layer_tbl))
if (length(missing_layer) > 0) {
  stop(
    "Layer file missing required columns: ", paste(missing_layer, collapse = ", "), "\n",
    "Layer file: ", layer_path, "\n",
    "Available columns: ", paste(names(layer_tbl), collapse = ", ")
  )
}

layer_tbl <- layer_tbl %>%
  transmute(
    sample_id  = trimws(as.character(sample_id)),
    age_groups = tolower(trimws(as.character(age_groups)))
  ) %>%
  distinct()

cat("Layer loaded | n=", nrow(layer_tbl), "\n", sep = "")
cat("Layer age_groups counts:\n")
print(sort(table(layer_tbl$age_groups), decreasing = TRUE))
cat("\n")

# -------------------------
# Load abundance (samples x features; first col sample_id)
# -------------------------
if (!file.exists(abund_path)) stop("Abundance file not found: ", abund_path)

ab_df <- readr::read_csv(abund_path, show_col_types = FALSE)
if (!("sample_id" %in% names(ab_df))) {
  stop("Abundance must contain column 'sample_id'. Found: ", paste(names(ab_df), collapse = ", "))
}

ab_df <- ab_df %>%
  mutate(sample_id = trimws(as.character(sample_id)))

ab_mat_sf <- ab_df %>%
  tibble::column_to_rownames("sample_id") %>%
  as.matrix()

mode(ab_mat_sf) <- "numeric"
if (any(is.na(ab_mat_sf))) {
  warning("NAs found in abundance; replacing with 0")
  ab_mat_sf[is.na(ab_mat_sf)] <- 0
}

if (anyDuplicated(rownames(ab_mat_sf)) > 0) stop("Duplicated sample_id in abundance.")
cat("Loaded abundance | samples:", nrow(ab_mat_sf), "| features:", ncol(ab_mat_sf), "\n")

# -------------------------
# Apply layer sample filter to abundance
# -------------------------
keep_ids <- intersect(rownames(ab_mat_sf), layer_tbl$sample_id)
cat("Overlap abundance vs layer | kept:", length(keep_ids), "\n\n")

if (length(keep_ids) == 0) {
  stop(
    "No overlapping sample_id between abundance and layer file.\n",
    "Example abundance IDs: ", paste(head(rownames(ab_mat_sf), 5), collapse = ", "), "\n",
    "Example layer IDs:     ", paste(head(layer_tbl$sample_id, 5), collapse = ", ")
  )
}

ab_mat_sf <- ab_mat_sf[keep_ids, , drop = FALSE]

# -------------------------
# Metrics on features x samples
# -------------------------
calc_metrics <- function(mat_fxS) {
  prev <- rowMeans(mat_fxS > 0)
  zero_frac_feat <- rowMeans(mat_fxS == 0)
  nonzero_feat_per_sample <- colSums(mat_fxS > 0)
  
  list(
    median_prev = median(prev),
    median_zero_frac_feat = median(zero_frac_feat),
    median_nonzero_feat_per_sample = median(nonzero_feat_per_sample),
    n_features = nrow(mat_fxS)
  )
}

# -------------------------
# Main loop per pair
# -------------------------
for (pair_name in pairs_to_run) {
  
  message("Running pair: ", pair_name)
  groups <- pair_map[[pair_name]]
  
  pair_ids <- layer_tbl %>%
    filter(age_groups %in% groups) %>%
    pull(sample_id) %>%
    unique()
  
  common_samples <- intersect(rownames(ab_mat_sf), pair_ids)
  
  message(
    "  pair groups: ", paste(groups, collapse = ", "),
    " | pair_ids n=", length(pair_ids),
    " | abundance n=", nrow(ab_mat_sf),
    " | overlap n=", length(common_samples)
  )
  
  if (length(common_samples) == 0) {
    stop(
      "No overlapping samples for pair ", pair_name, " after applying layer filter.\n",
      "Example abundance IDs: ", paste(head(rownames(ab_mat_sf), 5), collapse = ", "), "\n",
      "Example pair IDs:      ", paste(head(pair_ids, 5), collapse = ", ")
    )
  }
  
  # subset (samples x features) -> transpose to (features x samples)
  mat_pair_sf <- ab_mat_sf[common_samples, , drop = FALSE]
  mat_pair <- t(mat_pair_sf)
  
  n_samples <- ncol(mat_pair)
  n_feat_total <- nrow(mat_pair)
  
  # baseline (pair-specific) for distortion proxy
  baseline_feat_means <- rowMeans(mat_pair)
  
  results <- list()
  
  for (a in ABUND_FLOORS) {
    
    mat_a <- mat_pair
    if (a > 0) mat_a[mat_a < a] <- 0
    
    for (p in PREV_FLOORS) {
      
      if (p > 0) {
        prev <- rowMeans(mat_a > 0)
        keep <- prev >= p
        mat_ap <- mat_a[keep, , drop = FALSE]
      } else {
        mat_ap <- mat_a
      }
      
      met <- calc_metrics(mat_ap)
      
      filtered_means <- rowMeans(mat_ap)
      rho <- suppressWarnings(cor(
        baseline_feat_means[names(filtered_means)],
        filtered_means,
        method = "spearman"
      ))
      
      results[[length(results) + 1]] <- tibble(
        cohort = cohort,
        rank = rank,
        layer = layer,
        pair = pair_name,
        n_samples = n_samples,
        n_features_total = n_feat_total,
        abund_floor = a,
        prev_floor = p,
        n_features_kept = met$n_features,
        median_feature_prevalence = met$median_prev,
        median_zero_fraction_per_feature = met$median_zero_frac_feat,
        median_nonzero_features_per_sample = met$median_nonzero_feat_per_sample,
        spearman_mean_abundance_before_after = rho
      )
    }
  }
  
  res_df <- bind_rows(results) %>%
    arrange(abund_floor, prev_floor)
  
  out_csv <- file.path(
    out_dir,
    paste0("threshold_screening_", cohort, "_", rank, "_", layer, "_", pair_name, ".csv")
  )
  readr::write_csv(res_df, out_csv)
  message("Saved: ", out_csv)
}

# -------------------------
# Provenance
# -------------------------
writeLines(
  c(
    paste("timestamp:", Sys.time()),
    paste("command:", paste(commandArgs(), collapse = " ")),
    paste("cohort:", cohort),
    paste("rank:", rank),
    paste("layer:", layer),
    paste("pairs:", paste(pairs_to_run, collapse = ", ")),
    paste("abundance:", abund_path),
    paste("layer_file:", layer_path),
    paste("abund_floors:", paste(ABUND_FLOORS, collapse = ", ")),
    paste("prev_floors:", paste(PREV_FLOORS, collapse = ", "))
  ),
  file.path(out_dir, paste0("run_info_", cohort, "_", rank, "_", layer, ".txt"))
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, paste0("sessionInfo_", cohort, "_", rank, "_", layer, ".txt"))
)

message("All done.")
message("Outdir: ", out_dir)