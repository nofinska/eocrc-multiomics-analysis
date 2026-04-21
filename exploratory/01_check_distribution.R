#!/usr/bin/env Rscript
# ------------------------------------------------------------
# 02_EDA / 01_check_distribution_by_dataset.R
#
# OUTPUT:
# results/02_EDA/<cohort>/01_check_distribution/<rank>/
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(moments)
})

# ==========================
# Defaults
# ==========================
COHORT_DEFAULT <- "japan"
RANK_DEFAULT   <- "species"
PSEUDO_DEFAULT <- 1e-6
SEED_DEFAULT   <- 1

# ==========================
# CLI args
# ==========================
cohort <- COHORT_DEFAULT
rank   <- RANK_DEFAULT
pseudo <- PSEUDO_DEFAULT
seed   <- SEED_DEFAULT

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  get_arg <- function(key, default = NULL) {
    if (!(key %in% args)) return(default)
    i <- match(key, args)
    if (i == length(args)) return(default)
    args[i + 1]
  }
  cohort <- tolower(get_arg("--cohort", COHORT_DEFAULT))
  rank   <- tolower(get_arg("--rank", RANK_DEFAULT))
  pseudo <- as.numeric(get_arg("--pseudo", as.character(PSEUDO_DEFAULT)))
  seed   <- as.integer(get_arg("--seed", as.character(SEED_DEFAULT)))
}

in_dir  <- file.path("data", "processed", cohort)
out_dir <- file.path("results", "02_EDA", cohort, "01_check_distribution", rank)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)

cat("== 01_check_distribution_by_dataset ==\n")
cat("cohort:", cohort, "\n")
cat("rank:", rank, "\n")
cat("output:", out_dir, "\n\n")

# ==========================
# Load abundance
# ==========================
abundance_file <- file.path(in_dir, paste0("metag_relab_", rank, "_clean.csv"))
if (!file.exists(abundance_file)) stop("Missing abundance file: ", abundance_file)

abund_df <- readr::read_csv(abundance_file, show_col_types = FALSE)
if (!("sample_id" %in% colnames(abund_df))) stop("sample_id column not found")

abund_mat <- abund_df %>% select(-sample_id) %>% as.data.frame()
abund_mat[] <- lapply(abund_mat, function(x) suppressWarnings(as.numeric(x)))
rownames(abund_mat) <- abund_df$sample_id

cat("Loaded:", nrow(abund_mat), "samples,", ncol(abund_mat), "features\n\n")

# ==========================
# Dataset detection
# ==========================
dataset_candidates <- list(
  unmatched = file.path(in_dir, paste0(cohort, "_unmatched_all.csv")),
  matched   = file.path(in_dir, paste0(cohort, "_matched_all.csv")),
  subset    = file.path(in_dir, paste0(cohort, "_subset_metag_metab_available.csv"))
)

dataset_files <- dataset_candidates[file.exists(unlist(dataset_candidates))]
if (length(dataset_files) == 0) {
  dataset_files <- list(all = NA)
}

# ==========================
# Function
# ==========================
compute_distribution <- function(mat, dataset_name) {
  
  if (nrow(mat) == 0 || ncol(mat) == 0) {
    warning("Skipping empty dataset:", dataset_name)
    return(invisible(NULL))
  }
  
  df <- data.frame(
    taxa = colnames(mat),
    mean = colMeans(mat, na.rm = TRUE),
    median = apply(mat, 2, median, na.rm = TRUE),
    zero_prop = colMeans(mat == 0, na.rm = TRUE),
    skewness = apply(mat, 2, moments::skewness, na.rm = TRUE),
    log10_mean = colMeans(log10(mat + pseudo), na.rm = TRUE),
    log10_skewness = apply(log10(mat + pseudo), 2, moments::skewness, na.rm = TRUE)
  )
  
  # ==== filenames with cohort + rank ====
  prefix <- paste0(cohort, "_", rank, "_", dataset_name)
  
  readr::write_csv(df,
                   file.path(out_dir, paste0("distribution_summary_", prefix, ".csv"))
  )
  
  p1 <- ggplot(df, aes(x = zero_prop)) +
    geom_histogram(bins = 40) +
    theme_minimal() +
    labs(title = paste("Zero proportion:", dataset_name))
  
  ggsave(
    file.path(out_dir, paste0("hist_zero_prop_", prefix, ".png")),
    p1, width = 6, height = 4, dpi = 300
  )
  
  p2 <- ggplot(df, aes(x = skewness)) +
    geom_histogram(bins = 40) +
    theme_minimal() +
    labs(title = paste("Skewness:", dataset_name))
  
  ggsave(
    file.path(out_dir, paste0("hist_skewness_", prefix, ".png")),
    p2, width = 6, height = 4, dpi = 300
  )
  
  cat("Processed:", dataset_name,
      "| samples:", nrow(mat),
      "| features:", ncol(mat), "\n")
}

# ==========================
# Run
# ==========================
for (name in names(dataset_files)) {
  
  if (name == "all") {
    sub_mat <- abund_mat
  } else {
    df_ids <- readr::read_csv(dataset_files[[name]], show_col_types = FALSE)
    if (!("sample_id" %in% colnames(df_ids))) stop("sample_id missing in dataset file")
    sub_mat <- abund_mat[rownames(abund_mat) %in% df_ids$sample_id, , drop = FALSE]
  }
  
  compute_distribution(sub_mat, name)
}

# ==========================
# Provenance
# ==========================
writeLines(
  c(
    paste("timestamp:", Sys.time()),
    paste("command:", paste(commandArgs(), collapse = " ")),
    paste("cohort:", cohort),
    paste("rank:", rank)
  ),
  file.path(out_dir, paste0("run_info_", cohort, "_", rank, ".txt"))
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, paste0("sessionInfo_", cohort, "_", rank, ".txt"))
)

cat("\nDone. Results in:", out_dir, "\n")