#!/usr/bin/env Rscript
# Subset to samples with both metagenome and metabolome data
# Check covariate balance (age, sex) within each case-control pair before matching

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(cobalt)
  library(tibble)
})

# Defaults
META_DEFAULT <- "data/processed/japan/japan_unmatched_all.csv"

OUTDIR_DATA_DEFAULT <- "data/processed/japan"
OUTDIR_RES_DEFAULT  <- "results/01_matching"

# Parse arguments
args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(key, default = NULL) {
  if (length(args) == 0) return(default)
  if (!(key %in% args)) return(default)
  i <- match(key, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

meta_path   <- get_arg("--meta", META_DEFAULT)
outdir_data <- get_arg("--outdir_data", OUTDIR_DATA_DEFAULT)
outdir_res  <- get_arg("--outdir_res", OUTDIR_RES_DEFAULT)

dir.create(outdir_data, recursive = TRUE, showWarnings = FALSE)
dir.create(outdir_res,  recursive = TRUE, showWarnings = FALSE)

# Load metadata
meta <- readr::read_csv(meta_path, show_col_types = FALSE)

required_cols <- c(
  "sample_id", "age", "sex", "age_groups",
  "metagenome_run_id", "metabolome_run_id"
)

missing_cols <- setdiff(required_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

meta <- meta %>%
  dplyr::mutate(
    age = as.numeric(age),
    sex = as.factor(sex),
    age_groups = as.factor(age_groups)
  )

# Create subset with both metagenome and metabolome data
meta_subset <- meta %>%
  dplyr::filter(
    !is.na(metagenome_run_id),
    metagenome_run_id != "-",
    !is.na(metabolome_run_id),
    metabolome_run_id != "-"
  )

readr::write_csv(
  meta_subset,
  file.path(outdir_data, "japan_subset_metag_metab_available.csv")
)

# Save sample counts by age group
counts <- meta_subset %>% dplyr::count(age_groups, name = "n")

readr::write_csv(
  counts,
  file.path(outdir_res, "japan_subset_counts_by_age_groups.csv")
)

# Check balance before matching (unadjusted)
check_balance <- function(df, case_group, ctrl_group, label) {
  sub <- df %>%
    dplyr::filter(age_groups %in% c(case_group, ctrl_group)) %>%
    dplyr::mutate(treat = ifelse(age_groups == case_group, 1, 0))

  if (nrow(sub) == 0) {
    stop("No rows found for pair: ", label)
  }

  # Calculate balance statistics
  bal <- cobalt::bal.tab(
    treat ~ age + sex,
    data = sub,
    estimand = "ATT"
  )

  bal_df <- as.data.frame(bal$Balance) %>%
    tibble::rownames_to_column("variable") %>%
    dplyr::mutate(pair = label)

  readr::write_csv(
    bal_df,
    file.path(outdir_res, paste0("japan_subset_balance_", label, ".csv"))
  )

  message("Checked balance for ", label, " | n=", nrow(sub))
}

check_balance(meta_subset, "eoCRC", "yHC", "eoCRC_vs_yHC")
check_balance(meta_subset, "loCRC", "oHC", "loCRC_vs_oHC")

message("Subset + balance check complete.")
message("Dataset saved in: ", outdir_data)
message("Results saved in: ", outdir_res)