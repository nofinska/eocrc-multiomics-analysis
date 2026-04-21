#!/usr/bin/env Rscript
# Run 1:ratio propensity score matching on Japan metadata
# Compares case vs. control within age groups using age and sex as covariates
# Generates matched datasets, balance diagnostics, and Love plots

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(MatchIt)
  library(cobalt)
  library(ggplot2)
  library(tibble)
})

# Defaults
META_DEFAULT <- "data/raw/metadata_japan.csv"
OUTDIR_ALL_DEFAULT  <- "results/01_matching"
OUTDIR_PREP_DEFAULT <- "data/processed/japan"

METHOD_DEFAULT <- "optimal"
RATIO_DEFAULT  <- 2
SEED_DEFAULT   <- 1

# Parse CLI arguments
meta_path    <- META_DEFAULT
outdir_all   <- OUTDIR_ALL_DEFAULT
outdir_prep  <- OUTDIR_PREP_DEFAULT
method       <- METHOD_DEFAULT
ratio        <- RATIO_DEFAULT
seed         <- SEED_DEFAULT

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  get_arg <- function(key, default = NULL) {
    if (!(key %in% args)) return(default)
    i <- match(key, args)
    if (i == length(args)) return(default)
    args[i + 1]
  }
  meta_path   <- get_arg("--meta", META_DEFAULT)
  outdir_all  <- get_arg("--outdir_all", OUTDIR_ALL_DEFAULT)
  outdir_prep <- get_arg("--outdir_prep", OUTDIR_PREP_DEFAULT)
  method      <- get_arg("--method", METHOD_DEFAULT)
  ratio       <- as.integer(get_arg("--ratio", as.character(RATIO_DEFAULT)))
  seed        <- as.integer(get_arg("--seed", as.character(SEED_DEFAULT)))
}

set.seed(seed)

dir.create(outdir_all,  recursive = TRUE, showWarnings = FALSE)
dir.create(outdir_prep, recursive = TRUE, showWarnings = FALSE)

# Load metadata
meta <- readr::read_csv(meta_path, show_col_types = FALSE)

required_cols <- c("sample_id", "age", "sex", "groups", "age_groups")
missing_cols <- setdiff(required_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

meta2 <- meta %>%
  dplyr::mutate(
    age = as.numeric(age),
    sex = as.factor(sex),
    groups = as.factor(groups),
    age_groups = as.factor(age_groups)
  ) %>%
  dplyr::filter(!is.na(sample_id), !is.na(age), !is.na(sex), !is.na(groups), !is.na(age_groups))

# Helper to count samples by age group

count_by_age_groups <- function(df, label, stage) {
  df %>%
    dplyr::count(age_groups, name = "n") %>%
    dplyr::mutate(pair = label, dataset = stage) %>%
    dplyr::select(pair, dataset, age_groups, n)
}

counts_all <- list()
unmatched_list <- list()
matched_list   <- list()

run_pair_matching <- function(df, case_age_group, ctrl_age_group, label) {

  sub <- df %>%
    dplyr::filter(age_groups %in% c(case_age_group, ctrl_age_group)) %>%
    dplyr::mutate(
      treat = ifelse(age_groups == ctrl_age_group, 1L, 0L)
    )

  if (nrow(sub) == 0) stop("No rows found for pair: ", label)

  # Save unmatched data
  readr::write_csv(sub, file.path(outdir_all, paste0("japan_unmatched_", label, ".csv")))
  unmatched_list[[label]] <<- sub
  counts_all[[paste0(label, "_before")]] <<- count_by_age_groups(sub, label, "before_matching")

  # Run matching
  m.out <- MatchIt::matchit(
    treat ~ age + sex,
    data = sub,
    method = method,
    distance = "glm",
    ratio = ratio
  )

  matched <- MatchIt::match.data(m.out)

  # Save matched data
  readr::write_csv(matched, file.path(outdir_all, paste0("japan_matched_", label, ".csv")))
  matched_list[[label]] <<- matched
  counts_all[[paste0(label, "_after")]] <<- count_by_age_groups(matched, label, "after_matching")

  # Save balance diagnostics
  bal <- cobalt::bal.tab(m.out, un = TRUE, m.threshold = 0.1)
  bal_df <- as.data.frame(bal$Balance) %>% tibble::rownames_to_column("term")
  readr::write_csv(bal_df, file.path(outdir_all, paste0("japan_balance_", label, ".csv")))

  # Save Love plot (absolute standardized mean differences)
  p <- cobalt::love.plot(
    m.out, stats = "mean.diffs", abs = TRUE,
    thresholds = c(m = 0.1), var.order = "unadjusted"
  ) +
    ggplot2::ggtitle(paste0("Balance: ", label)) +
    ggplot2::theme_bw()

  ggplot2::ggsave(
    filename = file.path(outdir_all, paste0("japan_loveplot_", label, ".png")),
    plot = p, width = 7, height = 5, dpi = 300
  )

  message("Finished: ", label, " | unmatched n=", nrow(sub), " | matched n=", nrow(matched))
}

# Run matching for both pairs
run_pair_matching(meta2, "eoCRC", "yHC", "eoCRC_vs_yHC")
run_pair_matching(meta2, "loCRC", "oHC", "loCRC_vs_oHC")

# Save counts summary
counts_df <- dplyr::bind_rows(counts_all) %>%
  dplyr::arrange(pair, dataset, age_groups)
readr::write_csv(counts_df, file.path(outdir_all, "japan_counts_before_after_matching.csv"))

# Combine all pairs
unmatched_all <- dplyr::bind_rows(unmatched_list)
matched_all   <- dplyr::bind_rows(matched_list)

readr::write_csv(unmatched_all, file.path(outdir_all, "japan_unmatched_all.csv"))
readr::write_csv(matched_all,   file.path(outdir_all, "japan_matched_all.csv"))

# Save for downstream analysis
readr::write_csv(unmatched_all, file.path(outdir_prep, "japan_unmatched_all.csv"))
readr::write_csv(matched_all,   file.path(outdir_prep, "japan_matched_all.csv"))

message("Matching complete.")
message("Outputs saved in: ", outdir_all)
message("Preprocessed data saved in: ", outdir_prep)