#!/usr/bin/env Rscript
# Merges per-pair MWU CSVs into wide summary tables, one per test direction
# (two-sided, one-sided greater, one-sided less) for both age and stage comparisons.
# Outputs .xlsx (for inspection) and .csv (for downstream plotting scripts).
#
# Run from the project root:
#   Rscript scripts/04_statistics/02_merge_mwu_results.R \
#     --dataset metag --rank species --cohort japan --layer matched
#
#   Rscript scripts/04_statistics/02_merge_mwu_results.R \
#     --dataset metag --rank species --run_all

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(stringr)
  library(purrr)
  library(tibble)
  library(writexl)
})

# FDR columns are included by default; pass --no_fdr to omit them.
option_list <- list(
  make_option("--dataset",      type = "character", default = "metag",
              help = "Dataset: metag | ko | metab | virulence [default: metag]"),
  make_option("--rank",         type = "character", default = NA_character_,
              help = "Taxonomic rank / feature label [default: species]"),
  make_option("--label",        type = "character", default = NA_character_,
              help = "Alias for --rank (backwards compatibility)"),
  make_option("--run_all",      action = "store_true", default = FALSE,
              help = "Run all cohort/layer combinations"),
  make_option("--no_fdr",       action = "store_true", default = FALSE,
              help = "Exclude FDR columns from output [default: include FDR]"),
  make_option("--input_dir",    type = "character", default = NA_character_,
              help = "Path to MWU results dir (required if not --run_all)"),
  make_option("--cohort",       type = "character", default = NA_character_,
              help = "Cohort: japan | china (required if not --run_all)"),
  make_option("--layer",        type = "character", default = NA_character_,
              help = "Layer: unmatched | matched | subset (required if not --run_all)"),
  make_option("--project_root", type = "character", default = NA_character_,
              help = "Absolute path to project root (optional; sets working dir)")
)

opt <- parse_args(OptionParser(option_list = option_list))

# --label is an alias for --rank (kept for backwards compatibility); --rank takes priority
rank_arg <- if (!is.na(opt$rank))  opt$rank  else
  if (!is.na(opt$label)) opt$label else
    "species"

include_fdr <- !opt$no_fdr

# Set working directory if --project_root provided
if (!is.na(opt$project_root) && nzchar(opt$project_root)) {
  if (!dir.exists(opt$project_root))
    stop("--project_root does not exist: ", opt$project_root, call. = FALSE)
  setwd(opt$project_root)
  message("Working directory set to: ", opt$project_root)
}

# Pair definitions — must match pair_name values produced by 01_mwu_universal.R exactly
age_order <- c(
  "eoCRC_vs_yHC",
  "loCRC_vs_oHC",
  "yHC_vs_oHC",
  "eoCRC_vs_loCRC"
)

stage_order <- c(
  "eoCRC_S0_vs_yHC",
  "eoCRC_SI_II_vs_yHC",
  "eoCRC_SIII_IV_vs_yHC",
  "loCRC_S0_vs_oHC",
  "loCRC_SI_II_vs_oHC",
  "loCRC_SIII_IV_vs_oHC"
)

allowed_pairs_japan <- c(age_order, stage_order)
allowed_pairs_china <- age_order   # china has no stage data

# Helper functions
stop2 <- function(...) stop(paste0(...), call. = FALSE)

reduce_full_join <- function(dfs) {
  if (length(dfs) == 0) return(tibble(feature = character()))
  reduce(dfs, ~ full_join(.x, .y, by = "feature"))
}

# Parse the pair name from the MWU output filename.
# Expected filename pattern:
#   mwu_{dataset}_{cohort}_{rank}_{layer}_{pair_name}.csv
extract_pair <- function(path, dataset, cohort, rank, layer) {
  fn     <- sub("\\.csv$", "", basename(path))
  prefix <- paste0("mwu_", dataset, "_", cohort, "_", rank, "_", layer, "_")
  if (!startsWith(fn, prefix))
    stop2("Unexpected filename, cannot parse pair: ", basename(path),
          "\n  Expected prefix: ", prefix)
  pair <- substr(fn, nchar(prefix) + 1, nchar(fn))
  if (is.na(pair) || pair == "")
    stop2("Parsed empty pair name from filename: ", basename(path))
  pair
}

pair_category <- function(label) {
  if (is.na(label))           return("other")
  if (label %in% age_order)   return("age")
  if (label %in% stage_order) return("stage")
  return("other")
}

# Order output columns as: p_{pair}, [fdr_{pair}], cliff_{pair}
# Cliff's delta is always included regardless of the --no_fdr flag.
order_columns <- function(df, desired_order, include_fdr = TRUE) {
  if (nrow(df) == 0 && !"feature" %in% names(df))
    return(tibble(feature = character()))
  
  pcols <- grep("^p_", names(df), value = TRUE)
  labs  <- unique(sub("^p_", "", pcols))
  ord   <- c(desired_order[desired_order %in% labs], setdiff(labs, desired_order))
  
  cols <- c()
  for (lab in ord) {
    cols <- c(cols, paste0("p_", lab))
    if (include_fdr) cols <- c(cols, paste0("fdr_", lab))
    cols <- c(cols, paste0("cliff_", lab))   # always included
  }
  
  df %>% select(all_of(c("feature", intersect(cols, names(df)))))
}

# Build wide summary table for one test direction (two | greater | less)
build_summary <- function(mwu_items, type, desired_order, include_fdr = TRUE) {
  if (length(mwu_items) == 0)
    return(tibble(feature = character()))
  
  dfs <- map(mwu_items, function(x) {
    df  <- x$df
    lab <- x$label
    
    # Handle both cliffs_delta (new) and cliff_delta (old) column names
    cliff_col <- if ("cliffs_delta" %in% names(df)) "cliffs_delta" else
      if ("cliff_delta"  %in% names(df)) "cliff_delta"  else
        stop2("Missing cliffs_delta / cliff_delta column for pair: ", lab)
    
    p_col   <- switch(type, two = "p_two", greater = "p_greater", less = "p_less",
                      stop2("Unknown type: ", type))
    fdr_col <- switch(type, two = "fdr_two", greater = "fdr_greater", less = "fdr_less")
    
    need <- c("feature", p_col, cliff_col)
    if (include_fdr) need <- c(need, fdr_col)
    
    missing <- setdiff(need, names(df))
    if (length(missing) > 0)
      stop2("Missing columns in ", type, " file for pair '", lab, "': ",
            paste(missing, collapse = ", "))
    
    out <- df %>%
      select(all_of(need)) %>%
      rename(!!paste0("p_",     lab) := all_of(p_col),
             !!paste0("cliff_", lab) := all_of(cliff_col))
    
    if (include_fdr)
      out <- out %>% rename(!!paste0("fdr_", lab) := all_of(fdr_col))
    
    out
  })
  
  merged <- reduce_full_join(dfs)
  order_columns(merged, desired_order, include_fdr = include_fdr)
}

# Main function: process one input directory and write summary files
run_one_dir <- function(input_dir, dataset, rank, cohort, layer,
                        include_fdr = TRUE) {
  
  files <- list.files(input_dir, pattern = "^mwu_.*\\.csv$", full.names = TRUE)
  
  if (length(files) == 0) {
    message("  [skip] No MWU files found in: ", input_dir)
    return(invisible(NULL))
  }
  
  # Parse pair names from filenames
  pairs <- map_chr(files, extract_pair,
                   dataset = dataset, cohort = cohort,
                   rank = rank, layer = layer)
  
  # Validate pair names
  allowed_pairs <- if (cohort == "china") allowed_pairs_china else allowed_pairs_japan
  invalid <- setdiff(unique(pairs), allowed_pairs)
  if (length(invalid) > 0)
    stop2("Unrecognised pair labels in ", input_dir, ": ",
          paste(invalid, collapse = ", "),
          "\n  Allowed: ", paste(allowed_pairs, collapse = ", "))
  
  # Load all CSVs
  mwu_list <- map2(files, pairs, function(f, p) {
    df <- read_csv(f, show_col_types = FALSE)
    list(df = df, label = p, category = pair_category(p), file = basename(f))
  })
  
  age_items   <- keep(mwu_list, ~ .x$category == "age")
  stage_items <- keep(mwu_list, ~ .x$category == "stage")
  
  message("\n  Cohort: ", cohort, " | Layer: ", layer,
          " | Age pairs: ", length(age_items),
          " | Stage pairs: ", length(stage_items))
  
  # Build summaries for all three test types
  sum_two_age     <- build_summary(age_items,   "two",     age_order,   include_fdr)
  sum_greater_age <- build_summary(age_items,   "greater", age_order,   include_fdr)
  sum_less_age    <- build_summary(age_items,   "less",    age_order,   include_fdr)
  
  sum_two_stage     <- build_summary(stage_items, "two",     stage_order, include_fdr)
  sum_greater_stage <- build_summary(stage_items, "greater", stage_order, include_fdr)
  sum_less_stage    <- build_summary(stage_items, "less",    stage_order, include_fdr)
  
  # Output directory
  out_dir <- file.path("results/03_statistics", cohort,
                       "02_summary", dataset, rank, layer)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  stem <- function(type, category)
    paste0("summary_", type, "_", category, "_", dataset, "_", cohort, "_", rank, "_", layer)

  # Write age summaries (.xlsx for inspection, .csv for downstream scripts)
  write_xlsx(list(summary = sum_two_age),     file.path(out_dir, paste0(stem("two_sided",       "age"), ".xlsx")))
  write_csv(sum_two_age,                      file.path(out_dir, paste0(stem("two_sided",       "age"), ".csv")))
  
  write_xlsx(list(summary = sum_greater_age), file.path(out_dir, paste0(stem("onesided_greater","age"), ".xlsx")))
  write_csv(sum_greater_age,                  file.path(out_dir, paste0(stem("onesided_greater","age"), ".csv")))
  
  write_xlsx(list(summary = sum_less_age),    file.path(out_dir, paste0(stem("onesided_less",   "age"), ".xlsx")))
  write_csv(sum_less_age,                     file.path(out_dir, paste0(stem("onesided_less",   "age"), ".csv")))
  
  # Write stage summaries (Japan only)
  if (cohort != "china") {
    write_xlsx(list(summary = sum_two_stage),     file.path(out_dir, paste0(stem("two_sided",       "stage"), ".xlsx")))
    write_csv(sum_two_stage,                      file.path(out_dir, paste0(stem("two_sided",       "stage"), ".csv")))
    
    write_xlsx(list(summary = sum_greater_stage), file.path(out_dir, paste0(stem("onesided_greater","stage"), ".xlsx")))
    write_csv(sum_greater_stage,                  file.path(out_dir, paste0(stem("onesided_greater","stage"), ".csv")))
    
    write_xlsx(list(summary = sum_less_stage),    file.path(out_dir, paste0(stem("onesided_less",   "stage"), ".xlsx")))
    write_csv(sum_less_stage,                     file.path(out_dir, paste0(stem("onesided_less",   "stage"), ".csv")))
  }
  
  # Save run log and session info
  writeLines(
    c(
      paste("timestamp    :", Sys.time()),
      paste("cohort       :", cohort),
      paste("layer        :", layer),
      paste("dataset      :", dataset),
      paste("rank         :", rank),
      paste("include_fdr  :", include_fdr),
      paste("input_dir    :", input_dir),
      paste("out_dir      :", out_dir),
      paste("n_age_pairs  :", length(age_items)),
      paste("n_stage_pairs:", length(stage_items)),
      paste("files        :", paste(basename(files), collapse = ", "))
    ),
    file.path(out_dir,
              paste0("run_info_merge_", dataset, "_", cohort, "_", rank, "_", layer, ".txt"))
  )
  
  writeLines(
    capture.output(sessionInfo()),
    file.path(out_dir,
              paste0("sessionInfo_merge_", dataset, "_", cohort, "_", rank, "_", layer, ".txt"))
  )
  
  message("  Saved to: ", out_dir)
  invisible(out_dir)
}

# Dispatch: run all combinations or a single directory
if (opt$run_all) {
  
  jobs <- tribble(
    ~cohort,  ~layer,
    "japan",  "unmatched",
    "japan",  "matched",
    "japan",  "subset",
    "china",  "unmatched"
  )
  
  for (i in seq_len(nrow(jobs))) {
    cohort <- jobs$cohort[i]
    layer  <- jobs$layer[i]
    
    input_dir <- file.path("results/03_statistics", cohort,
                           "01_mwu", opt$dataset, rank_arg, layer)
    
    if (!dir.exists(input_dir)) {
      message("  [skip] Directory not found: ", input_dir)
      next
    }
    
    run_one_dir(
      input_dir   = input_dir,
      dataset     = opt$dataset,
      rank        = rank_arg,
      cohort      = cohort,
      layer       = layer,
      include_fdr = include_fdr
    )
  }
  
} else {
  
  if (is.na(opt$input_dir)) stop2("--input_dir is required when not using --run_all")
  if (is.na(opt$cohort))    stop2("--cohort is required when not using --run_all")
  if (is.na(opt$layer))     stop2("--layer is required when not using --run_all")
  
  run_one_dir(
    input_dir   = opt$input_dir,
    dataset     = opt$dataset,
    rank        = rank_arg,
    cohort      = opt$cohort,
    layer       = opt$layer,
    include_fdr = include_fdr
  )
}

message("\nAll summaries completed.")