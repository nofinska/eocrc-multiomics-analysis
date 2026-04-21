#!/usr/bin/env Rscript
# Clean MetaPhlAn4 relative abundance table and split by rank
# Parses clade_name column to extract features at each taxonomic rank (kingdom through strain)
# and transposes to samples x features format with sample_id as first column

suppressPackageStartupMessages({
  library(here)
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(key, default = NULL) {
  if (length(args) == 0) return(default)
  if (!(key %in% args)) return(default)
  i <- match(key, args)
  if (is.na(i) || i == length(args)) return(default)
  args[i + 1]
}

# CLI: Rscript clean_metag_relab_by_rank.R <cohort>
# or:  Rscript clean_metag_relab_by_rank.R --cohort japan [--input <path>] [--out_dir <dir>]
cohort <- if (length(args) >= 1 && !startsWith(args[1], "--")) {
  tolower(args[1])
} else {
  tolower(get_arg("--cohort", ""))
}

if (!cohort %in% c("japan", "china")) {
  stop(
    "Usage:\n",
    "  Rscript scripts/00_preprocessing/clean_metag_relab_by_rank.R <cohort>\n",
    "or\n",
    "  Rscript scripts/00_preprocessing/clean_metag_relab_by_rank.R --cohort <japan|china> [--input <path>] [--out_dir <dir>]\n"
  )
}

cohort_title <- ifelse(cohort == "japan", "Japan", "China")

# ---- paths ----
input_default  <- here::here("data", "raw", paste0("metaphlan4_fixed_relab_", cohort, ".tsv"))
outdir_default <- here::here("data", "processed", cohort_title)

input_path <- get_arg("--input", input_default)
out_dir    <- get_arg("--out_dir", outdir_default)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Replace NAs with 0 and strip rank prefix (e.g., "g__" from genus names)
replace_na_with_zero <- TRUE
remove_rank_prefix   <- TRUE

# Load data
if (!file.exists(input_path)) stop("Input not found: ", input_path)

mpa <- readr::read_tsv(
  input_path,
  comment = "#",
  show_col_types = FALSE
)

if (!"clade_name" %in% names(mpa)) stop("Input table must contain 'clade_name'.")

sample_cols <- setdiff(names(mpa), "clade_name")
if (length(sample_cols) == 0) stop("No sample columns detected.")
if (anyDuplicated(sample_cols) > 0) stop("Duplicated sample IDs in MetaPhlAn columns.")

terminal_label <- function(x) {
  ifelse(str_detect(x, "\\|"), sub(".*\\|", "", x), x)
}

rank_patterns <- list(
  kingdom = "k__",
  phylum  = "p__",
  class   = "c__",
  order   = "o__",
  family  = "f__",
  genus   = "g__",
  species = "s__",
  strain  = "t__"
)

build_rank_table <- function(df, rank_prefix) {
  # Filter to features at specified rank, remove prefix, ensure uniqueness
  df2 <- df %>%
    mutate(feature = terminal_label(clade_name)) %>%
    filter(str_starts(feature, rank_prefix)) %>%
    mutate(
      feature = if (remove_rank_prefix)
        str_replace(feature, paste0("^", rank_prefix), "")
      else feature,
      feature = make.unique(feature)
    ) %>%
    select(feature, all_of(sample_cols))

  if (nrow(df2) == 0) return(NULL)

  # Prepare features x samples matrix
  mat <- df2 %>%
    column_to_rownames("feature") %>%
    as.matrix()

  # Transpose to samples x features
  out <- as.data.frame(t(mat), stringsAsFactors = FALSE) %>%
    rownames_to_column("sample_id")

  # Convert to numeric, handling any parsing issues
  out[-1] <- lapply(out[-1], function(x) suppressWarnings(as.numeric(x)))

  if (replace_na_with_zero) {
    for (j in 2:ncol(out)) out[[j]][is.na(out[[j]])] <- 0
  }

  if (anyDuplicated(out$sample_id) > 0) stop("Duplicated sample_id detected after transpose.")
  out
}

qc_lines <- c(
  paste0("Cohort: ", cohort),
  paste0("Input: ", input_path),
  paste0("Output dir: ", out_dir),
  paste0("Samples (columns) in input: ", length(sample_cols)),
  ""
)

for (rk in names(rank_patterns)) {
  tbl <- build_rank_table(mpa, rank_patterns[[rk]])
  
  if (is.null(tbl)) {
    qc_lines <- c(qc_lines, paste0(rk, ": not found"))
    next
  }
  
  out_file <- file.path(out_dir, paste0("metag_relab_", rk, "_clean.csv"))
  readr::write_csv(tbl, out_file)
  
  qc_lines <- c(
    qc_lines,
    paste0(rk, ": ", basename(out_file)),
    paste0("  samples = ", nrow(tbl), ", features = ", ncol(tbl) - 1)
  )
}

qc_file <- file.path(out_dir, "metag_relab_by_rank_qc.txt")
writeLines(qc_lines, qc_file)

message("Done. Outputs saved in: ", out_dir)
message("QC file: ", qc_file)