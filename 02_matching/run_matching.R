#!/usr/bin/env Rscript
# Wrapper to run matching pipeline sequentially
# Step 1: Propensity score matching on Japan metadata
# Step 2: Subset to samples with both metagenome and metabolome data, check balance

message("== Matching pipeline start ==")

cmd1 <- "Rscript scripts/01_matching/01_match_japan_from_metadata.R"
cmd2 <- "Rscript scripts/01_matching/02_subset_metag_metab_balance.R"

message("[1/2] Running: ", cmd1)
status1 <- system(cmd1)
if (status1 != 0) stop("Step 1 failed with exit code: ", status1)

message("[2/2] Running: ", cmd2)
status2 <- system(cmd2)
if (status2 != 0) stop("Step 2 failed with exit code: ", status2)

message("== Matching pipeline done ==")
