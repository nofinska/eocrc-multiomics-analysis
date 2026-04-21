# Matching (Japan Cohort)

This module performs sample matching and subset selection for downstream analysis.

## Overview

This step includes:

* Propensity score matching using age and sex
* Balance evaluation (standardized mean differences)
* Subset selection of samples with both metagenome and metabolome data

Matching is performed separately for:

* Early-onset CRC vs young healthy controls (eoCRC vs yHC)
* Late-onset CRC vs older healthy controls (loCRC vs oHC)

## Input

data/processed/metadata_clean_japan.csv

Required columns:

* sample_id
* age
* sex
* groups
* age_groups
* metagenome_run_id
* metabolome_run_id

## Scripts

1. scripts/01_matching/01_match_japan_from_metadata.R
   Performs:

   * Propensity score matching using MatchIt
   * Saves unmatched and matched datasets
   * Generates balance tables and love plots
   * Creates combined datasets (young + old)

   Matching parameters:

   * method: optimal
   * ratio: 2
   * covariates: age + sex
   * distance: logistic regression (glm)

2. scriplable
   * Checks balance (age and sex) without matching

3. scripts/01_matching/run_matching.R
   Wrapper script to run all steps sequentially

## How to run

From the project root:

Rscript scripts/01_matching/run_matching.R
