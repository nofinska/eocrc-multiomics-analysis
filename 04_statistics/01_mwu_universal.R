#!/usr/bin/env Rscript
# Pairwise Mann-Whitney U tests with Cliff's delta effect sizes.
# Covers all four data types: metagenomics, KO, metabolomics, virulence genes.
# Metabolomics and virulence are never filtered; metaG/KO apply abundance + prevalence floors.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(effsize)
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

run_all             <- tolower(get_arg("--run_all",          "false")) == "true"
dataset             <- tolower(get_arg("--dataset",          "metag"))
rank_name           <- tolower(get_arg("--rank",             "species"))
cohort              <- tolower(get_arg("--cohort",           "japan"))
layer               <- tolower(get_arg("--layer",            "unmatched"))
abund_path_cli      <- get_arg("--abund_path",               NA_character_)
abundance_floor     <- suppressWarnings(as.numeric(get_arg("--abundance_floor",  "1e-5")))
prevalence_floor    <- suppressWarnings(as.numeric(get_arg("--prevalence_floor", "0.05")))
per_pair_fdr_method <- get_arg("--fdr_method",               "BH")
out_root            <- get_arg("--out_root",                 "results/03_statistics")

# Validate command-line arguments
valid_datasets <- c("metag", "ko", "metab", "virulence")
if (!dataset %in% valid_datasets)
  stop("--dataset must be one of: ", paste(valid_datasets, collapse = ", "))
if (!is.finite(abundance_floor) || abundance_floor < 0)
  stop("--abundance_floor must be >= 0")
if (!is.finite(prevalence_floor) || prevalence_floor < 0 || prevalence_floor > 1)
  stop("--prevalence_floor must be in [0,1]")
if (!per_pair_fdr_method %in% p.adjust.methods)
  stop("--fdr_method must be one of: ", paste(p.adjust.methods, collapse = ", "))

# Metabolomics and virulence are kept unfiltered — their distributions are
# better handled without a prevalence floor, unlike relative abundance data.
UNFILTERED_DATASETS <- c("metab", "virulence")

# Define which cohort/layer combinations to run
if (run_all) {
  jobs <- tribble(
    ~cohort,  ~layer,
    "japan",  "unmatched",
    "japan",  "matched",
    "japan",  "subset",
    "china",  "unmatched"
  )
} else {
  if (!cohort %in% c("japan", "china"))
    stop("--cohort must be japan or china")
  if (!layer %in% c("unmatched", "matched", "subset"))
    stop("--layer must be unmatched, matched, or subset")
  if (cohort == "china" && layer %in% c("matched", "subset"))
    stop("For china, only --layer unmatched is supported.")
  jobs <- tibble(cohort = cohort, layer = layer)
}

# Helper functions for filtering, formatting, and file path resolution
safe_median_nonzero <- function(x) {
  x_nz <- x[x > 0]
  if (length(x_nz) == 0) return(NA_real_)
  median(x_nz)
}

fmt_direction <- function(delta) {
  dplyr::case_when(
    is.na(delta) ~ NA_character_,
    delta > 0    ~ "positive",
    delta < 0    ~ "negative",
    TRUE         ~ "zero"
  )
}

apply_abundance_floor <- function(m, floor_value) {
  m[m < floor_value] <- 0
  m
}

# Filter features by abundance and prevalence (metag/KO only)
filter_global_by_layer <- function(m, abundance_floor, prevalence_floor) {
  m0   <- apply_abundance_floor(m, abundance_floor)
  prev <- rowMeans(m0 > 0)
  keep <- prev >= prevalence_floor
  m1   <- m0[keep, , drop = FALSE]
  message("  [filter] ", nrow(m0), " → ", nrow(m1),
          " features (prevalence >= ", prevalence_floor, ")")
  list(
    mat               = m1,
    n_features_before = nrow(m0),
    n_features_after  = nrow(m1),
    filtering_applied = TRUE
  )
}

resolve_layer_path <- function(cohort, layer) {
  processed_dir <- file.path("data", "processed", cohort)
  switch(layer,
         unmatched = file.path(processed_dir, paste0(cohort, "_unmatched_all.csv")),
         matched   = file.path(processed_dir, paste0(cohort, "_matched_all.csv")),
         subset    = file.path(processed_dir, paste0(cohort, "_subset_metag_metab_available.csv"))
  )
}

resolve_abund_path <- function(dataset, cohort, rank_name, abund_path_cli) {
  if (!is.na(abund_path_cli) && abund_path_cli != "NA" && nzchar(abund_path_cli))
    return(abund_path_cli)
  switch(dataset,
         metag     = file.path("data", "processed", cohort,
                               paste0("metag_relab_", rank_name, "_clean.csv")),
         ko        = file.path("data", "raw",
                               paste0("ko_relab_", cohort, ".tsv")),
         metab     = file.path("data", "raw",
                               paste0("metabolome_", cohort, ".tsv")),
         virulence = file.path("data", "raw",
                               paste0("virulence_relab_", cohort, ".tsv")),
         stop("Unknown dataset '", dataset, "'. Provide --abund_path explicitly.")
  )
}

# Run MWU for one group pair; returns p-values (two-sided, greater, less) and Cliff's delta
mwu_per_pair <- function(mat_feat_by_sample_layer, groups_named,
                         group1, group2, per_pair_fdr_method) {
  
  groups_named <- groups_named[colnames(mat_feat_by_sample_layer)]
  keep_samples <- names(groups_named)[groups_named %in% c(group1, group2)]
  if (length(keep_samples) < 6) return(NULL)
  
  m   <- mat_feat_by_sample_layer[, keep_samples, drop = FALSE]
  grp <- groups_named[keep_samples]
  n1  <- sum(grp == group1)
  n2  <- sum(grp == group2)
  
  if (n1 < 3 || n2 < 3) {
    message("  [skip] ", group1, " vs ", group2,
            ": too few samples (", n1, " vs ", n2, ").")
    return(NULL)
  }
  
  res <- lapply(rownames(m), function(feat) {
    x1 <- as.numeric(m[feat, grp == group1])
    x2 <- as.numeric(m[feat, grp == group2])
    if (length(x1) < 3 || length(x2) < 3) return(NULL)
    
    p_two  <- suppressWarnings(wilcox.test(x1, x2, alternative = "two.sided", exact = FALSE)$p.value)
    p_gtr  <- suppressWarnings(wilcox.test(x1, x2, alternative = "greater",   exact = FALSE)$p.value)
    p_less <- suppressWarnings(wilcox.test(x1, x2, alternative = "less",      exact = FALSE)$p.value)
    cliff  <- suppressWarnings(as.numeric(effsize::cliff.delta(x1, x2)$estimate))
    
    tibble(
      feature               = feat,
      group1                = group1,
      group2                = group2,
      n_group1              = length(x1),
      n_group2              = length(x2),
      n_present_group1      = sum(x1 > 0),
      n_present_group2      = sum(x2 > 0),
      prev_group1           = mean(x1 > 0),
      prev_group2           = mean(x2 > 0),
      median_group1         = median(x1),
      median_group2         = median(x2),
      median_nonzero_group1 = safe_median_nonzero(x1),
      median_nonzero_group2 = safe_median_nonzero(x2),
      cliffs_delta          = cliff,
      p_two                 = p_two,
      p_greater             = p_gtr,
      p_less                = p_less
    )
  })
  
  out <- bind_rows(res)
  if (nrow(out) == 0) return(NULL)
  
  out %>%
    mutate(
      fdr_two     = p.adjust(p_two,     method = per_pair_fdr_method),
      fdr_greater = p.adjust(p_greater, method = per_pair_fdr_method),
      fdr_less    = p.adjust(p_less,    method = per_pair_fdr_method),
      direction   = fmt_direction(cliffs_delta)
    ) %>%
    arrange(fdr_two, p_two, desc(abs(cliffs_delta)))
}

# Run MWU for a named pair and write CSV output
run_and_save <- function(pair_name, group_var, g1, g2,
                         groups_named, mat_layer, out_dir,
                         dataset, cohort, rank_name, layer,
                         per_pair_fdr_method) {
  
  if (!(g1 %in% groups_named && g2 %in% groups_named)) {
    message("  [skip] ", pair_name, ": missing group(s) in '", group_var, "'.")
    return(invisible(NULL))
  }
  
  message("  Running : ", cohort, " | ", dataset, " | ", rank_name,
          " | ", layer, " | ", pair_name)
  
  res <- mwu_per_pair(mat_layer, groups_named, g1, g2, per_pair_fdr_method)
  
  if (is.null(res) || nrow(res) == 0) {
    message("  [skip] ", pair_name, ": no valid features.")
    return(invisible(NULL))
  }
  
  out_file <- file.path(out_dir,
                        paste0("mwu_", dataset, "_", cohort, "_", rank_name,
                               "_", layer, "_", pair_name, ".csv"))
  write_csv(res, out_file)
  message("  Saved   : ", out_file)
  invisible(out_file)
}

# Age-group pairs to test (same across all datasets and cohorts)
comparisons_age <- tribble(
  ~pair_name,         ~group1,  ~group2,
  "eoCRC_vs_yHC",     "eoCRC",  "yHC",
  "loCRC_vs_oHC",     "loCRC",  "oHC",
  "yHC_vs_oHC",       "yHC",    "oHC",
  "eoCRC_vs_loCRC",   "eoCRC",  "loCRC"
)

# Process each cohort/layer combination
for (job_i in seq_len(nrow(jobs))) {
  cohort <- jobs$cohort[job_i]
  layer  <- jobs$layer[job_i]
  
  layer_path <- resolve_layer_path(cohort, layer)
  abund_path <- resolve_abund_path(dataset, cohort, rank_name, abund_path_cli)
  
  if (!file.exists(layer_path)) stop("Metadata file not found: ", layer_path)
  if (!file.exists(abund_path)) stop("Abundance file not found: ", abund_path)
  
  out_dir <- file.path(out_root, cohort, "01_mwu", dataset, rank_name, layer)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  do_filter <- !dataset %in% UNFILTERED_DATASETS
  
  cat("\n========================================\n")
  cat("cohort           :", cohort,              "\n")
  cat("layer            :", layer,               "\n")
  cat("dataset          :", dataset,             "\n")
  cat("rank             :", rank_name,           "\n")
  if (do_filter) {
    cat("abundance_floor  :", abundance_floor,   "\n")
    cat("prevalence_floor :", prevalence_floor,  "\n")
  } else {
    cat("filtering        : NONE —", dataset, "is unfiltered by design\n")
  }
  cat("fdr_method       :", per_pair_fdr_method, "\n")
  cat("abund_path       :", abund_path,          "\n")
  cat("meta_path        :", layer_path,          "\n")
  cat("out_dir          :", out_dir,             "\n")
  cat("========================================\n\n")
  
  # Load metadata
  meta <- read_csv(layer_path, show_col_types = FALSE)
  names(meta) <- trimws(names(meta))
  if (!"sample_id" %in% names(meta)) stop("Metadata must contain 'sample_id'")
  if (!"groups"    %in% names(meta)) stop("Metadata must contain 'groups'")
  
  meta <- meta %>%
    mutate(sample_id = trimws(as.character(sample_id)),
           groups    = as.character(groups))
  
  has_age_groups <- "age_groups" %in% names(meta)
  if (has_age_groups)
    meta <- meta %>% mutate(age_groups = as.character(age_groups))
  
  has_stage <- cohort == "japan" && "stage" %in% names(meta)
  if (has_stage) {
    meta <- meta %>%
      mutate(stage = case_when(
        stage == "Stage_0"      ~ "S0",
        stage == "Stage_I_II"   ~ "SI_II",
        stage == "Stage_III_IV" ~ "SIII_IV",
        stage == "Normal"       ~ "Normal",
        TRUE                    ~ NA_character_
      ))
  }
  
  # Load abundance data
  delim_char <- if (grepl("\\.tsv$", abund_path, ignore.case = TRUE)) "\t" else ","
  ab <- read_delim(abund_path, delim = delim_char,
                   show_col_types = FALSE, progress = FALSE)
  if (!"sample_id" %in% names(ab)) stop("Abundance table must contain 'sample_id'")
  
  ab <- ab %>%
    select(-any_of(c("metagenome_run_id", "run_id"))) %>%
    mutate(sample_id = trimws(as.character(sample_id)))
  
  # Keep overlapping samples
  common <- intersect(meta$sample_id, ab$sample_id)
  if (length(common) < 10)
    stop("Too few overlapping samples (n=", length(common), ")")
  
  meta2 <- meta %>% filter(sample_id %in% common) %>% arrange(sample_id)
  ab2   <- ab   %>% filter(sample_id %in% common) %>% arrange(sample_id)
  stopifnot(all(meta2$sample_id == ab2$sample_id))
  
  # Build feature matrix (features by samples)
  feat_df      <- ab2 %>% select(-sample_id)
  feat_df[]    <- lapply(feat_df, function(x) suppressWarnings(as.numeric(x)))
  mat          <- t(as.matrix(feat_df))
  mat[is.na(mat)] <- 0
  colnames(mat) <- meta2$sample_id
  
  # Apply filtering if requested
  if (do_filter) {
    fg        <- filter_global_by_layer(mat, abundance_floor, prevalence_floor)
    mat_layer <- fg$mat
  } else {
    message("  [filter] Skipping — '", dataset, "' is unfiltered by design.")
    mat_layer <- mat
    fg <- list(filtering_applied = FALSE,
               n_features_before = nrow(mat),
               n_features_after  = nrow(mat))
  }
  
  if (nrow(mat_layer) < 1) stop("No features remained after filtering.")
  
  # Save filtering results
  write_csv(
    tibble(
      cohort            = cohort,
      dataset           = dataset,
      rank              = rank_name,
      layer             = layer,
      filtering_applied = fg$filtering_applied,
      abundance_floor   = if (do_filter) abundance_floor  else NA_real_,
      prevalence_floor  = if (do_filter) prevalence_floor else NA_real_,
      n_samples         = ncol(mat),
      n_features_before = fg$n_features_before,
      n_features_after  = fg$n_features_after
    ),
    file.path(out_dir,
              paste0("filtering_summary_layer_", dataset, "_",
                     cohort, "_", rank_name, "_", layer, ".csv"))
  )
  
  # Run age-group comparisons
  if (has_age_groups) {
    groups_named <- setNames(meta2$age_groups, meta2$sample_id)
    for (i in seq_len(nrow(comparisons_age))) {
      run_and_save(
        pair_name           = comparisons_age$pair_name[i],
        group_var           = "age_groups",
        g1                  = comparisons_age$group1[i],
        g2                  = comparisons_age$group2[i],
        groups_named        = groups_named,
        mat_layer           = mat_layer,
        out_dir             = out_dir,
        dataset             = dataset,
        cohort              = cohort,
        rank_name           = rank_name,
        layer               = layer,
        per_pair_fdr_method = per_pair_fdr_method
      )
    }
  } else {
    message("  [skip] Age-group MWU: no 'age_groups' column.")
  }
  
  # Run stage comparisons (Japan only)
  if (has_stage && has_age_groups) {
    message("\n  Stage distribution:")
    print(table(meta2$age_groups, meta2$stage, useNA = "ifany"))
    
    meta_stage_crc <- meta2 %>%
      filter(age_groups %in% c("eoCRC", "loCRC"),
             !is.na(stage),
             stage %in% c("S0", "SI_II", "SIII_IV"))
    
    hc_samples <- meta2 %>%
      filter(age_groups %in% c("yHC", "oHC")) %>%
      mutate(stage = "Normal")
    
    if (nrow(meta_stage_crc) == 0) {
      message("  [skip] Stage MWU: no CRC stage samples found.")
    } else {
      
      # Early-onset CRC stages vs young healthy controls
      meta_eo_comb <- bind_rows(
        filter(meta_stage_crc, age_groups == "eoCRC"),
        filter(hc_samples,     age_groups == "yHC")
      )
      if (nrow(meta_eo_comb) > 0) {
        groups_eo <- setNames(meta_eo_comb$stage, meta_eo_comb$sample_id)
        for (st in c("S0", "SI_II", "SIII_IV")) {
          run_and_save(
            pair_name           = paste0("eoCRC_", st, "_vs_yHC"),
            group_var           = "stage",
            g1                  = st,
            g2                  = "Normal",
            groups_named        = groups_eo,
            mat_layer           = mat_layer,
            out_dir             = out_dir,
            dataset             = dataset,
            cohort              = cohort,
            rank_name           = rank_name,
            layer               = layer,
            per_pair_fdr_method = per_pair_fdr_method
          )
        }
      } else {
        message("  [skip] EO stage MWU: no valid eoCRC/yHC samples.")
      }
      
      # Late-onset CRC stages vs old healthy controls
      meta_lo_comb <- bind_rows(
        filter(meta_stage_crc, age_groups == "loCRC"),
        filter(hc_samples,     age_groups == "oHC")
      )
      if (nrow(meta_lo_comb) > 0) {
        groups_lo <- setNames(meta_lo_comb$stage, meta_lo_comb$sample_id)
        for (st in c("S0", "SI_II", "SIII_IV")) {
          run_and_save(
            pair_name           = paste0("loCRC_", st, "_vs_oHC"),
            group_var           = "stage",
            g1                  = st,
            g2                  = "Normal",
            groups_named        = groups_lo,
            mat_layer           = mat_layer,
            out_dir             = out_dir,
            dataset             = dataset,
            cohort              = cohort,
            rank_name           = rank_name,
            layer               = layer,
            per_pair_fdr_method = per_pair_fdr_method
          )
        }
      } else {
        message("  [skip] LO stage MWU: no valid loCRC/oHC samples.")
      }
    }
    
  } else {
    message("  [skip] Stage MWU: not Japan or missing stage/age_groups column.")
  }
  
  # Save run info and session details for reproducibility
  writeLines(
    c(
      paste("timestamp        :", Sys.time()),
      paste("command          :", paste(commandArgs(), collapse = " ")),
      paste("cohort           :", cohort),
      paste("layer            :", layer),
      paste("dataset          :", dataset),
      paste("rank             :", rank_name),
      paste("filtering_applied:", fg$filtering_applied),
      paste("abundance_floor  :", if (do_filter) abundance_floor  else "NA (unfiltered dataset)"),
      paste("prevalence_floor :", if (do_filter) prevalence_floor else "NA (unfiltered dataset)"),
      paste("fdr_method       :", per_pair_fdr_method),
      paste("abund_path       :", abund_path),
      paste("meta_path        :", layer_path),
      paste("out_dir          :", out_dir)
    ),
    file.path(out_dir,
              paste0("run_info_mwu_", dataset, "_", cohort, "_", rank_name, "_", layer, ".txt"))
  )
  
  writeLines(
    capture.output(sessionInfo()),
    file.path(out_dir,
              paste0("sessionInfo_mwu_", dataset, "_", cohort, "_", rank_name, "_", layer, ".txt"))
  )
  
  message("\nMWU complete: ", cohort, " | ", dataset, " | ", layer, "\n")
}

message("All requested MWU jobs complete.")