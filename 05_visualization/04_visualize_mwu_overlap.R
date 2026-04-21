#!/usr/bin/env Rscript
# Venn diagrams and membership tables for significant features.
# Three analyses per test type × direction combination:
# A) Inter-cohort 4-set (JP EO/LO, CN EO/LO)
# B) Intra-Japan 2-set (JP EO vs JP LO)
# C) Intra-China 2-set (CN EO vs CN LO)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
})

# Parse command-line arguments
# ============================================================
args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(key, default = NULL) {
  i <- match(key, args)
  if (is.na(i) || i >= length(args)) return(default)
  args[i + 1]
}

need_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Missing R package: ", pkg,
         "\nInstall with: install.packages('", pkg, "')", call. = FALSE)
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ---- User parameters ----
project_root <- get_arg("--project_root", NA_character_)
dataset      <- tolower(get_arg("--dataset",   "metag"))
rank         <- tolower(get_arg("--rank",       "species"))
layer_jp     <- tolower(get_arg("--layer_jp",   "matched"))
layer_cn     <- tolower(get_arg("--layer_cn",   "unmatched"))
category     <- tolower(get_arg("--category",   "age"))
root         <- get_arg("--root",    "results/03_statistics")
out_dir      <- get_arg("--out_dir", "results/03_statistics/02_visualization/venn")
alpha_p      <- suppressWarnings(as.numeric(get_arg("--alpha_p", "0.05")))
width        <- suppressWarnings(as.numeric(get_arg("--width",   "10")))
height       <- suppressWarnings(as.numeric(get_arg("--height",  "8")))

# ---- Set working directory ----
if (!is.na(project_root) && nzchar(project_root)) {
  if (!dir.exists(project_root))
    stop("--project_root does not exist: ", project_root)
  setwd(project_root)
  message("Working directory: ", project_root)
}

# ---- Validation ----
valid_layers     <- c("unmatched", "matched", "subset")
valid_categories <- c("age", "stage")

if (!layer_jp %in% valid_layers)
  stop("--layer_jp must be one of: ", paste(valid_layers, collapse = ", "))
if (!layer_cn %in% valid_layers)
  stop("--layer_cn must be one of: ", paste(valid_layers, collapse = ", "))
if (!category %in% valid_categories)
  stop("--category must be one of: ", paste(valid_categories, collapse = ", "))
if (!is.finite(alpha_p) || alpha_p <= 0 || alpha_p > 1)
  stop("--alpha_p must be in (0, 1]")
if (!dir.exists(root))
  stop("--root does not exist: ", root)

# Create output sub-directories for each analysis type
out_dir_inter <- file.path(out_dir, "inter_cohort")
out_dir_jp    <- file.path(out_dir, "intra_japan")
out_dir_cn    <- file.path(out_dir, "intra_china")

for (d in c(out_dir_inter, out_dir_jp, out_dir_cn))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Define color palettes and constants
# ============================================================

# Colors when enriched in CRC (Cliff's delta > 0, direction = "enriched")
set_colors_enriched <- c(
  JP_EO = "#C94C6A",   # Japan EO-CRC  — pink/red
  JP_LO = "#6A51A3",   # Japan LO-CRC  — purple
  CN_EO = "#BF812D",   # China EO-CRC  — amber
  CN_LO = "#543005"    # China LO-CRC  — dark brown
)

# Colors when depleted in CRC = enriched in HC (cliff < 0 / sign_mode == "depleted")
# Each set maps to its healthy-control counterpart:
#   JP_EO (eoCRC_vs_yHC depleted) → yHC color
#   JP_LO (loCRC_vs_oHC depleted) → oHC color
#   CN_EO (eoCRC_vs_yHC depleted) → yHC color
#   CN_LO (loCRC_vs_oHC depleted) → oHC color
set_colors_depleted <- c(
  JP_EO = "#74C476",   # yHC  — green
  JP_LO = "#9ECAE1",   # oHC  — light blue
  CN_EO = "#74C476",   # yHC  — green
  CN_LO = "#9ECAE1"    # oHC  — light blue
)

# Helper: pick the right color palette based on sign_mode
resolve_set_colors <- function(sign_mode) {
  if (sign_mode == "depleted") set_colors_depleted else set_colors_enriched
}

# Draw order for the 4-set inter-cohort Venn
venn_order_inter <- c("JP_LO", "JP_EO", "CN_EO", "CN_LO")

# Draw order for 2-set intra Venns
venn_order_jp <- c("JP_EO", "JP_LO")
venn_order_cn <- c("CN_EO", "CN_LO")

# Column pairs in summary CSVs
AGE_PAIRS <- list(
  JP_EO = "eoCRC_vs_yHC",
  JP_LO = "loCRC_vs_oHC",
  CN_EO = "eoCRC_vs_yHC",
  CN_LO = "loCRC_vs_oHC"
)

# Locate summary CSV files
# ============================================================
resolve_summary <- function(root, cohort, dataset, rank, layer, test_type, category) {
  fname <- paste0(
    "summary_", test_type, "_", category, "_",
    dataset, "_", cohort, "_", rank, "_", layer, ".csv"
  )
  fpath <- file.path(root, cohort, "02_summary", dataset, rank, layer, fname)
  if (!file.exists(fpath))
    stop("Summary CSV not found.\nExpected:\n  ", fpath,
         "\n\nCheck --root, --dataset, --rank, --layer_jp/cn, --category")
  message("  Found: ", fpath)
  fpath
}

# Extract significant features from summary tables
# ============================================================
sanitize_set <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x)]
  x <- trimws(x)
  unique(x[x != ""])
}

sig_features_two_sided <- function(csv_path, pair, alpha, sign_mode = "all") {
  df <- read_csv(csv_path, show_col_types = FALSE)
  
  pcol      <- paste0("p_",     pair)
  cliff_col <- paste0("cliff_", pair)
  
  missing <- setdiff(c("feature", pcol, cliff_col), names(df))
  if (length(missing) > 0)
    stop("Columns missing in ", basename(csv_path), ": ",
         paste(missing, collapse = ", "),
         "\nAvailable: ", paste(names(df), collapse = ", "))
  
  df <- df %>%
    mutate(
      .p     = suppressWarnings(as.numeric(.data[[pcol]])),
      .cliff = suppressWarnings(as.numeric(.data[[cliff_col]]))
    ) %>%
    filter(!is.na(.p), .p <= alpha)
  
  if (sign_mode == "enriched") df <- df %>% filter(!is.na(.cliff), .cliff > 0)
  if (sign_mode == "depleted") df <- df %>% filter(!is.na(.cliff), .cliff < 0)
  
  sanitize_set(df$feature)
}

sig_features_one_sided <- function(csv_path, pair, alpha) {
  df  <- read_csv(csv_path, show_col_types = FALSE)
  pcol <- paste0("p_", pair)
  
  if (!"feature" %in% names(df))
    stop("Missing 'feature' column in: ", csv_path)
  if (!pcol %in% names(df))
    stop("Column ", pcol, " not found in: ", csv_path,
         "\nAvailable: ", paste(names(df), collapse = ", "))
  
  df %>%
    mutate(.p = suppressWarnings(as.numeric(.data[[pcol]]))) %>%
    filter(!is.na(.p), .p <= alpha) %>%
    { sanitize_set(.$feature) }
}

# Compute overlaps: 4-set inter-cohort analysis
# ============================================================
make_membership <- function(sets) {
  all_feats <- sort(unique(unlist(sets)))
  mem <- data.frame(feature = all_feats, stringsAsFactors = FALSE)
  for (nm in names(sets))
    mem[[nm]] <- mem$feature %in% sets[[nm]]
  mem
}

compute_overlap_inter <- function(sets) {
  W     <- function(x) sanitize_set(x)
  JP_EO <- sets$JP_EO %||% character(0)
  JP_LO <- sets$JP_LO %||% character(0)
  CN_EO <- sets$CN_EO %||% character(0)
  CN_LO <- sets$CN_LO %||% character(0)
  
  list(
    overlap_all4      = W(Reduce(intersect, list(JP_EO, JP_LO, CN_EO, CN_LO))),
    overlap_EO_cross  = W(intersect(JP_EO, CN_EO)),
    overlap_LO_cross  = W(intersect(JP_LO, CN_LO)),
    overlap_JP_EO_LO  = W(intersect(JP_EO, JP_LO)),
    overlap_CN_EO_LO  = W(intersect(CN_EO, CN_LO)),
    overlap_JP_CN_any = W(intersect(union(JP_EO, JP_LO), union(CN_EO, CN_LO))),
    only_JP_EO        = W(setdiff(JP_EO, union(JP_LO, union(CN_EO, CN_LO)))),
    only_JP_LO        = W(setdiff(JP_LO, union(JP_EO, union(CN_EO, CN_LO)))),
    only_CN_EO        = W(setdiff(CN_EO, union(CN_LO, union(JP_EO, JP_LO)))),
    only_CN_LO        = W(setdiff(CN_LO, union(CN_EO, union(JP_EO, JP_LO))))
  )
}

# Compute overlaps: 2-set intra-cohort analysis
# ============================================================
compute_overlap_intra <- function(set_A, set_B, label_A, label_B) {
  W        <- function(x) sanitize_set(x)
  shared   <- W(intersect(set_A, set_B))
  only_A   <- W(setdiff(set_A, set_B))
  only_B   <- W(setdiff(set_B, set_A))
  
  out <- list(
    shared               = shared,
    only_A               = only_A,
    only_B               = only_B
  )
  # rename only_A / only_B to use the actual set labels for clarity
  names(out)[2] <- paste0("only_", label_A)
  names(out)[3] <- paste0("only_", label_B)
  out
}

# Plot Venn diagrams to PDF
# ============================================================
plot_venn_pdf <- function(sets, pdf_path, title, fill_colors, set_order, w, h) {
  need_pkg("ggvenn")
  need_pkg("ggplot2")
  
  set_order  <- set_order[set_order %in% names(sets)]
  sets_plot  <- if (length(set_order) >= 2) sets[set_order] else sets
  set_nms    <- names(sets_plot)
  cols       <- unname(fill_colors[set_nms])
  
  grDevices::pdf(pdf_path, width = w, height = h)
  p <- ggvenn::ggvenn(
    sets_plot,
    fill_color    = cols,
    fill_alpha    = 0.35,
    stroke_size   = 0.7,
    set_name_size = 5,
    text_size     = 4
  ) +
    ggplot2::ggtitle(title) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 13, hjust = 0.5))
  print(p)
  grDevices::dev.off()
  message("  Venn PDF → ", pdf_path)
}

# Write membership and overlap tables to Excel workbooks
# ============================================================
write_excel <- function(xlsx_path, note_lines, meta_df, membership,
                        overlap_lists, sets) {
  need_pkg("openxlsx")
  wb <- openxlsx::createWorkbook()
  
  openxlsx::addWorksheet(wb, "README")
  openxlsx::writeData(wb, "README",
                      data.frame(note = note_lines, stringsAsFactors = FALSE))
  
  openxlsx::addWorksheet(wb, "set_sizes")
  openxlsx::writeData(wb, "set_sizes", meta_df)
  
  openxlsx::addWorksheet(wb, "membership")
  openxlsx::writeData(wb, "membership", membership)
  
  for (nm in names(overlap_lists)) {
    sh <- substr(nm, 1, 31)
    openxlsx::addWorksheet(wb, sh)
    openxlsx::writeData(wb, sh,
                        data.frame(feature = overlap_lists[[nm]], stringsAsFactors = FALSE))
  }
  
  openxlsx::addWorksheet(wb, "raw_sets")
  raw_df <- data.frame(
    set_name = rep(names(sets), times = sapply(sets, length)),
    feature  = unlist(sets, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  openxlsx::writeData(wb, "raw_sets", raw_df)
  
  openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
  message("  Excel    → ", xlsx_path)
}

# Core analysis function: runs all three Venn types
# for one test_type × direction combination
# ============================================================
run_overlap <- function(test_type, sign_mode) {
  
  # ---- 7a) Resolve CSVs (done once, shared by all three analyses) ----
  jp_csv <- tryCatch(
    resolve_summary(root, "japan", dataset, rank, layer_jp, test_type, category),
    error = function(e) { message("  [skip JP] ", conditionMessage(e)); NULL }
  )
  cn_csv <- tryCatch(
    resolve_summary(root, "china", dataset, rank, layer_cn, test_type, category),
    error = function(e) { message("  [skip CN] ", conditionMessage(e)); NULL }
  )
  
  # If both CSVs are missing we can do nothing
  if (is.null(jp_csv) && is.null(cn_csv)) {
    message("  [skip all] Both JP and CN CSVs missing.")
    return(invisible(NULL))
  }
  
  # ---- 7b) Extract feature sets ----
  extract_set <- function(csv_path, pair) {
    if (is.null(csv_path)) return(character(0))
    tryCatch(
      if (test_type == "two_sided")
        sig_features_two_sided(csv_path, pair, alpha_p, sign_mode)
      else
        sig_features_one_sided(csv_path, pair, alpha_p),
      error = function(e) { message("  [warn] ", conditionMessage(e)); character(0) }
    )
  }
  
  JP_EO <- extract_set(jp_csv, AGE_PAIRS$JP_EO)
  JP_LO <- extract_set(jp_csv, AGE_PAIRS$JP_LO)
  CN_EO <- extract_set(cn_csv, AGE_PAIRS$CN_EO)
  CN_LO <- extract_set(cn_csv, AGE_PAIRS$CN_LO)
  
  # Shared tag suffix used in all filenames for this combination
  combo_tag <- paste0(
    test_type, "__", sign_mode, "__",
    category, "__", dataset, "_", rank,
    "_JP-", layer_jp, "_CN-", layer_cn,
    "_p", alpha_p
  )
  
  # Human-readable direction label:
  # "enriched" → "Enriched in CRC"
  # "depleted" → "Enriched in yHC / oHC"  (depleted in CRC = enriched in HC)
  direction_label <- if (sign_mode == "depleted") {
    "Enriched in yHC / oHC (depleted in CRC)"
  } else {
    "Enriched in CRC"
  }
  
  # Color palette: CRC colors for enriched, HC colors for depleted
  active_set_colors <- resolve_set_colors(sign_mode)
  
  # Shared title prefix
  title_base <- paste0(
    toupper(str_replace_all(test_type, "_", "-")), " | ", direction_label,
    " | ", category, " | ", dataset, "/", rank,
    " | p\u2264", alpha_p
  )
  
  # ===========================================================
  # ANALYSIS A — Inter-cohort 4-set Venn: JP_EO|JP_LO|CN_EO|CN_LO
  # (only possible when both JP and CN CSVs are available)
  # ===========================================================
  if (!is.null(jp_csv) && !is.null(cn_csv)) {
    message("  [A] Inter-cohort 4-set Venn")
    
    sets_inter <- list(JP_EO = JP_EO, JP_LO = JP_LO,
                       CN_EO = CN_EO, CN_LO = CN_LO)
    
    meta_inter <- data.frame(
      set_name = names(sets_inter),
      n_sig    = as.integer(sapply(sets_inter, length)),
      stringsAsFactors = FALSE
    )
    
    plot_venn_pdf(
      sets      = sets_inter,
      pdf_path  = file.path(out_dir_inter, paste0("venn_inter__", combo_tag, ".pdf")),
      title     = paste0(title_base, "\nInter-cohort | JP:", layer_jp, " vs CN:", layer_cn),
      fill_colors = active_set_colors,
      set_order = venn_order_inter,
      w = width, h = height
    )
    
    write_excel(
      xlsx_path     = file.path(out_dir_inter, paste0("overlap_inter__", combo_tag, ".xlsx")),
      note_lines    = c(
        "ANALYSIS: Inter-cohort (JP_EO | JP_LO | CN_EO | CN_LO)",
        paste0("test_type       : ", test_type),
        paste0("direction       : ", direction_label),
        paste0("category        : ", category),
        paste0("dataset         : ", dataset, " | rank: ", rank),
        paste0("alpha_p         : ", alpha_p),
        paste0("JP layer        : ", layer_jp, " | JP file: ", jp_csv),
        paste0("CN layer        : ", layer_cn, " | CN file: ", cn_csv),
        "JP_EO = eoCRC_vs_yHC (Japan)",
        "JP_LO = loCRC_vs_oHC (Japan)",
        "CN_EO = eoCRC_vs_yHC (China)",
        "CN_LO = loCRC_vs_oHC (China)",
        "NOTE: depleted in CRC = enriched in yHC (EO pairs) or oHC (LO pairs)"
      ),
      meta_df       = meta_inter,
      membership    = make_membership(sets_inter),
      overlap_lists = compute_overlap_inter(sets_inter),
      sets          = sets_inter
    )
  }
  
  # ===========================================================
  # ANALYSIS B — Intra-cohort Japan: JP_EO vs JP_LO
  # (only possible when JP CSV is available)
  # ===========================================================
  if (!is.null(jp_csv) && (length(JP_EO) > 0 || length(JP_LO) > 0)) {
    message("  [B] Intra-cohort Japan 2-set Venn (JP_EO vs JP_LO)")
    
    sets_jp <- list(JP_EO = JP_EO, JP_LO = JP_LO)
    
    meta_jp <- data.frame(
      set_name = names(sets_jp),
      n_sig    = as.integer(sapply(sets_jp, length)),
      stringsAsFactors = FALSE
    )
    
    jp_tag <- paste0(
      test_type, "__", sign_mode, "__",
      category, "__", dataset, "_", rank,
      "_JP-", layer_jp, "_p", alpha_p
    )
    
    plot_venn_pdf(
      sets        = sets_jp,
      pdf_path    = file.path(out_dir_jp, paste0("venn_intra_japan__", jp_tag, ".pdf")),
      title       = paste0(title_base, "\nIntra-cohort Japan | EO-CRC vs LO-CRC | layer: ", layer_jp),
      fill_colors = active_set_colors,
      set_order   = venn_order_jp,
      w = width, h = height
    )
    
    write_excel(
      xlsx_path     = file.path(out_dir_jp, paste0("overlap_intra_japan__", jp_tag, ".xlsx")),
      note_lines    = c(
        "ANALYSIS: Intra-cohort Japan (JP_EO vs JP_LO)",
        paste0("test_type       : ", test_type),
        paste0("direction       : ", direction_label),
        paste0("category        : ", category),
        paste0("dataset         : ", dataset, " | rank: ", rank),
        paste0("alpha_p         : ", alpha_p),
        paste0("JP layer        : ", layer_jp, " | JP file: ", jp_csv),
        "JP_EO = eoCRC_vs_yHC (Japan)",
        "JP_LO = loCRC_vs_oHC (Japan)",
        "shared = features significant in BOTH JP_EO and JP_LO",
        "NOTE: depleted in CRC = enriched in yHC (EO) or oHC (LO)"
      ),
      meta_df       = meta_jp,
      membership    = make_membership(sets_jp),
      overlap_lists = compute_overlap_intra(JP_EO, JP_LO, "JP_EO", "JP_LO"),
      sets          = sets_jp
    )
  } else if (!is.null(jp_csv)) {
    message("  [B] Intra Japan skipped — both JP_EO and JP_LO are empty")
  }
  
  # ===========================================================
  # ANALYSIS C — Intra-cohort China: CN_EO vs CN_LO
  # (only possible when CN CSV is available)
  # ===========================================================
  if (!is.null(cn_csv) && (length(CN_EO) > 0 || length(CN_LO) > 0)) {
    message("  [C] Intra-cohort China 2-set Venn (CN_EO vs CN_LO)")
    
    sets_cn <- list(CN_EO = CN_EO, CN_LO = CN_LO)
    
    meta_cn <- data.frame(
      set_name = names(sets_cn),
      n_sig    = as.integer(sapply(sets_cn, length)),
      stringsAsFactors = FALSE
    )
    
    cn_tag <- paste0(
      test_type, "__", sign_mode, "__",
      category, "__", dataset, "_", rank,
      "_CN-", layer_cn, "_p", alpha_p
    )
    
    plot_venn_pdf(
      sets        = sets_cn,
      pdf_path    = file.path(out_dir_cn, paste0("venn_intra_china__", cn_tag, ".pdf")),
      title       = paste0(title_base, "\nIntra-cohort China | EO-CRC vs LO-CRC | layer: ", layer_cn),
      fill_colors = active_set_colors,
      set_order   = venn_order_cn,
      w = width, h = height
    )
    
    write_excel(
      xlsx_path     = file.path(out_dir_cn, paste0("overlap_intra_china__", cn_tag, ".xlsx")),
      note_lines    = c(
        "ANALYSIS: Intra-cohort China (CN_EO vs CN_LO)",
        paste0("test_type       : ", test_type),
        paste0("direction       : ", direction_label),
        paste0("category        : ", category),
        paste0("dataset         : ", dataset, " | rank: ", rank),
        paste0("alpha_p         : ", alpha_p),
        paste0("CN layer        : ", layer_cn, " | CN file: ", cn_csv),
        "CN_EO = eoCRC_vs_yHC (China)",
        "CN_LO = loCRC_vs_oHC (China)",
        "shared = features significant in BOTH CN_EO and CN_LO",
        "NOTE: depleted in CRC = enriched in yHC (EO) or oHC (LO)"
      ),
      meta_df       = meta_cn,
      membership    = make_membership(sets_cn),
      overlap_lists = compute_overlap_intra(CN_EO, CN_LO, "CN_EO", "CN_LO"),
      sets          = sets_cn
    )
  } else if (!is.null(cn_csv)) {
    message("  [C] Intra China skipped — both CN_EO and CN_LO are empty")
  }
  
  invisible(NULL)
}

# Run all test_type × direction combinations
# ============================================================
message(strrep("=", 60))
message("Venn overlap analysis")
message("  A) Inter-cohort  : JP_EO | JP_LO | CN_EO | CN_LO")
message("  B) Intra Japan   : JP_EO | JP_LO")
message("  C) Intra China   : CN_EO | CN_LO")
message(strrep("=", 60))
message("dataset   : ", dataset,   " | rank    : ", rank)
message("category  : ", category)
message("JP layer  : ", layer_jp,  " | CN layer: ", layer_cn)
message("alpha p   : ", alpha_p,   " | out_dir : ", out_dir)
message("Output subdirs:")
message("  inter_cohort/ → ", out_dir_inter)
message("  intra_japan/  → ", out_dir_jp)
message("  intra_china/  → ", out_dir_cn)
message(strrep("-", 60))

message("\n[1/4] two_sided | enriched")
run_overlap("two_sided", "enriched")

message("\n[2/4] two_sided | depleted")
run_overlap("two_sided", "depleted")

message("\n[3/4] onesided_greater | enriched")
run_overlap("onesided_greater", "enriched")

message("\n[4/4] onesided_less | depleted")
run_overlap("onesided_less", "depleted")

message("\n", strrep("=", 60))
message("All done.")
message("  inter_cohort/ → ", out_dir_inter)
message("  intra_japan/  → ", out_dir_jp)
message("  intra_china/  → ", out_dir_cn)
message(strrep("=", 60))