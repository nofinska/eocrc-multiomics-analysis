#!/usr/bin/env Rscript
# Cliff's delta barplots from one-sided MWU summaries.
# Separate enriched (onesided_greater) and depleted (onesided_less) tables.
# Top N enriched and top N depleted features per comparison.
# Optional Japan vs China pairwise Venn diagrams.
# Dynamic plot dimensions based on feature name lengths.

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(scales)
})

# Parse command-line arguments
# ============================================================
option_list <- list(
  make_option("--project_root", type = "character", default = NA_character_,
              help = "Absolute path to project root (sets working dir)"),
  make_option("--root", type = "character",
              default = "results/03_statistics",
              help = "Root statistics dir containing {cohort}/02_summary/... [default: results/03_statistics]"),
  make_option("--layer_jp", type = "character", default = "matched",
              help = "Japan layer: unmatched|matched|subset [default: matched]"),
  make_option("--layer_cn", type = "character", default = "unmatched",
              help = "China layer: unmatched|matched|subset [default: unmatched]"),
  make_option("--category", type = "character", default = "age",
              help = "Filename category token: age|stage [default: age]"),
  make_option("--out_dir", type = "character",
              default = "results/03_statistics/02_visualization/biomarker_barplots_enriched",
              help = "Output root directory"),
  make_option("--datasets", type = "character",
              default = "metag,species;metag,genus;ko,ko;virulence,virulence;metab,metab",
              help = "Semicolon-separated dataset,rank pairs"),
  make_option("--top_n_each", type = "integer", default = 20,
              help = "Top N enriched + top N depleted features per plot [default: 20]"),
  make_option("--xlim", type = "double", default = NA_real_,
              help = "Optional fixed absolute x-axis limit for Cliff's delta"),
  make_option("--width", type = "double", default = 8.2,
              help = "Minimum plot width in inches [default: 8.2]"),
  make_option("--height", type = "double", default = 6.2,
              help = "Minimum plot height in inches [default: 6.2]"),
  make_option("--make_venn", type = "logical", default = TRUE,
              help = "Produce Japan vs China Venn diagrams [default: TRUE]")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ---- Set working directory ----
if (!is.na(opt$project_root) && nzchar(opt$project_root)) {
  if (!dir.exists(opt$project_root))
    stop("--project_root does not exist: ", opt$project_root, call. = FALSE)
  setwd(opt$project_root)
  message("Working directory: ", opt$project_root)
}

# ---- Validate ----
valid_layers     <- c("unmatched", "matched", "subset")
valid_categories <- c("age", "stage")

if (!opt$layer_jp %in% valid_layers)
  stop("--layer_jp must be one of: ", paste(valid_layers, collapse = ", "), call. = FALSE)
if (!opt$layer_cn %in% valid_layers)
  stop("--layer_cn must be one of: ", paste(valid_layers, collapse = ", "), call. = FALSE)
if (!opt$category %in% valid_categories)
  stop("--category must be one of: ", paste(valid_categories, collapse = ", "), call. = FALSE)
if (!dir.exists(opt$root))
  stop("--root does not exist: ", opt$root, call. = FALSE)

PAIRS <- c("eoCRC_vs_yHC", "loCRC_vs_oHC", "yHC_vs_oHC", "eoCRC_vs_loCRC")

# Helper functions
# ============================================================
stop2 <- function(...) stop(paste0(...), call. = FALSE)

parse_datasets <- function(x) {
  items <- str_split(trimws(x), ";")[[1]]
  items <- items[nzchar(items)]
  lapply(items, function(item) {
    v <- str_trim(str_split(item, ",")[[1]])
    if (length(v) < 2) stop2("Bad --datasets entry: '", item, "' (expected dataset,rank)")
    list(dataset = v[1], rank = v[2])
  })
}

read_any <- function(path) {
  out <- tryCatch(read_csv(path, show_col_types = FALSE), error = function(e) NULL)
  if (!is.null(out)) return(out)
  read_tsv(path, show_col_types = FALSE)
}

# ---- Palette ----
load_palette <- function(cohort) {
  script <- if (tolower(cohort) == "china")
    "scripts/utils/color_palette_china.R" else
    "scripts/utils/color_palette_japan.R"
  source(script, local = TRUE)
  if (!exists("color_palette"))          stop2("color_palette not found in ", script)
  if (is.null(color_palette$four_group)) stop2("color_palette$four_group not found in ", script)
  if (is.null(names(color_palette$four_group)))
    stop2("color_palette$four_group must be a named vector.")
  color_palette
}

get_group_color <- function(pal, group) {
  group <- as.character(group)
  if (group %in% names(pal$four_group)) return(unname(pal$four_group[[group]]))
  "#808080"
}

get_cohort_color <- function(pal) {
  if ("eoCRC" %in% names(pal$four_group)) return(unname(pal$four_group[["eoCRC"]]))
  unname(pal$four_group[[1]])
}

# Locate one-sided summary files (enriched or depleted)
# onesided_greater = enriched; onesided_less = depleted
resolve_onesided <- function(root, cohort, dataset, rank, layer, category, direction) {
  test_type <- if (direction == "enriched") "onesided_greater" else "onesided_less"
  fname <- paste0(
    "summary_", test_type, "_", category, "_",
    dataset, "_", cohort, "_", rank, "_", layer, ".csv"
  )
  fpath <- file.path(root, cohort, "02_summary", dataset, rank, layer, fname)
  if (!file.exists(fpath))
    stop2(
      "One-sided (", direction, ") summary not found.\nExpected:\n  ", fpath,
      "\n\nCheck --root, --category, --layer_jp/cn, --datasets"
    )
  message("  Found: ", fpath)
  fpath
}

# Combine enriched and depleted feature sets
# Balance positive and negative Cliff's delta values
# ============================================================
get_pair_tables <- function(df_en, df_de, pair, top_n_each) {
  if (!("feature" %in% names(df_en)) || !("feature" %in% names(df_de)))
    stop2("enriched/depleted summary must contain 'feature' column.")

  cliff_col <- paste0("cliff_", pair)
  if (!cliff_col %in% names(df_en))
    stop2("Missing ", cliff_col, " in enriched summary.")
  if (!cliff_col %in% names(df_de))
    stop2("Missing ", cliff_col, " in depleted summary.")

  # All significant features (union) for Venn
  sig_set <- unique(c(
    as.character(df_en$feature[!is.na(df_en$feature) & df_en$feature != ""]),
    as.character(df_de$feature[!is.na(df_de$feature) & df_de$feature != ""])
  ))

  # Enriched: top N by abs(cliff), rendered as positive
  en <- tibble(
    feature = as.character(df_en$feature),
    cliff   = suppressWarnings(as.numeric(df_en[[cliff_col]]))
  ) %>%
    filter(!is.na(feature), nzchar(feature), !is.na(cliff)) %>%
    mutate(cliff = abs(cliff)) %>%
    arrange(desc(cliff)) %>%
    slice_head(n = top_n_each)

  # Depleted: top N by abs(cliff), rendered as negative
  de <- tibble(
    feature = as.character(df_de$feature),
    cliff   = suppressWarnings(as.numeric(df_de[[cliff_col]]))
  ) %>%
    filter(!is.na(feature), nzchar(feature), !is.na(cliff)) %>%
    mutate(cliff = -abs(cliff)) %>%
    arrange(cliff) %>%
    slice_head(n = top_n_each)

  list(sig_set = sig_set, bar_tbl = bind_rows(en, de))
}

# Format feature names for plot labels
# Italic for metagenomic taxa, plain for other datasets
# ============================================================
escape_for_parse <- function(x) {
  x <- gsub("\\\\", "", x)
  gsub("'", "", x)
}

format_feature <- function(feature, dataset, rank) {
  feature <- str_trim(gsub("\\s+", " ", as.character(feature)))
  if (dataset == "metag" && rank %in% c("genus", "species"))
    return(paste0("italic('", escape_for_parse(gsub("_", " ", feature)), "')"))
  if (dataset == "metab")
    return(escape_for_parse(gsub("_", " ", feature)))
  escape_for_parse(feature)
}

pretty_feature_name <- function(feature, dataset, rank) {
  str_trim(gsub("_", " ", gsub("\\s+", " ", as.character(feature))))
}

# Calculate plot size based on number and length of feature names
# ============================================================
compute_dynamic_dims <- function(d, dataset, rank, min_width, min_height) {
  plain   <- vapply(d$feature, function(x) pretty_feature_name(x, dataset, rank), character(1))
  max_chr <- if (length(plain) == 0) 20 else max(nchar(plain), na.rm = TRUE)
  list(
    width          = max(min_width,  8.2 + 0.09 * max_chr),
    height         = max(min_height, 3.8 + 0.22 * nrow(d)),
    left_margin_pt = min(420, max(80, 6.2 * max_chr))
  )
}

# Build and save horizontal barplot
# ============================================================
plot_pair <- function(d, pair, pal, dataset, rank, out_pdf, title,
                      xlim_abs = NA_real_, min_width = 8.2, min_height = 6.2,
                      top_n_each = 20) {
  if (is.null(d) || nrow(d) == 0) {
    message("  [skip] No features to plot: ", basename(out_pdf))
    return(invisible(NULL))
  }

  g  <- str_split(pair, "_vs_", simplify = TRUE)
  g1 <- g[1]; g2 <- g[2]

  d$direction_group <- ifelse(d$cliff > 0, g1, g2)
  d$feature_label   <- vapply(d$feature, function(x) format_feature(x, dataset, rank), character(1))
  d                 <- d[order(d$cliff), , drop = FALSE]
  d$feature_id      <- factor(make.unique(d$feature_label), levels = make.unique(d$feature_label))

  dims   <- compute_dynamic_dims(d, dataset, rank, min_width, min_height)
  col_g1 <- get_group_color(pal, g1)
  col_g2 <- get_group_color(pal, g2)

  if (is.null(title))
    title <- paste0(dataset, " | ", rank, " | ", pair, " | top ", top_n_each, " each side")

  p <- ggplot(d, aes(x = feature_id, y = cliff, fill = direction_group)) +
    geom_col(width = 0.72) +
    coord_flip(clip = "off") +
    scale_fill_manual(values = setNames(c(col_g1, col_g2), c(g1, g2))) +
    scale_x_discrete(labels = function(x) {
      lab <- gsub("\\.\\d+$", "", x)
      if (dataset == "metag" && rank %in% c("genus", "species")) parse(text = lab) else lab
    }) +
    scale_y_continuous(breaks = pretty_breaks(n = 6),
                       expand = expansion(mult = c(0.02, 0.08))) +
    labs(title = str_wrap(title, width = 70), x = NULL,
         y = "Cliff's delta", fill = "direction_group") +
    theme_bw(base_size = 12) +
    theme(
      legend.position    = "bottom",
      legend.direction   = "horizontal",
      legend.title       = element_text(face = "bold"),
      plot.title         = element_text(hjust = 0.5, face = "bold", size = 12),
      axis.text.y        = element_text(size = 9,  colour = "black"),
      axis.text.x        = element_text(size = 10, colour = "black"),
      axis.title.x       = element_text(size = 11, face = "bold"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.8),
      plot.margin        = margin(t = 12, r = 28, b = 12,
                                  l = dims$left_margin_pt, unit = "pt")
    )

  if (!is.na(xlim_abs))
    p <- p + scale_y_continuous(limits = c(-xlim_abs, xlim_abs),
                                 breaks = pretty_breaks(n = 6),
                                 expand = expansion(mult = c(0.02, 0.08)),
                                 oob = squish)

  dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
  ggsave(out_pdf, p, width = dims$width, height = dims$height,
         units = "in", limitsize = FALSE, bg = "white")
  message("  Saved: ", out_pdf,
          " [", round(dims$width, 2), " x ", round(dims$height, 2), " in]")
}

# Write Venn set lists and create diagrams
# ============================================================
write_venn_lists <- function(set_j, set_c, dataset, rank, pair, out_prefix) {
  set_j <- unique(set_j); set_c <- unique(set_c)
  overlap    <- intersect(set_j, set_c)
  japan_only <- setdiff(set_j, set_c)
  china_only <- setdiff(set_c, set_j)

  df_sets <- bind_rows(
    tibble(set = "japan_only", feature = japan_only),
    tibble(set = "china_only", feature = china_only),
    tibble(set = "overlap",    feature = overlap)
  )
  write_csv(df_sets, paste0(out_prefix, "_sets.csv"))

  df_sets_pretty <- df_sets %>%
    mutate(feature_pretty = vapply(feature,
      function(x) pretty_feature_name(x, dataset, rank), character(1)))
  write_csv(df_sets_pretty, paste0(out_prefix, "_sets_pretty.csv"))

  writeLines(c(
    paste0("dataset=", dataset, " | rank=", rank, " | pair=", pair),
    paste0("Japan total: ",  length(set_j)),
    paste0("China total: ",  length(set_c)),
    paste0("Overlap: ",      length(overlap)),
    paste0("Japan_only: ",   length(japan_only)),
    paste0("China_only: ",   length(china_only))
  ), paste0(out_prefix, "_summary.txt"))

  invisible(list(japan = set_j, china = set_c, overlap = overlap))
}

make_venn_pdf <- function(set_j, set_c, out_pdf, col_j, col_c,
                          label_j = "Japan", label_c = "China") {
  if (!requireNamespace("VennDiagram", quietly = TRUE)) {
    message("  [skip venn] VennDiagram not installed.")
    return(invisible(NULL))
  }
  grDevices::pdf(out_pdf, width = 6.5, height = 5.5)
  grid::grid.newpage()
  VennDiagram::draw.pairwise.venn(
    area1 = length(set_j), area2 = length(set_c),
    cross.area = length(intersect(set_j, set_c)),
    category = c(label_j, label_c),
    fill = c(col_j, col_c), alpha = rep(0.35, 2),
    cex = 1.4, cat.cex = 1.2,
    cat.pos = c(-20, 20), cat.dist = c(0.06, 0.06), lwd = 1
  )
  grDevices::dev.off()
  message("  Saved venn: ", out_pdf)
}

# Process each dataset/rank combination
# ============================================================
run_all <- function(ds_list, root, layer_jp, layer_cn, category,
                    out_dir, top_n_each, xlim_abs, width, height, make_venn) {
  pal_j <- load_palette("japan")
  pal_c <- load_palette("china")

  for (ds in ds_list) {
    dataset <- ds$dataset
    rank    <- ds$rank

    message("\n", strrep("-", 50))
    message("dataset=", dataset, " | rank=", rank)

    # Resolve all four files; skip dataset if any file is missing
    files <- list(
      en_j = tryCatch(resolve_onesided(root, "japan", dataset, rank, layer_jp, category, "enriched"),
                      error = function(e) { message("  [skip] ", conditionMessage(e)); NULL }),
      de_j = tryCatch(resolve_onesided(root, "japan", dataset, rank, layer_jp, category, "depleted"),
                      error = function(e) { message("  [skip] ", conditionMessage(e)); NULL }),
      en_c = tryCatch(resolve_onesided(root, "china", dataset, rank, layer_cn, category, "enriched"),
                      error = function(e) { message("  [skip] ", conditionMessage(e)); NULL }),
      de_c = tryCatch(resolve_onesided(root, "china", dataset, rank, layer_cn, category, "depleted"),
                      error = function(e) { message("  [skip] ", conditionMessage(e)); NULL })
    )
    if (any(sapply(files, is.null))) next

    df_en_j <- read_any(files$en_j)
    df_de_j <- read_any(files$de_j)
    df_en_c <- read_any(files$en_c)
    df_de_c <- read_any(files$de_c)

    for (pair in PAIRS) {
      message("  pair: ", pair)

      res_j <- tryCatch(get_pair_tables(df_en_j, df_de_j, pair, top_n_each),
                        error = function(e) { message("  [skip pair jp] ", e$message); NULL })
      res_c <- tryCatch(get_pair_tables(df_en_c, df_de_c, pair, top_n_each),
                        error = function(e) { message("  [skip pair cn] ", e$message); NULL })
      if (is.null(res_j) || is.null(res_c)) next

      fname_tag <- paste0("barplot_enriched_depleted__", pair,
                          "__top_each", top_n_each, ".pdf")

      plot_pair(
        d          = res_j$bar_tbl, pair = pair, pal = pal_j,
        dataset    = dataset, rank = rank,
        out_pdf    = file.path(out_dir, "japan", dataset, rank, layer_jp, fname_tag),
        title      = paste0("japan | ", dataset, " | ", rank, " | ", layer_jp,
                            " | ", pair, " | top ", top_n_each, " each side"),
        xlim_abs   = xlim_abs, min_width = width, min_height = height,
        top_n_each = top_n_each
      )

      plot_pair(
        d          = res_c$bar_tbl, pair = pair, pal = pal_c,
        dataset    = dataset, rank = rank,
        out_pdf    = file.path(out_dir, "china", dataset, rank, layer_cn, fname_tag),
        title      = paste0("china | ", dataset, " | ", rank, " | ", layer_cn,
                            " | ", pair, " | top ", top_n_each, " each side"),
        xlim_abs   = xlim_abs, min_width = width, min_height = height,
        top_n_each = top_n_each
      )

      if (isTRUE(make_venn)) {
        venn_dir <- file.path(out_dir, "venn", dataset, rank,
                              paste0("japan_", layer_jp, "__china_", layer_cn))
        dir.create(venn_dir, recursive = TRUE, showWarnings = FALSE)

        out_prefix <- file.path(venn_dir,
                                paste0("venn_", pair, "__top_each", top_n_each))
        write_venn_lists(res_j$sig_set, res_c$sig_set, dataset, rank, pair, out_prefix)
        make_venn_pdf(
          res_j$sig_set, res_c$sig_set,
          paste0(out_prefix, ".pdf"),
          get_cohort_color(pal_j), get_cohort_color(pal_c)
        )
      }
    }
  }
}

# Main execution
# ============================================================
ds_list <- parse_datasets(opt$datasets)

message(strrep("=", 55))
message("== Enriched/Depleted biomarker barplots + Venn ==")
message(strrep("=", 55))
message("root       : ", opt$root)
message("category   : ", opt$category)
message("Japan layer: ", opt$layer_jp)
message("China layer: ", opt$layer_cn)
message("top_n_each : ", opt$top_n_each)
message("Pairs      : ", paste(PAIRS, collapse = ", "))
message("Datasets   : ", opt$datasets)
message("out_dir    : ", opt$out_dir)

run_all(
  ds_list    = ds_list,
  root       = opt$root,
  layer_jp   = opt$layer_jp,
  layer_cn   = opt$layer_cn,
  category   = opt$category,
  out_dir    = opt$out_dir,
  top_n_each = opt$top_n_each,
  xlim_abs   = opt$xlim,
  width      = opt$width,
  height     = opt$height,
  make_venn  = opt$make_venn
)

message("\nDone.")
