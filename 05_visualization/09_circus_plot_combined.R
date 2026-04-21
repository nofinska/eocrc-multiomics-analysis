#!/usr/bin/env Rscript
# Circular phylogenetic tree with heatmap rings (by Cliff's delta + p-value).
# Replicates column order from linear heatmap.
# Separate plots for EO-CRC and LO-CRC species selection.
# Optional China rings when China data available.

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(ggtree)
  library(ggplot2)
  library(ggnewscale)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(ape)
  library(phytools)
  library(ggtreeExtra)
})

if (!exists("is.waive", mode = "function"))
  is.waive <- function(x) inherits(x, "waiver")

# Parse command-line arguments
# ============================================================
option_list <- list(
  make_option("--project_root", type = "character", default = NA_character_,
              help = "Absolute path to project root (sets working dir)"),
  make_option("--root", type = "character",
              default = "results/03_statistics",
              help = "Root statistics dir [default: results/03_statistics]"),
  make_option("--metaphlan_jp", type = "character",
              default = "data/raw/metaphlan4_fixed_relab_japan.tsv",
              help = "Japan MetaPhlAn TSV (for taxonomy tree)"),
  make_option("--metaphlan_cn", type = "character",
              default = "data/raw/metaphlan4_fixed_relab_china.tsv",
              help = "China MetaPhlAn TSV (optional; enables CN rings)"),
  make_option("--rank", type = "character", default = "species",
              help = "Taxonomic rank [default: species]"),
  make_option("--layer", type = "character", default = "matched",
              help = "Japan layer: unmatched|matched|subset [default: matched]"),
  make_option("--cn_layer", type = "character", default = "unmatched",
              help = "China layer [default: unmatched]"),
  make_option("--out_dir", type = "character", default = NA_character_,
              help = "Output directory (default: auto-constructed)"),
  make_option("--top_n", type = "integer", default = 50,
              help = "Top N species by primary p-value; 0 = ALL [default: 50]"),
  make_option("--alpha", type = "double", default = 0.05,
              help = "Significance threshold [default: 0.05]"),
  make_option("--width", type = "double", default = 18,
              help = "Plot width in inches [default: 18]"),
  make_option("--height", type = "double", default = 18,
              help = "Plot height in inches [default: 18]"),
  make_option("--open_angle", type = "double", default = 12,
              help = "Open angle for circular tree [default: 12]"),
  make_option("--fruit_pwidth", type = "double", default = 0.28,
              help = "geom_fruit pwidth (relative ring width) [default: 0.28]"),
  make_option("--tip_label_size", type = "double", default = NA_real_,
              help = "Tip label font size (auto-scaled if omitted)")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (!is.na(opt$project_root) && nzchar(opt$project_root)) {
  if (!dir.exists(opt$project_root))
    stop("--project_root does not exist: ", opt$project_root, call. = FALSE)
  setwd(opt$project_root)
  message("Working directory: ", opt$project_root)
}

top_n_val <- if (opt$top_n == 0L) Inf else as.integer(opt$top_n)

# Verify input files exist; detect China data availability
# ============================================================
jp_age_csv <- file.path(
  opt$root, "japan", "02_summary", "metag", opt$rank, opt$layer,
  paste0("summary_two_sided_age_metag_japan_",   opt$rank, "_", opt$layer, ".csv")
)
jp_stage_csv <- file.path(
  opt$root, "japan", "02_summary", "metag", opt$rank, opt$layer,
  paste0("summary_two_sided_stage_metag_japan_", opt$rank, "_", opt$layer, ".csv")
)
cn_age_csv <- file.path(
  opt$root, "china", "02_summary", "metag", opt$rank, opt$cn_layer,
  paste0("summary_two_sided_age_metag_china_",   opt$rank, "_", opt$cn_layer, ".csv")
)

for (f in c(jp_age_csv, jp_stage_csv, opt$metaphlan_jp))
  if (!file.exists(f)) stop("File not found: ", f, call. = FALSE)

cn_available <- file.exists(cn_age_csv) && file.exists(opt$metaphlan_cn)
if (!cn_available)
  message("WARNING: China CSV or MetaPhlAn not found — CN rings will be omitted.\n",
          "  cn_age_csv   : ", cn_age_csv, "\n",
          "  metaphlan_cn : ", opt$metaphlan_cn)

out_dir <- if (!is.na(opt$out_dir) && nzchar(opt$out_dir)) {
  opt$out_dir
} else {
  file.path(opt$root, "..", "02_visualization",
            "japan", "circus_plot", opt$rank, opt$layer, "combined")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("JP age CSV    : ", jp_age_csv)
message("JP stage CSV  : ", jp_stage_csv)
if (cn_available) message("CN age CSV    : ", cn_age_csv)
message("Output dir    : ", out_dir)

# Define helper functions and constants
# ============================================================
clean_species <- function(x) {
  x %>% as.character() %>%
    str_replace_all("^s__", "") %>%
    str_replace_all(" ", "_") %>%
    str_replace_all("_+", "_") %>%
    str_trim()
}

# Significance levels and colors: 7-level scale by p-value tier and direction
dirsig_levels <- c(
  "Enriched p < 0.001", "Enriched p < 0.01", "Enriched p < 0.05",
  "NS",
  "Depleted p < 0.05", "Depleted p < 0.01", "Depleted p < 0.001"
)
dirsig_colors <- c(
  "Enriched p < 0.001" = "#D73027",
  "Enriched p < 0.01"  = "#F46D43",
  "Enriched p < 0.05"  = "#FEE08B",
  "NS"                 = "#D9D9D9",
  "Depleted p < 0.05"  = "#C7E9C0",
  "Depleted p < 0.01"  = "#41AB5D",
  "Depleted p < 0.001" = "#006D2C"
)

phylum_colors <- c(
  Firmicutes     = "#74C476",
  Fusobacteria   = "#9E9AC8",
  Bacteroidetes  = "#FB6A4A",
  Proteobacteria = "#FD8D3C",
  Actinobacteria = "#6BAED6",
  Other          = "#BDBDBD"
)

# Header/strip colours per block — same palette as linear heatmap
block_colors <- c(
  "JP eoCRC vs yHC" = "#C94C6A",
  "JP loCRC vs oHC" = "#6A51A3",
  "CN eoCRC vs yHC" = "#E8837A",
  "CN loCRC vs oHC" = "#9B85C4"
)

make_dirsig <- function(p, cliff) {
  dplyr::case_when(
    !is.finite(p) | p >= 0.05 | !is.finite(cliff) ~ "NS",
    cliff > 0 & p < 0.001 ~ "Enriched p < 0.001",
    cliff > 0 & p < 0.01  ~ "Enriched p < 0.01",
    cliff > 0 & p < 0.05  ~ "Enriched p < 0.05",
    cliff < 0 & p < 0.001 ~ "Depleted p < 0.001",
    cliff < 0 & p < 0.01  ~ "Depleted p < 0.01",
    cliff < 0 & p < 0.05  ~ "Depleted p < 0.05",
    TRUE                   ~ "NS"
  )
}

# Read summary CSVs and validate columns
# ============================================================
read_sum <- function(path, need) {
  df <- read_csv(path, show_col_types = FALSE)
  miss <- setdiff(need, names(df))
  if (length(miss) > 0)
    stop("Missing columns in ", basename(path), ": ",
         paste(miss, collapse = ", "), call. = FALSE)
  df %>%
    mutate(feature = clean_species(feature)) %>%
    mutate(across(starts_with("p_"),     ~ suppressWarnings(as.numeric(.x)))) %>%
    mutate(across(starts_with("cliff_"), ~ suppressWarnings(as.numeric(.x))))
}

jp_age_need <- c("feature",
                 "p_eoCRC_vs_yHC",  "cliff_eoCRC_vs_yHC",
                 "p_loCRC_vs_oHC",  "cliff_loCRC_vs_oHC")
jp_stage_need <- c("feature",
                   "p_eoCRC_S0_vs_yHC",      "cliff_eoCRC_S0_vs_yHC",
                   "p_eoCRC_SI_II_vs_yHC",   "cliff_eoCRC_SI_II_vs_yHC",
                   "p_eoCRC_SIII_IV_vs_yHC", "cliff_eoCRC_SIII_IV_vs_yHC",
                   "p_loCRC_S0_vs_oHC",      "cliff_loCRC_S0_vs_oHC",
                   "p_loCRC_SI_II_vs_oHC",   "cliff_loCRC_SI_II_vs_oHC",
                   "p_loCRC_SIII_IV_vs_oHC", "cliff_loCRC_SIII_IV_vs_oHC")

jp_age   <- read_sum(jp_age_csv,   jp_age_need)
jp_stage <- read_sum(jp_stage_csv, jp_stage_need)

jp_pval <- jp_age %>%
  select(feature, all_of(jp_age_need[-1])) %>%
  full_join(jp_stage %>% select(feature, all_of(jp_stage_need[-1])),
            by = "feature")
message("JP pval: ", nrow(jp_pval), " features")

cn_pval <- NULL
if (cn_available) {
  cn_age_need <- c("feature",
                   "p_eoCRC_vs_yHC",  "cliff_eoCRC_vs_yHC",
                   "p_loCRC_vs_oHC",  "cliff_loCRC_vs_oHC")
  cn_age <- read_sum(cn_age_csv, cn_age_need)
  # Rename CN columns to avoid clashing with JP columns after join
  cn_pval <- cn_age %>%
    select(feature, all_of(cn_age_need[-1])) %>%
    rename(
      p_cn_eoCRC_vs_yHC     = p_eoCRC_vs_yHC,
      cliff_cn_eoCRC_vs_yHC = cliff_eoCRC_vs_yHC,
      p_cn_loCRC_vs_oHC     = p_loCRC_vs_oHC,
      cliff_cn_loCRC_vs_oHC = cliff_loCRC_vs_oHC
    )
  message("CN pval: ", nrow(cn_pval), " features")
}

# Merged JP + CN table (left join: JP rows kept even without CN match)
pval_joined <- jp_pval
if (!is.null(cn_pval))
  pval_joined <- jp_pval %>% left_join(cn_pval, by = "feature")

# Build taxonomy tables from MetaPhlAn files
# ============================================================
build_taxa_df <- function(metaphlan_path) {
  relab_raw <- read_tsv(metaphlan_path, skip = 1, show_col_types = FALSE)
  names(relab_raw)[1] <- "Features"

  sp_rows <- relab_raw %>%
    filter(grepl("\\|s__", Features), !grepl("\\|t__", Features))

  taxa_mat <- strsplit(as.character(sp_rows$Features), "\\|") %>%
    do.call(rbind, .) %>%
    as.data.frame(stringsAsFactors = FALSE) %>%
    mutate(across(everything(), ~ sub(".*__", "", .x)))

  if (ncol(taxa_mat) < 7) taxa_mat[(ncol(taxa_mat) + 1):7] <- NA_character_
  names(taxa_mat)[1:7] <- c("Kingdom","Phylum","Class","Order","Family","Genus","Species")

  taxa_mat %>%
    mutate(Species = clean_species(Species)) %>%
    distinct(Species, .keep_all = TRUE) %>%
    select(Kingdom, Phylum, Class, Order, Family, Genus, Species)
}

taxa_jp <- build_taxa_df(opt$metaphlan_jp)
taxa_cn <- if (cn_available) build_taxa_df(opt$metaphlan_cn) else taxa_jp
# Combined: JP preferred; CN fills gaps for species absent from JP
taxa_combined <- bind_rows(taxa_jp, taxa_cn) %>% distinct(Species, .keep_all = TRUE)

# Define heatmap ring columns (innermost to outermost)
# Column order matches linear heatmap exactly:
# JP EO-CRC block | JP LO-CRC block | CN blocks (if available)
# ============================================================
jp_ring_slots <- tibble::tibble(
  slot_label = c("JP EO-CRC", "EO S0", "EO SI/II", "EO SIII/IV",
                 "JP LO-CRC", "LO S0", "LO SI/II", "LO SIII/IV"),
  p_col      = c("p_eoCRC_vs_yHC",
                 "p_eoCRC_S0_vs_yHC",
                 "p_eoCRC_SI_II_vs_yHC",
                 "p_eoCRC_SIII_IV_vs_yHC",
                 "p_loCRC_vs_oHC",
                 "p_loCRC_S0_vs_oHC",
                 "p_loCRC_SI_II_vs_oHC",
                 "p_loCRC_SIII_IV_vs_oHC"),
  cliff_col  = c("cliff_eoCRC_vs_yHC",
                 "cliff_eoCRC_S0_vs_yHC",
                 "cliff_eoCRC_SI_II_vs_yHC",
                 "cliff_eoCRC_SIII_IV_vs_yHC",
                 "cliff_loCRC_vs_oHC",
                 "cliff_loCRC_S0_vs_oHC",
                 "cliff_loCRC_SI_II_vs_oHC",
                 "cliff_loCRC_SIII_IV_vs_oHC"),
  block      = c(rep("JP eoCRC vs yHC", 4),
                 rep("JP loCRC vs oHC", 4))
)

cn_ring_slots <- tibble::tibble(
  slot_label = c("CN EO-CRC", "CN LO-CRC"),
  p_col      = c("p_cn_eoCRC_vs_yHC", "p_cn_loCRC_vs_oHC"),
  cliff_col  = c("cliff_cn_eoCRC_vs_yHC", "cliff_cn_loCRC_vs_oHC"),
  block      = c("CN eoCRC vs yHC", "CN loCRC vs oHC")
)

ring_slots <- if (cn_available) bind_rows(jp_ring_slots, cn_ring_slots) else jp_ring_slots
ring_slots$slot_label <- factor(ring_slots$slot_label, levels = ring_slots$slot_label)

n_rings <- nrow(ring_slots)
message("Heatmap columns per species: ", n_rings,
        " (", paste(levels(ring_slots$slot_label), collapse = " | "), ")")

# Build long-format heatmap data with direction-significance labels
# ============================================================
make_dirsig_long <- function(df_core) {
  purrr::pmap_dfr(ring_slots,
    function(slot_label, p_col, cliff_col, block) {
      # Columns absent from df_core (CN columns when CN not available, or species
      # not present in CN) → treated as NS
      if (!(p_col %in% names(df_core))) {
        return(tibble::tibble(
          Species    = df_core$Species,
          Comparison = factor(slot_label, levels = levels(ring_slots$slot_label)),
          Block      = block,
          DirSig     = factor("NS", levels = dirsig_levels)
        ))
      }
      pvec  <- suppressWarnings(as.numeric(df_core[[p_col]]))
      dvec  <- suppressWarnings(as.numeric(df_core[[cliff_col]]))
      tibble::tibble(
        Species    = df_core$Species,
        Comparison = factor(slot_label, levels = levels(ring_slots$slot_label)),
        Block      = block,
        DirSig     = factor(make_dirsig(pvec, dvec), levels = dirsig_levels)
      )
    }
  )
}

# Build neighbor-joining phylogenetic tree from taxonomy
# Distance = number of differing taxonomy levels
# ============================================================
build_tree <- function(species_vec, taxa_tbl) {
  taxonomy_filtered <- taxa_tbl %>%
    filter(Species %in% species_vec) %>%
    distinct(Species, .keep_all = TRUE) %>%
    arrange(Species)

  sp <- taxonomy_filtered$Species
  if (length(sp) < 3) stop("Too few species for tree: ", length(sp))

  # Distance over ALL taxonomy columns (Kingdom → Species)
  tf <- as.data.frame(taxonomy_filtered, stringsAsFactors = FALSE)
  rownames(tf) <- tf$Species
  dm <- matrix(0, nrow = nrow(tf), ncol = nrow(tf),
                dimnames = list(sp, sp))
  for (i in seq_len(nrow(tf))) {
    for (j in seq_len(nrow(tf))) {
      if (i < j) {
        d_val <- sum(tf[i, ] != tf[j, ], na.rm = TRUE)
        dm[i, j] <- d_val
        dm[j, i] <- d_val
      }
    }
  }
  midpoint.root(nj(as.dist(dm)))
}

# Build and save circus plot with tree and heatmap rings
# ============================================================
build_and_save_circus <- function(primary_p_col, top_n, tag,
                                  show_labels = TRUE) {

  # Select species by primary p-value threshold
  sel <- pval_joined %>%
    mutate(.p = suppressWarnings(as.numeric(.data[[primary_p_col]]))) %>%
    filter(is.finite(.p), .p < opt$alpha) %>%
    arrange(.p)

  if (nrow(sel) < 5)
    stop("Too few significant species for ", primary_p_col,
         " (p < ", opt$alpha, "): ", nrow(sel), call. = FALSE)

  if (is.finite(top_n)) sel <- slice_head(sel, n = top_n)

  all_pcols <- c(ring_slots$p_col, ring_slots$cliff_col)

  df_core <- sel %>%
    transmute(
      Species = clean_species(feature),
      across(any_of(all_pcols), ~ suppressWarnings(as.numeric(.x)))
    ) %>%
    distinct(Species, .keep_all = TRUE)

  # Build phylogenetic tree
  tree <- build_tree(df_core$Species, taxa_combined)

  # Phylum grouping for branch/tip colours
  taxa_filt <- taxa_combined %>%
    filter(Species %in% df_core$Species) %>%
    distinct(Species, .keep_all = TRUE)
  phylum_lists <- split(taxa_filt$Species, taxa_filt$Phylum)

  n_tips   <- length(tree$tip.label)
  tip_size <- if (!is.na(opt$tip_label_size)) {
    opt$tip_label_size
  } else {
    dplyr::case_when(
      n_tips > 80 ~ 1.8,
      n_tips > 50 ~ 2.4,
      n_tips > 30 ~ 2.8,
      TRUE        ~ 3.2
    )
  }

  message("[", tag, if (show_labels) " label" else " nolabel",
          "] n_species=", n_tips, " | n_rings=", n_rings)

  # Base circular tree with phylum coloring
  p <- ggtree(tree, layout = "circular", branch.length = "none",
              open.angle = opt$open_angle, size = 0.45)

  p_base <- groupOTU(p, phylum_lists, "Phylum") +
    aes(color = Phylum) +
    scale_color_manual(
      values   = c(phylum_colors, "0" = "grey50"),
      breaks   = names(phylum_colors),
      na.value = "#BDBDBD",
      name     = "Phylum"
    ) +
    geom_tippoint(size = 1.2) +
    theme(legend.position = "right")

  if (show_labels)
    p_base <- p_base +
      geom_tiplab(aes(label = label), align = FALSE,
                  size = tip_size, hjust = 0, offset = 0.12,
                  fontface = "italic", color = "black")

  # Build and order heatmap data to match tree tip order
  long <- make_dirsig_long(df_core)
  tip_order <- p_base$data %>% filter(isTip) %>% pull(label)
  long <- long %>% mutate(Species = factor(Species, levels = tip_order))

  # Offset: leave room between tips/labels and heatmap ring
  fruit_offset <- if (show_labels) 0.55 else 0.03

  # Append heatmap ring layers
  # All blocks in one geom_fruit for exact column continuity with linear heatmap
  final_plot <- p_base +
    new_scale_fill() +
    geom_fruit(
      data      = long,
      geom      = geom_tile,
      mapping   = aes(y = Species, x = Comparison, fill = DirSig),
      pwidth    = opt$fruit_pwidth,
      offset    = fruit_offset,
      color     = "grey35",
      linewidth = 0.15,
      axis.params = list(
        axis       = "x",
        text.size  = 1.9,
        text.angle = 90,
        hjust      = 1,
        vjust      = 0.5,
        line.size  = 0
      )
    ) +
    scale_fill_manual(
      values = dirsig_colors,
      name   = "Direction by Cliff's \u03b4\n+ p-value tier",
      breaks = dirsig_levels,
      labels = c("Enriched p < 0.001", "Enriched p < 0.01", "Enriched p < 0.05",
                 "N.S.",
                 "Depleted p < 0.05", "Depleted p < 0.01", "Depleted p < 0.001"),
      drop   = FALSE
    ) +
    theme(
      legend.title = element_text(face = "bold", size = 10),
      legend.text  = element_text(size  = 9),
      axis.text    = element_blank(),
      axis.ticks   = element_blank(),
      axis.title   = element_blank(),
      plot.margin  = margin(25, 25, 25, 25)
    )

  # Save plot to PDF and PNG
  label_tag <- if (show_labels) "withlabel" else "nolabel"
  out_pdf   <- file.path(out_dir,
    paste0("circus_combined_", tag, "_", label_tag, ".pdf"))
  out_png   <- sub("\\.pdf$", ".png", out_pdf)

  ggsave(out_pdf, final_plot,
         width = opt$width, height = opt$height, dpi = 300, bg = "white")
  ggsave(out_png, final_plot,
         width = opt$width, height = opt$height, dpi = 200, bg = "white")
  message("Saved: ", basename(out_pdf),
          "  [", opt$width, " x ", opt$height, " in]")
  invisible(out_pdf)
}

# Execute: build plots for EO-CRC and LO-CRC selections
# With and without tip labels; optionally add ALL variant
# ============================================================
top_tag <- if (is.finite(top_n_val)) paste0("TOP", top_n_val) else "ALL"

message(strrep("=", 60))
message("Combined circus plot")
message("  JP rank=", opt$rank, " | JP layer=", opt$layer,
        " | CN layer=", opt$cn_layer)
message("  alpha=", opt$alpha,
        " | top_n=", if (is.finite(top_n_val)) top_n_val else "ALL")
message("  CN rings: ", if (cn_available) "ENABLED" else "DISABLED (files not found)")
message("  Heatmap columns (", n_rings, "): ",
        paste(levels(ring_slots$slot_label), collapse = " | "))
message(strrep("=", 60))

# EO-CRC variant: species selected by p_eoCRC_vs_yHC significance
message("\n── EO-CRC selected species ───────────────────────────")
eo_tag <- paste0("EOCRC_", top_tag, "_RING1SIG")
tryCatch({
  build_and_save_circus("p_eoCRC_vs_yHC", top_n_val, eo_tag, show_labels = TRUE)
  build_and_save_circus("p_eoCRC_vs_yHC", top_n_val, eo_tag, show_labels = FALSE)
}, error = function(e) message("EO-CRC error: ", e$message))

if (is.finite(top_n_val)) {
  tryCatch({
    build_and_save_circus("p_eoCRC_vs_yHC", Inf, "EOCRC_ALL_RING1SIG", show_labels = TRUE)
    build_and_save_circus("p_eoCRC_vs_yHC", Inf, "EOCRC_ALL_RING1SIG", show_labels = FALSE)
  }, error = function(e) message("EO-CRC ALL error: ", e$message))
}

# LO-CRC variant: species selected by p_loCRC_vs_oHC significance
message("\n── LO-CRC selected species ───────────────────────────")
lo_tag <- paste0("LOCRC_", top_tag, "_RING1SIG")
tryCatch({
  build_and_save_circus("p_loCRC_vs_oHC", top_n_val, lo_tag, show_labels = TRUE)
  build_and_save_circus("p_loCRC_vs_oHC", top_n_val, lo_tag, show_labels = FALSE)
}, error = function(e) message("LO-CRC error: ", e$message))

if (is.finite(top_n_val)) {
  tryCatch({
    build_and_save_circus("p_loCRC_vs_oHC", Inf, "LOCRC_ALL_RING1SIG", show_labels = TRUE)
    build_and_save_circus("p_loCRC_vs_oHC", Inf, "LOCRC_ALL_RING1SIG", show_labels = FALSE)
  }, error = function(e) message("LO-CRC ALL error: ", e$message))
}

message("\nDone. Outputs in: ", out_dir)
