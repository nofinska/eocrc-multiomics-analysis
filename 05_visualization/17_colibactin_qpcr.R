#!/usr/bin/env Rscript
# ------------------------------------------------------------
# colibactin_qpcr_2026.R
#
# PURPOSE
#   Boxplot of clbP qPCR data (log10 copies/mL + 1) across four
#   age groups: eoCRC / yHC / loCRC / oHC.
#
#   Visual style matches 08_boxplot_metabolome_japan_log2.R:
#     - White-fill boxplot, coloured outline + median line
#     - Coloured jitter dots (shape = 16), zeros plotted at pseudo level
#     - Log10 y-axis
#     - +/++/+++ and -/--/--- significance bars from MWU p-value + Cliff's delta
#     - theme_metab() (classic, no gridlines, large axis text)
#
# OUTPUT
#   results/03_statistics/japan/01_mwu/qpcr/clbP/
#     mwu_log10_clbP_pairs.tsv
#     boxplot_clbP_four_group.pdf / .png
# ------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(stringr)
})

# Setup output directory and palettes
outdir <- "results/03_statistics/japan/01_mwu/qpcr/clbP"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Load palette (expects color_palette$four_group with eoCRC/loCRC/yHC/oHC)
source("scripts/utils/color_palette_japan.R")
stopifnot(exists("color_palette"), "four_group" %in% names(color_palette))
pal4 <- color_palette$four_group
stopifnot(all(c("eoCRC","loCRC","yHC","oHC") %in% names(pal4)))

# Load and prepare qPCR data
data_raw <- read_tsv(
  "data/raw/clbp_qpcr_result.tsv",
  locale        = locale(encoding = "ISO-8859-1"),
  show_col_types = FALSE
)

# Filter out low-DNA samples
data_raw <- data_raw %>% filter(`use_no` != "no")

# Numeric conversion
data_raw <- data_raw %>%
  mutate(
    Ct_value         = as.numeric(Ct_value),
    quant_val        = as.numeric(`Quantitative_value(copies/mL)`),
    dna_conc         = as.numeric(`DNA_concentration(ng/µL)`)
  )

# Average technical replicates per sample
avg_data <- data_raw %>%
  group_by(sample_id) %>%
  summarise(
    across(c(dna_conc, Ct_value, quant_val), ~ mean(.x, na.rm = TRUE)),
    across(!c(dna_conc, Ct_value, quant_val), ~ dplyr::first(.x)),
    .groups = "drop"
  ) %>%
  # Replace NA in numeric columns with 0
  mutate(across(c(dna_conc, Ct_value, quant_val), ~ ifelse(is.na(.x), 0, .x)))

# Standardize group labels and set factor order
group_levels <- c("eoCRC", "yHC", "loCRC", "oHC")

avg_data <- avg_data %>%
  mutate(
    age_groups = case_when(
      age_groups %in% c("eocrc","eoCRC") ~ "eoCRC",
      age_groups %in% c("locrc","loCRC") ~ "loCRC",
      age_groups %in% c("yhc","yHC")     ~ "yHC",
      age_groups %in% c("ohc","oHC")     ~ "oHC",
      TRUE                               ~ as.character(age_groups)
    ),
    age_groups = factor(age_groups, levels = group_levels),
    # abundance column name matches build_boxplot expectation
    abundance  = quant_val + 1    # +1 before log10; pseudo handled inside builder
  ) %>%
  filter(!is.na(age_groups))

# Perform Mann-Whitney U tests (two-sided, on log10 scale)
pairs_list <- list(
  c("eoCRC", "yHC"),
  c("loCRC", "oHC"),
  c("eoCRC", "loCRC"),
  c("yHC",   "oHC")
)

mwu_one <- function(df, g1, g2) {
  x1 <- log10(df %>% filter(age_groups == g1) %>% pull(abundance))
  x2 <- log10(df %>% filter(age_groups == g2) %>% pull(abundance))
  x1 <- x1[is.finite(x1)]; x2 <- x2[is.finite(x2)]
  wt <- wilcox.test(x1, x2, alternative = "two.sided", exact = FALSE)

  # Calculate Cliff's delta
  n1 <- length(x1); n2 <- length(x2)
  concordant  <- sum(outer(x1, x2, ">"))
  discordant  <- sum(outer(x1, x2, "<"))
  cliff_delta <- (concordant - discordant) / (n1 * n2)

  tibble(
    pair        = paste0(g1, "_vs_", g2),
    group1      = g1,
    group2      = g2,
    n1          = n1,
    n2          = n2,
    W           = unname(wt$statistic),
    p_value     = wt$p.value,
    cliff_delta = cliff_delta
  )
}

mwu_res <- bind_rows(lapply(pairs_list, \(pp) mwu_one(avg_data, pp[1], pp[2]))) %>%
  mutate(p_adj_fdr = p.adjust(p_value, method = "fdr"))

write_tsv(mwu_res, file.path(outdir, "mwu_log10_clbP_pairs.tsv"))
message("MWU results → ", file.path(outdir, "mwu_log10_clbP_pairs.tsv"))

# Plot helper functions (matched to metabolome/virulence scripts)

# Generate significance symbols
symfun <- function(p, cliff) {
  if (is.na(p) || p >= 0.05 || is.na(cliff)) return("")
  level <- if (p < 0.001) 3 else if (p < 0.01) 2 else 1
  if      (cliff > 0) paste(rep("+", level), collapse = "")
  else if (cliff < 0) paste(rep("-", level), collapse = "")
  else ""
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# Add significance bars
add_sig_bars <- function(p, sub_nz, group_col, comps) {
  active <- Filter(function(z) nzchar(z$sym %||% ""), comps)
  if (length(active) == 0) return(p)

  global_max <- max(sub_nz$plot_value, na.rm = TRUE)
  if (!is.finite(global_max) || global_max <= 0) return(p)

  step <- global_max * 0.30

  for (i in seq_along(active)) {
    cmp   <- active[[i]]
    label <- cmp$sym
    x1    <- cmp$x1;  x2 <- cmp$x2
    y_bar <- global_max + step * i
    y_txt <- y_bar * 1.10

    p <- p +
      annotate("segment",
               x = x1, xend = x2, y = y_bar, yend = y_bar,
               linewidth = 0.9, colour = "black") +
      annotate("segment",
               x = x1, xend = x1, y = y_bar * 0.95, yend = y_bar,
               linewidth = 0.9, colour = "black") +
      annotate("segment",
               x = x2, xend = x2, y = y_bar * 0.95, yend = y_bar,
               linewidth = 0.9, colour = "black") +
      annotate("text",
               x = mean(c(x1, x2)), y = y_txt,
               label = label, size = 9, fontface = "bold", colour = "black")
  }
  p
}

# Theme (matching boxplot scripts)
theme_metab <- function(base_size = 14) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      plot.title       = element_text(size = 25, hjust = 0.5, face = "bold.italic",
                                      margin = margin(b = 18)),
      axis.title.y     = element_text(size = 23, face = "bold", angle = 90,
                                      vjust = 0.5, margin = margin(r = 10)),
      axis.title.x     = element_text(size = 23, face = "bold"),
      axis.text.x      = element_text(size = 21, colour = "black",
                                      angle = 0, hjust = 0.5),
      axis.text.y      = element_text(size = 21, colour = "black"),
      panel.grid       = element_blank(),
      panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.8),
      plot.background  = element_rect(fill = "white", colour = NA),
      legend.position  = "none",
      plot.margin      = margin(40, 20, 20, 20)
    )
}

# Core boxplot function (zeros at pseudo level)
build_boxplot_qpcr <- function(df, group_col, levels_vec, pal, ylab,
                                title, x_labels = NULL) {
  pos    <- df$abundance[is.finite(df$abundance) & df$abundance > 0]
  pseudo <- if (length(pos) > 0) min(pos) / 2 else 1e-6

  df <- df %>%
    mutate(
      grp_f      = factor(.data[[group_col]], levels = levels_vec),
      is_nonzero = is.finite(abundance) & abundance > 0,
      plot_value = ifelse(is_nonzero, abundance, pseudo)
    ) %>%
    filter(!is.na(grp_f), is.finite(plot_value))

  sub_nz <- filter(df, is_nonzero)
  sub_z  <- filter(df, !is_nonzero)

  if (is.null(x_labels))
    x_labels <- setNames(levels_vec, levels_vec)

  p <- ggplot() +
    geom_boxplot(
      data      = sub_nz,
      mapping   = aes(x = grp_f, y = plot_value, colour = grp_f),
      fill      = "white",
      width     = 0.55,
      linewidth = 0.9,
      outlier.shape = NA
    ) +
    geom_jitter(
      data    = sub_nz,
      mapping = aes(x = grp_f, y = plot_value, colour = grp_f),
      width   = 0.20, size = 2.5, alpha = 0.85, shape = 16
    ) +
    # Zero values plotted at pseudo level
    { if (nrow(sub_z) > 0)
        geom_jitter(
          data    = sub_z,
          mapping = aes(x = grp_f, y = plot_value, colour = grp_f),
          width   = 0.25, height = 0,
          size = 2.0, alpha = 0.65, shape = 16
        )
      else list()
    } +
    scale_y_continuous(trans = "log10") +
    scale_colour_manual(values = pal) +
    scale_x_discrete(labels = x_labels) +
    theme_metab() +
    labs(title = title, x = "Groups",
         y = ylab)

  list(p = p, sub_nz = sub_nz, group_col = "grp_f")
}

# Build four-group plot with significance bars
ylab <- expression(log[10](copies/mL + 1))

# Generate x-axis labels with sample counts
n_by_group <- avg_data %>%
  count(age_groups, name = "n") %>%
  mutate(lbl = paste0(as.character(age_groups), "\n(n=", n, ")"))
x_labels <- setNames(n_by_group$lbl, as.character(n_by_group$age_groups))

# Build comparisons for significance bars
pos_map <- setNames(seq_along(group_levels), group_levels)

get_stats <- function(g1, g2) {
  row <- mwu_res %>% filter(group1 == g1, group2 == g2)
  list(p = row$p_value[1], cliff = row$cliff_delta[1])
}

comps <- list(
  list(pair = "eoCRC_vs_yHC",   x1 = pos_map["eoCRC"], x2 = pos_map["yHC"]),
  list(pair = "loCRC_vs_oHC",   x1 = pos_map["loCRC"], x2 = pos_map["oHC"]),
  list(pair = "eoCRC_vs_loCRC", x1 = pos_map["eoCRC"], x2 = pos_map["loCRC"]),
  list(pair = "yHC_vs_oHC",     x1 = pos_map["yHC"],   x2 = pos_map["oHC"])
)

comps <- lapply(comps, function(z) {
  parts <- strsplit(z$pair, "_vs_")[[1]]
  st    <- get_stats(parts[1], parts[2])
  z$sym <- symfun(st$p, st$cliff)
  z
})

res <- build_boxplot_qpcr(
  df         = avg_data,
  group_col  = "age_groups",
  levels_vec = group_levels,
  pal        = pal4,
  ylab       = ylab,
  title      = "clbP (qPCR)",
  x_labels   = x_labels
)

final_plot <- add_sig_bars(res$p, res$sub_nz, res$group_col, comps)

# Save plots
out_pdf <- file.path(outdir, "boxplot_clbP_four_group.pdf")
out_png <- file.path(outdir, "boxplot_clbP_four_group.png")

ggsave(out_pdf, final_plot, width = 7.5, height = 9, dpi = 300, bg = "white")
ggsave(out_png, final_plot, width = 7.5, height = 9, dpi = 300, bg = "white")

message("DONE")
message("MWU table : ", file.path(outdir, "mwu_log10_clbP_pairs.tsv"))
message("Plot PDF  : ", out_pdf)
message("Plot PNG  : ", out_png)
