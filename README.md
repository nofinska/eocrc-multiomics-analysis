# Multi-omics Analysis of Early-Onset Colorectal Cancer

Analysis code for a multi-omics study comparing early-onset and late-onset colorectal cancer (CRC) across Japan and China cohorts. The pipeline integrates shotgun metagenomics (taxonomic and functional profiles), metabolomics, and virulence gene abundance into statistical comparisons and machine learning classifiers.

---

## Study design

Participants are divided into four groups based on age and disease status:

| Label | Description |
|-------|-------------|
| EO-CRC | Early-onset CRC (diagnosed under the age cutoff) |
| LO-CRC | Late-onset CRC |
| yHC    | Young healthy controls, age-matched to EO-CRC |
| oHC    | Older healthy controls, age-matched to LO-CRC |

Primary comparisons are EO-CRC vs yHC and LO-CRC vs oHC. Additional cross-age comparisons (EO-CRC vs LO-CRC, yHC vs oHC) and stage-stratified analyses (S0, SI–II, SIII–IV; Japan only) are included. The China cohort has no stage data.

Samples were matched by age and sex using propensity score matching before statistical analysis and machine learning. Two analytical layers are used throughout: a **matched** layer (metagenomics available for all samples) and a **matched_metab** layer (subset with metabolomics available).

---

## Repository structure

```
scripts/
├── 00_upstream/          # Raw read QC, metagenome profiling, gene/virulence annotation
├── 01_preprocessing/     # Normalisation and prevalence filtering of MetaPhlAn4 profiles
├── 02_matching/          # Propensity score matching and sample subset selection
├── 03_eda/               # Alpha (Observed) and beta (Bray-Curtis) diversity — reported metrics
├── 04_statistics/        # Mann-Whitney U tests, effect sizes, results merging
├── 05_visualization/     # All publication figures (volcano, violin, boxplot, circus plots)
├── ml/                   # Random Forest classifiers and transfer analyses
├── utils/                # Shared colour palettes (R and Python)
├── exploratory/          # Scripts not part of the paper:
│   ├── sensitivity/      # KO prevalence filter and top-N feature sensitivity checks
│   ├── supplementary/    # Supplementary figures
│   ├── 03_alpha_diversity_extended.R   # Shannon + Simpson + Observed (extended EDA)
│   └── 04_beta_diversity_extended.R   # Bray-Curtis + Jaccard + Aitchison (extended EDA)
├── install.R             # Installs all R packages via renv
└── renv.lock             # Pinned R package versions
```

Scripts within each folder are numbered in the order they should be run. The `exploratory/` folder contains scripts used during data exploration that do not appear in the paper.

---

## Dependencies

### R

R version 4.3 or later is required. All package versions are pinned in `renv.lock`. To restore the exact environment:

```r
install.packages("renv")
renv::restore()
```

Key packages: `MatchIt`, `vegan`, `phyloseq`, `ggplot2`, `dplyr`, `tidyr`, `data.table`, `coin`, `effsize`.

### Python

Python 3.9 or later. Install dependencies with:

```bash
pip install -r requirements.txt
```

Key packages: `scikit-learn`, `pandas`, `numpy`, `matplotlib`, `scipy`.

The `ml/` and `utils/` folders are importable as Python modules. Run scripts from the project root so that `from scripts.ml.ml_core import ...` resolves correctly:

```bash
python scripts/ml/01_run_withinpair_cv.py --cohort japan --layer matched
```

---

## Pipeline

### 00 — Upstream metagenome processing

Raw Illumina reads were processed using the pipeline in `00_upstream/`. Steps:

1. Read QC: ambiguous base removal (seqkit), PhiX removal (bowtie2), adapter trimming and quality filtering (cutadapt + fastp), human genome decontamination (bowtie2)
2. Taxonomic profiling: MetaPhlAn4 (database: Oct 2022)
3. Gene catalogue construction: assembly (IDBA-UD), de-novo gene prediction (MetaGeneMark), length filtering
4. Functional annotation: alignment against KEGG (DIAMOND, 2023 retrieval) for KO profiles; alignment against IGC (bwa-mem2) with HMM-guided virulence gene retrieval (Wirbel et al. gene set)

Tool versions are recorded in `00_upstream/README.md`.

### 01 — Preprocessing

`clean_metag_relab_by_rank.R` filters the MetaPhlAn4 relative abundance tables by taxonomic rank (species by default). Features failing the prevalence floor (default: 5% of samples) or abundance floor (default: 0.01% mean relative abundance) are dropped. The script accepts `--rank`, `--prev`, and `--abund` arguments and writes separate outputs for Japan and China.

Matching is performed separately for each comparison pair (EO-CRC vs yHC; LO-CRC vs oHC) using the `MatchIt` package (`method = "optimal"`, `ratio = 2`, covariates: age and sex, distance estimated by logistic regression). Scripts:

- `01_match_japan_from_metadata.R` — runs matching and saves matched sample IDs, balance tables, and love plots
- `02_subset_metag_metab_balance.R` — identifies the subset of matched samples that also have metabolomics data and verifies that age/sex balance is preserved after subsetting
- `run_matching.R` — wrapper that runs both scripts in sequence

### 03 — Exploratory data analysis

- `03_alpha_diversity.R` — Observed species richness per sample (reported metric). Pairwise Wilcoxon tests across all group combinations with BH correction. Optional prevalence filtering controlled by `--mode` and `--prev` flags. Extended versions with Shannon and Simpson indices are in `exploratory/`.
- `04_beta_diversity.R` — PCoA on Bray-Curtis distances (reported metric). PERMANOVA (adonis2, 999 permutations) reports R² and p-value per comparison; betadisper tests whether significant PERMANOVA results reflect true community shifts rather than differences in within-group dispersion. Extended versions with Jaccard and Aitchison distances are in `exploratory/`.

### 04 — Statistical comparisons

`01_mwu_universal.R` performs pairwise Mann–Whitney U tests across four data types: metagenomics species (metaG), KEGG orthologs (KO), metabolomics (metaB), and virulence genes. Effect sizes are reported using Cliff’s delta. Raw p-values are computed at this stage.

`02_merge_mwu_results.R` aggregates results across all comparisons and datasets and applies multiple testing correction using the Benjamini–Hochberg FDR procedure within each comparison pair.

**Example usage (Japan cohort):**

```bash
# Run MWU tests (species level)
Rscript scripts/04_statistics/01_mwu/01_mwu_universal.R \
  --cohort japan --layer matched --dataset metag --rank species \
  --abundance_floor 1e-5 --prevalence_floor 0.05

# Merge results and apply FDR correction
Rscript scripts/04_statistics/01_mwu/02_merge_mwu_results.R \
  --input_dir results/04_statistics/japan/01_mwu/metag/species/matched \
  --dataset metag --cohort japan --label species --layer matched \
  --include_fdr TRUE
```

### 05 — Visualisation

Scripts are numbered in figure order. Key scripts:

| Script | Output |
|--------|--------|
| `01_volcano_batch.R` | Volcano plots (Cliff's Delta vs –log₁₀ FDR) for all comparisons |
| `02_violin_four_group.R` | Violin plots for the four-group layout |
| `03_violin_stage_panel.R` | Stage-stratified violin plots (Japan only) |
| `07–09_circus_plot_*.R` | Circus plots showing overlapping significant features across pairs in a circular taxonomy-based hierarchical tree + heatmap|
| `11_boxplot_metabolome_japan.R` | Per-metabolite boxplots (Japan) |
| `12–13_boxplot_virulence_*.R` | Virulence gene abundance per cohort |
| `16_dotplot_pathway_enrichment.R` | KEGG pathway enrichment dot plot |
| `17_colibactin_qpcr.R` | qPCR validation of colibactin biosynthesis genes |

### ml — Machine learning

Random Forest classifiers (scikit-learn `RandomForestClassifier`, 500 trees) are trained and evaluated using repeated out-of-fold (OOF) cross-validation. AUPRC is used and the feature importance is averaged across folds.

Four datasets are supported: `metaG` (species), `metaB` (metabolomics), `ko` (KEGG orthologs), and combinations (`species_ko`, `species_metaB`, `all`). China has no metabolomics, so cross-cohort analyses use only `metaG`, `ko`, and `species_ko`.

**Entry-point scripts (run in order):**

| Script | Analysis |
|--------|----------|
| `01_run_withinpair_cv.py` | Within-pair OOF CV — primary classification results |
| `02_run_withinage_cv.py` | Within-age-group CV (EO-CRC vs LO-CRC; yHC vs oHC) |
| `03_run_cross_age.py` | Cross-age transfer: train on one age group, test on the other |
| `04_run_cross_cohort.py` | Cross-cohort transfer: train on Japan, test on China (and reverse) |

**Plotting scripts** (`plot_combined_pr.py`, `plot_dataset_comparison.py`, `plot_venn_overlaps.py`) read saved predictions and feature importance files and write Precision-Recall curve figures as PNG + PDF.

**Sensitivity scripts** `exploratory/` are not part of the main analysis pipeline. See `exploratory/sensitivity/` for KO prevalence filter and top-N feature sensitivity checks

---

## Data availability

Raw sequencing data are deposited at DDBJ BioProject as PRJDB19991 and PRJDB37508. 

---

## Reproducibility notes

- R package versions are pinned via `renv.lock`. Run `renv::restore()` before executing any R script.
- Python package versions are listed in `requirements.txt`.
- All scripts are run individually in the numbered order within each folder. There is no single entry-point script; this is intentional, as each step involves manual inspection of intermediate outputs before proceeding.
- Random seeds are set explicitly in all machine learning scripts (`SEED = 42`).
