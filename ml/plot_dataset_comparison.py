#!/usr/bin/env python3
# Dataset comparison ROC and PR plots.
# For each cohort and layer, overlays all available omics datasets on the same axes
# to compare classification performance across data types.

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.font_manager as _fmgr

def _set_preferred_font():
    preferred = ["Helvetica", "Arial", "DejaVu Sans"]
    available = {f.name for f in _fmgr.fontManager.ttflist}
    for font in preferred:
        if font in available:
            matplotlib.rcParams['font.family'] = font
            return font
    return "DejaVu Sans"

_set_preferred_font()
matplotlib.rcParams['font.family'] = 'DejaVu Sans'
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype']  = 42
matplotlib.rcParams['font.size']    = 11

FS_TITLE  = 12
FS_LABEL  = 12
FS_TICK   = 11
FS_LEGEND = 9
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from scripts.utils.color_palette import DATASET_COLORS, DATASET_LINEWIDTHS, DATASET_LABELS
from scripts.ml.ml_core import (
    pr_curve_with_ci,
    save_png_pdf, ensure_dir,
)
from sklearn.metrics import average_precision_score

# ── Constants ────────────────────────────────────────────────

PAIRS = ["eocrc_vs_yhc", "locrc_vs_ohc"]

PAIR_TITLES = {
    "eocrc_vs_yhc": "EO-CRC vs yHC",
    "locrc_vs_ohc": "LO-CRC vs oHC",
}

# Datasets in the order they should appear in legend
DATASET_ORDER = ["metaG", "metaB", "ko", "species_ko", "species_metaB", "all"]

N_BOOT  = 1000
PR_GRID = 200
SEED    = 42

# ── Load helpers ────────────────────────────────────────────

def _load_oof(results_root: Path, cohort: str, layer: str,
              dataset: str, pair: str) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """Load OOF predictions (oof_predictions.csv)."""
    fp = results_root / cohort / layer / dataset / pair / "oof_predictions.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp)
    if "y_true" not in df.columns or "y_score" not in df.columns:
        return None
    return df["y_true"].to_numpy(), df["y_score"].to_numpy()


# ── Single-panel drawing ────────────────────────────────────

def _draw_pr_panel(
    ax,
    results_root: Path,
    cohort: str,
    layer: str,
    pair: str,
    datasets: List[str],
    title: str,
) -> bool:
    any_plotted = False
    baseline_val = None
    for ds in datasets:
        data = _load_oof(results_root, cohort, layer, ds, pair)
        if data is None:
            continue
        y_true, y_score = data
        if len(np.unique(y_true)) < 2:
            continue
        rg, prec, lo, hi, auprc, auprc_lo, auprc_hi, _ = pr_curve_with_ci(
            y_true, y_score, n_boot=N_BOOT, seed=SEED, n_grid=PR_GRID
        )
        color = DATASET_COLORS[ds]
        lw    = DATASET_LINEWIDTHS[ds]
        label = f"{DATASET_LABELS[ds]}  AUPRC={auprc:.3f}"
        ax.plot(rg, prec, color=color, linewidth=lw, label=label)
        if baseline_val is None:
            baseline_val = float(np.mean(y_true))
        any_plotted = True

    if any_plotted:
        if baseline_val is not None:
            ax.hlines(baseline_val, 0, 1, colors="lightgrey",
                      linestyles="--", linewidth=1,
                      label=f"Baseline ({baseline_val:.3f})")
        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.set_xlabel("Recall", fontsize=9)
        ax.set_ylabel("Precision", fontsize=9)
        ax.set_title(title, fontsize=10)
        ax.legend(fontsize=7, loc="upper right")
    return any_plotted


# ── 4-panel figure ──────────────────────────────────────────

def make_4panel(
    results_root: Path,
    cohort: str,
    layer_primary: str,
    layer_robust: str,
    out_path: Path,
    datasets_primary: List[str],
    datasets_robust: List[str],
    col_titles: Tuple[str, str],
) -> None:
    """4-panel (2 pairs x 2 layers) with all datasets overlaid per panel."""
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    fig.subplots_adjust(hspace=0.38, wspace=0.32)

    for row, pair in enumerate(PAIRS):
        for col, (layer, datasets, col_title) in enumerate([
            (layer_primary, datasets_primary, col_titles[0]),
            (layer_robust,  datasets_robust,  col_titles[1]),
        ]):
            ax = axes[row, col]
            title = f"{PAIR_TITLES[pair]}\n{col_title}"
            plotted = _draw_pr_panel(ax, results_root, cohort, layer, pair, datasets, title)
            if not plotted:
                ax.text(0.5, 0.5, "No data", ha="center", va="center",
                        transform=ax.transAxes, color="grey")
                ax.set_title(title, fontsize=10)

    fig.suptitle(
        f"Precision-Recall curves by omics dataset  ·  {cohort.title()} cohort",
        fontsize=14, fontweight="bold", y=1.01,
    )
    fig.tight_layout()
    ensure_dir(out_path.parent)
    save_png_pdf(fig, out_path)
    plt.close(fig)
    print(f"  [OK] {out_path.name}")


# ── Main ─────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description="Dataset comparison ROC + PR plots (4-panel)."
    )
    ap.add_argument("--results_root", default="results/ml/withinpair")
    ap.add_argument("--cohort",        default="japan")
    ap.add_argument("--layer_primary", default="matched_metab",
                    help="Primary layer (full multi-omics). Default: matched_metab")
    ap.add_argument("--layer_robust",  default="unmatched",
                    help="Robustness layer. Default: unmatched")
    args = ap.parse_args()

    results_root   = Path(args.results_root)
    cohort         = args.cohort.lower()
    layer_primary  = args.layer_primary
    layer_robust   = args.layer_robust

    # All datasets for primary layer (has metabolomics)
    datasets_primary = DATASET_ORDER   # metaG, metaB, ko, species_ko, species_metaB, all

    # Robustness layer: no metabolomics → skip metaB, species_metaB, all
    datasets_robust  = ["metaG", "ko", "species_ko"]

    col_titles = (
        f"{layer_primary.replace('_', ' ').title()}  (n=270)",
        f"{layer_robust.replace('_', ' ').title()}  (robustness)",
    )

    out_dir = results_root / "dataset_comparison" / cohort

    print(f"\n=== Dataset comparison plots: {cohort} ===")
    make_4panel(
        results_root   = results_root,
        cohort         = cohort,
        layer_primary  = layer_primary,
        layer_robust   = layer_robust,
        out_path       = out_dir / f"dataset_comparison_pr_4panel.png",
        datasets_primary = datasets_primary,
        datasets_robust  = datasets_robust,
        col_titles     = col_titles,
    )

    # Also generate per-pair single plots for each layer
    # (useful for individual figure panels in the paper)
    print("\n=== Per-pair single plots ===")
    for layer, datasets in [
        (layer_primary, datasets_primary),
        (layer_robust,  datasets_robust),
    ]:
        for pair in PAIRS:
            fig, ax = plt.subplots(figsize=(6, 5))
            title = f"{PAIR_TITLES[pair]}  ·  {cohort.title()} {layer}"
            plotted = _draw_pr_panel(ax, results_root, cohort, layer, pair, datasets, title)
            if plotted:
                out_fp = out_dir / layer / f"pr_{pair}.png"
                ensure_dir(out_fp.parent)
                save_png_pdf(fig, out_fp)
                print(f"  [OK] {layer}/pr_{pair}")
            else:
                print(f"  [SKIP] no data: {cohort}/{layer}/{pair}")
            plt.close(fig)

    print("\nDONE. Results saved to:", out_dir)


if __name__ == "__main__":
    main()
