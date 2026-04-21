#!/usr/bin/env python3
# Precision-Recall and ROC curve plots for cross-age and cross-cohort comparisons.
# Each function handles one context (per-dataset, combined, or dataset comparison)
# and writes both PNG and PDF output.

from __future__ import annotations
import argparse
from pathlib import Path
from typing import List, Optional, Tuple
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ── Global style ─────────────────────────────────────────────
matplotlib.rcParams['font.family']  = 'DejaVu Sans'
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype']  = 42
matplotlib.rcParams['font.size']    = 13

FS_TITLE  = 15
FS_LABEL  = 14
FS_TICK   = 13
FS_LEGEND = 11

from scripts.utils.color_palette import JAPAN, CHINA, DATASET_COLORS, DATASET_LABELS
from scripts.ml.ml_core import pr_curve_with_ci, save_png_pdf, ensure_dir

# ── Constants ────────────────────────────────────────────────

PAIRS = ["eocrc_vs_yhc", "locrc_vs_ohc"]
PAIR_LABELS = {
    "eocrc_vs_yhc": "EO-CRC vs yHC",
    "locrc_vs_ohc": "LO-CRC vs oHC",
}
PAIR_LS = {
    "eocrc_vs_yhc": "-",
    "locrc_vs_ohc": "--",
}
DIRECTION_SHORT = {
    "train_young_test_old": "Young\u2192Old",
    "train_old_test_young": "Old\u2192Young",
}
DIR_LS = {
    "train_young_test_old": "-",
    "train_old_test_young": "--",
}

N_BOOT  = 1000
PR_GRID = 200
SEED    = 42

# ── Helpers ──────────────────────────────────────────────────

def _load(fp: Path) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    if not fp.exists():
        return None
    df = pd.read_csv(fp)
    if "y_true" not in df.columns or "y_score" not in df.columns:
        return None
    return df["y_true"].to_numpy(), df["y_score"].to_numpy()


def _pr(y_true, y_score):
    return pr_curve_with_ci(y_true, y_score, n_boot=N_BOOT, seed=SEED, n_grid=PR_GRID)


def _ca_path(root, cohort, layer, dataset, direction, train_pair, test_pair):
    return (root / cohort / layer / dataset
            / f"{direction}__{train_pair}__to__{test_pair}" / "predictions.csv")


def _cc_path(root, direction_tag, dataset, pair):
    return root / direction_tag / dataset / pair / "test_external_predictions.csv"


def _style_ax(ax, curve_type: str, ylabel: bool = True):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel(
        "Recall" if curve_type == "pr" else "1 \u2212 Specificity",
        fontsize=FS_LABEL,
    )
    if ylabel:
        ax.set_ylabel(
            "Precision" if curve_type == "pr" else "Sensitivity",
            fontsize=FS_LABEL,
        )
    ax.tick_params(labelsize=FS_TICK)
    # Full black box frame
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_edgecolor("black")
        spine.set_linewidth(1.2)


def _ref_line(ax, curve_type, baseline=None):
    if curve_type == "pr" and baseline is not None:
        ax.hlines(baseline, 0, 1, colors="lightgrey", linestyles=":",
                  linewidth=1, label=f"Baseline ({baseline:.3f})")
    elif curve_type == "roc":
        ax.plot([0, 1], [0, 1], color="lightgrey", ls=":", lw=1)


def _add_style_key(ax, datasets: List[str], dir_legend: dict):
    """Compact legend: dataset colours and direction line styles."""
    handles = (
        [Line2D([0], [0], color=DATASET_COLORS.get(ds, "grey"), lw=2.5,
                label=DATASET_LABELS.get(ds, ds))
         for ds in datasets]
        + [Line2D([0], [0], color="grey", lw=2, ls=ls, label=lbl)
           for ls, lbl in dir_legend.items()]
    )
    ax.legend(
        handles=handles, loc="upper left",
        fontsize=FS_LEGEND - 1, framealpha=0.85,
        title="Colour\u2009=\u2009dataset\u2002|\u2002Style\u2009=\u2009direction",
        title_fontsize=FS_LEGEND - 2,
    )


# ── A. CROSS-AGE: one plot per dataset ──────────────────────

def plot_cross_age_dataset(root, cohort, layer, dataset, out_dir,
                            dir_colors):
    # Two canonical directions — label fully describes train and test
    combos = [
        ("train_young_test_old", "eocrc_vs_yhc", "locrc_vs_ohc",
         "Train: EO-CRC/yHC \u2192 Test: LO-CRC/oHC", "-"),
        ("train_old_test_young", "locrc_vs_ohc", "eocrc_vs_yhc",
         "Train: LO-CRC/oHC \u2192 Test: EO-CRC/yHC", "--"),
    ]
    fig, ax = plt.subplots(figsize=(7, 5.5))
    plotted = False
    baseline = None

    for direction, train_pair, test_pair, lbl, ls in combos:
        fp = _ca_path(root, cohort, layer, dataset, direction, train_pair, test_pair)
        data = _load(fp)
        if data is None:
            print(f"  [SKIP] {fp}")
            continue
        y_true, y_score = data
        color = dir_colors[direction]
        rg, prec, _, _, auprc, alo, ahi, _ = _pr(y_true, y_score)
        ax.plot(rg, prec, color=color, linestyle=ls, lw=2,
                label=f"{lbl}  AUPRC={auprc:.3f} ({alo:.3f}\u2013{ahi:.3f})")
        if baseline is None:
            baseline = float(np.mean(y_true))
        plotted = True

    if not plotted:
        plt.close(fig)
        return

    _ref_line(ax, "pr", baseline)
    # Single legend — label is already fully self-descriptive, no style key needed
    ax.legend(loc="lower right", fontsize=FS_LEGEND, framealpha=0.9)
    _style_ax(ax, "pr")
    ax.set_title(
        f"Cross-age Precision-Recall | {cohort} {layer} | "
        f"{DATASET_LABELS.get(dataset, dataset)}",
        fontsize=FS_TITLE,
    )
    fig.tight_layout()
    ensure_dir(out_dir)
    save_png_pdf(fig, out_dir / f"cross_age_pr_{dataset}.png")
    plt.close(fig)
    print(f"  [OK] cross_age_pr_{dataset}")


# ── B. CROSS-COHORT per dataset ────────────────────────────

def plot_crosscohort_dataset(root, dataset, pair, out_dir,
                              jp_layer, cn_layer):
    dir_jp = f"japan_{jp_layer}__to__china_{cn_layer}"
    dir_cn = f"china_{cn_layer}__to__japan_{jp_layer}"
    color  = DATASET_COLORS.get(dataset, "#333333")
    entries = [
        (dir_jp, "-",  "Japan \u2192 China"),
        (dir_cn, "--", "China \u2192 Japan"),
    ]
    fig, ax = plt.subplots(figsize=(6, 5.5))
    plotted = False
    baseline = None

    for dir_tag, ls, lbl in entries:
        fp = _cc_path(root, dir_tag, dataset, pair)
        data = _load(fp)
        if data is None:
            print(f"  [SKIP] {fp}")
            continue
        y_true, y_score = data
        rg, prec, _, _, auprc, alo, ahi, _ = _pr(y_true, y_score)
        ax.plot(rg, prec, color=color, linestyle=ls, lw=2,
                label=f"{lbl}  AUPRC={auprc:.3f} ({alo:.3f}\u2013{ahi:.3f})")
        if baseline is None:
            baseline = float(np.mean(y_true))
        plotted = True

    if not plotted:
        plt.close(fig)
        return

    _ref_line(ax, "pr", baseline)
    ax.legend(loc="lower right", fontsize=FS_LEGEND, framealpha=0.9)
    _style_ax(ax, "pr")
    ax.set_title(
        f"Cross-cohort Precision-Recall | "
        f"{DATASET_LABELS.get(dataset, dataset)} | {PAIR_LABELS[pair]}",
        fontsize=FS_TITLE,
    )
    fig.tight_layout()
    ensure_dir(out_dir)
    save_png_pdf(fig, out_dir / f"crosscohort_pr_{dataset}_{pair}.png")
    plt.close(fig)
    print(f"  [OK] crosscohort_pr_{dataset}_{pair}")


# ── C. CROSS-COHORT COMBINED 2-panel ────────────────────────

def plot_crosscohort_combined(root, datasets, out_dir,
                               jp_layer, cn_layer):
    dir_jp = f"japan_{jp_layer}__to__china_{cn_layer}"
    dir_cn = f"china_{cn_layer}__to__japan_{jp_layer}"
    direction_entries = [
        (dir_jp, "-",  "Japan \u2192 China"),
        (dir_cn, "--", "China \u2192 Japan"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5), sharey=True)
    any_plotted = False

    for col, pair in enumerate(PAIRS):
        ax = axes[col]
        plotted = False
        baseline = None

        for dataset in datasets:
            color  = DATASET_COLORS.get(dataset, "#333333")
            ds_lbl = DATASET_LABELS.get(dataset, dataset)
            for dir_tag, ls, dir_lbl in direction_entries:
                fp = _cc_path(root, dir_tag, dataset, pair)
                data = _load(fp)
                if data is None:
                    print(f"  [SKIP] {fp}")
                    continue
                y_true, y_score = data
                rg, prec, _, _, auprc, alo, ahi, _ = _pr(y_true, y_score)
                ax.plot(rg, prec, color=color, linestyle=ls, lw=2,
                        label=f"{ds_lbl} | {dir_lbl}  AUPRC={auprc:.3f} ({alo:.3f}\u2013{ahi:.3f})")
                if baseline is None:
                    baseline = float(np.mean(y_true))
                plotted = True

        if not plotted:
            ax.set_visible(False)
            continue
        any_plotted = True

        _ref_line(ax, "pr", baseline)
        ax.set_title(f"{PAIR_LABELS[pair]}", fontsize=FS_TITLE)
        _style_ax(ax, "pr", ylabel=(col == 0))
        score_leg = ax.legend(loc="lower right", fontsize=FS_LEGEND, framealpha=0.9)
        ax.add_artist(score_leg)
        if col == 1:
            _add_style_key(ax, datasets,
                           {"-": "Japan \u2192 China", "--": "China \u2192 Japan"})
            ax.add_artist(score_leg)

    if not any_plotted:
        plt.close(fig)
        return

    fig.suptitle(
        f"Cross-cohort Precision-Recall (combined) | "
        f"Japan {jp_layer} \u2194 China {cn_layer}",
        fontsize=FS_TITLE + 1, y=1.01,
    )
    fig.tight_layout()
    ensure_dir(out_dir)
    save_png_pdf(fig, out_dir / f"crosscohort_pr_combined.png")
    plt.close(fig)
    print(f"  [OK] crosscohort_pr_combined")


# ============================================================
# F. CROSS-AGE COMBINED — matched layer only
#    2 panels: Left = Young->Old, Right = Old->Young
#    Within each panel: metaG / ko / species_ko coloured lines
#    One PDF per curve type
# ============================================================

def plot_cross_age_combined(root, cohort, layer, datasets,
                             out_dir):
    """Cross-age 2-panel (left=Young→Old, right=Old→Young) with all datasets."""
    directions = [
        ("train_young_test_old", "eocrc_vs_yhc", "locrc_vs_ohc",
         "Young \u2192 Old\n(Train: EO-CRC/yHC \u2192 Test: LO-CRC/oHC)"),
        ("train_old_test_young", "locrc_vs_ohc", "eocrc_vs_yhc",
         "Old \u2192 Young\n(Train: LO-CRC/oHC \u2192 Test: EO-CRC/yHC)"),
    ]

    ensure_dir(out_dir)

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5), sharey=True)
    any_plotted = False

    for col, (direction, train_pair, test_pair, panel_title) in enumerate(directions):
        ax = axes[col]
        plotted = False
        baseline = None

        for dataset in datasets:
            color  = DATASET_COLORS.get(dataset, "#333333")
            lw     = 3 if dataset == "all" else 2
            ds_lbl = DATASET_LABELS.get(dataset, dataset)
            fp = _ca_path(root, cohort, layer, dataset,
                          direction, train_pair, test_pair)
            data = _load(fp)
            if data is None:
                print(f"  [SKIP] {fp}")
                continue
            y_true, y_score = data
            rg, prec, _, _, auprc, alo, ahi, _ = _pr(y_true, y_score)
            label = (f"{ds_lbl}  "
                     f"AUPRC={auprc:.3f} ({alo:.3f}\u2013{ahi:.3f})")
            ax.plot(rg, prec, color=color, lw=lw, label=label)
            if baseline is None:
                baseline = float(np.mean(y_true))
            plotted = True

        if not plotted:
            ax.set_visible(False)
            continue
        any_plotted = True

        _ref_line(ax, "pr", baseline)
        _style_ax(ax, "pr", ylabel=(col == 0))
        ax.set_title(panel_title, fontsize=FS_TITLE)
        ax.legend(loc="lower right", fontsize=FS_LEGEND, framealpha=0.9)

    if not any_plotted:
        plt.close(fig)
        return

    fig.suptitle(
        f"Cross-age Precision-Recall | {cohort} {layer} | All datasets",
        fontsize=FS_TITLE, y=1.01,
    )
    fig.tight_layout()
    save_png_pdf(fig, out_dir / f"cross_age_pr_combined.png")
    plt.close(fig)
    print(f"  [OK] cross_age_pr_combined")


# ── D. CROSS-AGE DATASET COMPARISON ────────────────────────

def plot_cross_age_dataset_comparison(root, cohort, layer, datasets,
                                       out_dir):
    """2-panel dataset comparison (left=Young→Old, right=Old→Young)."""
    panels = [
        ("train_young_test_old", "eocrc_vs_yhc", "locrc_vs_ohc",
         "Young → Old\n(Train: EO-CRC/yHC  →  Test: LO-CRC/oHC)"),
        ("train_old_test_young", "locrc_vs_ohc", "eocrc_vs_yhc",
         "Old → Young\n(Train: LO-CRC/oHC  →  Test: EO-CRC/yHC)"),
    ]

    ensure_dir(out_dir)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=True)
    fig.subplots_adjust(wspace=0.08)

    any_plotted = False

    for ax, (direction, train_pair, test_pair, panel_title) in zip(axes, panels):
        baseline = None
        plotted  = False

        for dataset in datasets:
            color  = DATASET_COLORS.get(dataset, "#333333")
            ds_lbl = DATASET_LABELS.get(dataset, dataset)
            fp     = _ca_path(root, cohort, layer, dataset,
                               direction, train_pair, test_pair)
            data = _load(fp)
            if data is None:
                print(f"  [SKIP] {fp}")
                continue

            y_true, y_score = data
            rg, prec, _, _, auprc, alo, ahi, _ = _pr(y_true, y_score)
            label = f"{ds_lbl}  AUPRC={auprc:.3f} ({alo:.3f}–{ahi:.3f})"
            ax.plot(rg, prec, color=color, lw=2, label=label)
            if baseline is None:
                baseline = float(np.mean(y_true))
            plotted = True
            any_plotted = True

        if not plotted:
            ax.set_visible(False)
            continue

        _ref_line(ax, "pr", baseline)
        _style_ax(ax, "pr", ylabel=(ax is axes[0]))
        ax.set_title(panel_title, fontsize=FS_LABEL, fontweight="bold", pad=6)
        ax.legend(loc="lower right", fontsize=FS_LEGEND - 1, framealpha=0.9)

    if not any_plotted:
        plt.close(fig)
        return

    fig.suptitle(
        f"Cross-age Precision-Recall | Dataset comparison | {cohort} {layer}",
        fontsize=FS_TITLE, y=1.02,
    )
    fig.tight_layout()
    fname = out_dir / f"cross_age_pr_dataset_comparison"
    save_png_pdf(fig, fname.with_suffix(".png"))
    plt.close(fig)
    print(f"  [OK] cross_age_pr_dataset_comparison")


# ── E. CROSS-COHORT DATASET COMPARISON ──────────────────────

def plot_crosscohort_dataset_comparison(root, datasets, out_dir,
                                         jp_layer, cn_layer):
    """Single-panel dataset comparison per pair and transfer direction."""
    dir_jp = f"japan_{jp_layer}__to__china_{cn_layer}"
    dir_cn = f"china_{cn_layer}__to__japan_{jp_layer}"

    directions = [
        (dir_jp, "japan_to_china", "Japan \u2192 China"),
        (dir_cn, "china_to_japan", "China \u2192 Japan"),
    ]

    ensure_dir(out_dir)

    for pair in PAIRS:
        for dir_tag, dir_slug, dir_lbl in directions:
            fig, ax = plt.subplots(figsize=(8, 6))
            plotted = False
            baseline = None

            for dataset in datasets:
                color  = DATASET_COLORS.get(dataset, "#333333")
                ds_lbl = DATASET_LABELS.get(dataset, dataset)
                fp = _cc_path(root, dir_tag, dataset, pair)
                data = _load(fp)
                if data is None:
                    print(f"  [SKIP] {fp}")
                    continue
                y_true, y_score = data
                rg, prec, _, _, auprc, alo, ahi, _ = _pr(y_true, y_score)
                label = (f"{ds_lbl}  "
                         f"AUPRC={auprc:.3f} ({alo:.3f}\u2013{ahi:.3f})")
                ax.plot(rg, prec, color=color, lw=2.5, label=label)
                if baseline is None:
                    baseline = float(np.mean(y_true))
                plotted = True

            if not plotted:
                plt.close(fig)
                continue

            _ref_line(ax, "pr", baseline)
            _style_ax(ax, "pr")

            ax.set_title(
                f"{PAIR_LABELS[pair]}  |  {dir_lbl}",
                fontsize=FS_TITLE,
            )
            fig.suptitle(
                f"Cross-cohort Precision-Recall | Dataset comparison | "
                f"Japan {jp_layer} \u2194 China {cn_layer}",
                fontsize=FS_TITLE, y=1.01,
            )

            # Colour legend (dataset only — no linestyle needed, one direction per plot)
            ds_handles = [
                Line2D([0], [0], color=DATASET_COLORS.get(ds, "grey"), lw=2.5,
                       label=DATASET_LABELS.get(ds, ds))
                for ds in datasets
            ]
            ax.legend(loc="lower right", handles=ds_handles,
                      fontsize=FS_LEGEND, framealpha=0.9,
                      title="Colour = dataset", title_fontsize=FS_LEGEND - 1)

            fig.tight_layout()
            fname = out_dir / f"crosscohort_pr_dataset_comparison_{pair}_{dir_slug}"
            save_png_pdf(fig, fname.with_suffix(".png"))
            plt.close(fig)
            print(f"  [OK] crosscohort_pr_dataset_comparison_{pair}_{dir_slug}")


# ── Main ─────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cross_age_root",       default="results/ml/cross_age")
    ap.add_argument("--crosscohort_root",     default="results/ml/crosscohort")
    ap.add_argument("--cohort",               default="japan")
    ap.add_argument("--layer",                default="matched_metab")
    ap.add_argument("--japan_layer",          default="matched")
    ap.add_argument("--china_layer",          default="unmatched")
    ap.add_argument("--crosscohort_datasets", nargs="+",
                    default=["metaG", "ko", "species_ko"],
                    help="Datasets for cross-cohort plots. Must exclude metaB/species_metaB/all "
                         "(China has no metabolomics). Japan layer=matched, China layer=unmatched.")
    args = ap.parse_args()

    car    = Path(args.cross_age_root)
    ccr    = Path(args.crosscohort_root)
    cohort = args.cohort.lower()
    layer  = args.layer

    pal = JAPAN if cohort == "japan" else CHINA
    dir_colors = {
        "train_young_test_old": pal["four_group"]["eoCRC"],
        "train_old_test_young": pal["four_group"]["loCRC"],
    }

    ca_datasets = (
        ["metaG", "metaB", "ko", "species_ko", "species_metaB", "all"]
        if ("metab" in layer or layer == "subset")
        else ["metaG", "ko", "species_ko"]
    )
    cc_datasets = args.crosscohort_datasets

    # A. Cross-age per dataset (one plot per dataset)
    print(f"\n=== A. Cross-age per dataset: {cohort}/{layer} ===")
    for dataset in ca_datasets:
        plot_cross_age_dataset(
            car, cohort, layer, dataset,
            out_dir=car / "combined_pr" / cohort / layer / dataset,
            dir_colors=dir_colors,
        )

    # F. Cross-age combined (matched layer — metaG, ko, species_ko — 2-panel by direction)
    print(f"\n=== F. Cross-age combined (matched, all datasets): {cohort}/matched ===")
    ca_matched_datasets = ["metaG", "ko", "species_ko"]
    plot_cross_age_combined(
        car, cohort, "matched", ca_matched_datasets,
        out_dir=car / "combined_pr" / cohort / "matched",
    )

    # D. Cross-age dataset comparison (NEW — all datasets, 2-panel)
    print(f"\n=== D. Cross-age dataset comparison: {cohort}/{layer} ===")
    plot_cross_age_dataset_comparison(
        car, cohort, layer, ca_datasets,
        out_dir=car / "dataset_comparison" / cohort / layer,
    )

    # B. Cross-cohort per dataset
    print("\n=== B. Cross-cohort per dataset ===")
    cc_out = ccr / "combined_pr"
    for dataset in cc_datasets:
        for pair in PAIRS:
            plot_crosscohort_dataset(
                ccr, dataset, pair, cc_out / pair,
                args.japan_layer, args.china_layer,
            )

    # C. Cross-cohort combined 2-panel
    print("\n=== C. Cross-cohort combined ===")
    plot_crosscohort_combined(
        ccr, cc_datasets,
        out_dir=cc_out,
        jp_layer=args.japan_layer,
        cn_layer=args.china_layer,
    )

    # E. Cross-cohort dataset comparison (NEW — all datasets, 2-panel)
    print("\n=== E. Cross-cohort dataset comparison ===")
    plot_crosscohort_dataset_comparison(
        ccr, cc_datasets,
        out_dir=ccr / "dataset_comparison",
        jp_layer=args.japan_layer,
        cn_layer=args.china_layer,
    )

    print("\nDONE.")


if __name__ == "__main__":
    main()
