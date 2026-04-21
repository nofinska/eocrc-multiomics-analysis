#!/usr/bin/env python3
# scripts/ml/01_run_withinpair_cv.py
#
# Within-pair OOF cross-validation (primary ML analysis).
# Pairs: eocrc_vs_yhc | locrc_vs_ohc
#
# MAIN: Japan + China subset layers (metaG, metaB*, species_ko*, species_metaB*, all*)
#   (* skipped when data unavailable)
# OPTIONAL: --run_metag_on_matched_unmatched enables matched/unmatched layers + Venn overlaps
#
# Run:
#   python -m scripts.ml.01_run_withinpair_cv
#   python -m scripts.ml.01_run_withinpair_cv --run_metag_on_matched_unmatched

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, Optional, Set, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scripts.utils.color_palette import (
    get_palette,
    pair_line_color,
    pair_bar_palette,
)
from scripts.ml.ml_core import (
    ensure_dir,
    read_table,
    subset_pair,
    drop_crc_stage0_only,
    build_xy,
    FilterParams,
    CVConfig,
    filter_params_for_dataset,
    dataset_available_for_cohort,
    load_dataset_table,
    run_repeated_cv_oof,
    plot_pr_oof_ci95,
    plot_topN_importance,
    plot_feature_stability,
)


# Data paths
# ===========

META_PATHS: Dict[str, Dict[str, str]] = {
    "japan": {
        "matched":          "data/processed/japan/japan_matched_all.csv",
        "matched_metab":    "data/processed/japan/japan_matched_metab_available.csv",
        "unmatched":        "data/processed/japan/japan_unmatched_all.csv",
        "unmatched_metab":  "data/processed/japan/japan_unmatched_metab_available.csv",
        "subset":           "data/processed/japan/japan_subset_metag_metab_available.csv",
    },
    "china": {
        "unmatched": "data/processed/china/china_unmatched_all.csv",
    },
}

ABUND_PATHS: Dict[str, Dict[str, str]] = {
    "japan": {
        "species":    "data/processed/japan/metag_relab_species_clean.csv",
        "ko":         "data/raw/ko_relab_japan.tsv",
        "metabolome": "data/raw/metabolome_japan.tsv",
    },
    "china": {
        "species":    "data/processed/china/metag_relab_species_clean.csv",
        "ko":         "data/raw/ko_relab_china.tsv",
        # Note: no metabolome for China — combos requiring it are auto-skipped
    },
}

PAIRS = ["eocrc_vs_yhc", "locrc_vs_ohc"]

# Datasets tried on the subset layer for every cohort.
# Any combo where dataset_available_for_cohort() returns False is silently skipped.
SUBSET_DATASETS = ["metaG", "metaB", "ko", "species_ko", "species_metaB", "all"]


# Run single analysis

def run_one(
    cohort: str,
    layer: str,
    dataset: str,
    pair: str,
    *,
    out_root: Path,
    tag: str,
) -> None:
    cohort  = cohort.lower().strip()
    layer   = layer.lower().strip()
    dataset = dataset.strip()
    pair    = pair.lower().strip()

    # Guard: metadata path exists
    meta_fp = (META_PATHS.get(cohort) or {}).get(layer)
    if not meta_fp:
        print(f"[SKIP] {cohort} | {layer} | {dataset} | {pair} — no metadata path")
        return

    # Guard: abundance data available
    if not dataset_available_for_cohort(cohort, dataset, ABUND_PATHS):
        print(
            f"[SKIP] {cohort} | {layer} | {dataset} | {pair} "
            f"— required data not available for this cohort"
        )
        return

    # Get colors for plots
    line_color = pair_line_color(cohort, pair)
    pal_bar    = pair_bar_palette(cohort, pair)

    out_dir = out_root / cohort / layer / dataset / pair
    ensure_dir(out_dir)

    # Load data
    meta = drop_crc_stage0_only(subset_pair(read_table(meta_fp), pair))[0]
    abund = load_dataset_table(cohort, dataset, ABUND_PATHS)
    X, y  = build_xy(abund, meta)

    # Run repeated CV
    fparams = filter_params_for_dataset(dataset)
    cv      = CVConfig(scale=False)
    res     = run_repeated_cv_oof(X, y, filter_params=fparams, cv=cv)

    # Save output tables
    res["predictions_per_model"].to_csv(out_dir / "predictions_per_model.csv",  index=False)
    res["oof_predictions"].to_csv(out_dir / "oof_predictions.csv",              index=False)
    res["metrics_per_fold"].to_csv(out_dir / "metrics_per_fold.csv",            index=False)
    res["feature_importance_per_model"].to_csv(out_dir / "feature_importance_per_model.csv", index=False)
    res["feature_importance_mean"].to_csv(out_dir / "feature_importance_mean.csv",  index=False)
    res["feature_stability_all"].to_csv(out_dir / "feature_stability_all.csv",       index=False)
    res["feature_stability_top"].to_csv(
        out_dir / f"feature_stability_top{cv.stability_plot_topn}.csv", index=False
    )
    summary = dict(res["summary"])
    summary.update({
        "cohort": cohort, "layer": layer, "dataset": dataset, "pair": pair,
        "analysis": tag, "meta_path": meta_fp,
    })
    pd.DataFrame([summary]).to_csv(out_dir / "metrics_summary.csv", index=False)

    # Generate plots
    oof = res["oof_predictions"]
    y_true  = oof["y_true"].to_numpy()
    y_score = oof["y_score"].to_numpy()
    title_base = f"{cohort} | {layer} | {dataset} | {pair}"

    plot_pr_oof_ci95(y_true, y_score, out_dir / "pr_oof_ci95.png",
                     title=f"PR OOF | {title_base}",
                     line_color=line_color, n_boot=cv.pr_boot,
                     seed=cv.random_state, n_grid=cv.pr_grid_n)

    italicize = (dataset == "metaG")
    fi_mean   = res["feature_importance_mean"]
    for N in (20, 30, 40, 50):
        plot_topN_importance(
            fi_mean, N,
            out_dir / f"top{N}_feature_importance.png",
            out_dir / f"top{N}_feature_importance.csv",
            title=f"Top {N} features | {title_base}",
            pal_binary=pal_bar, italicize_taxa=italicize,
        )
    plot_feature_stability(
        res["feature_stability_top"],
        out_dir / f"feature_stability_top{cv.stability_plot_topn}.png",
        title=f"Feature stability | {title_base}",
        pal_binary=pal_bar, top_k=cv.stability_topk, italicize_taxa=italicize,
    )
    print(f"[OK] {title_base} -> {out_dir}")


# Venn overlap helpers

def _load_topN_features(out_dir: Path, N: int) -> Optional[Set[str]]:
    fp = out_dir / f"top{N}_feature_importance.csv"
    if not fp.exists():
        return None
    df = pd.read_csv(fp)
    if "feature" not in df.columns:
        return None
    return set(df["feature"].astype(str))


def _draw_venn2(
    set_a: Set[str],
    set_b: Set[str],
    out_png: Path,
    *,
    title: str,
    label_a: str,
    label_b: str,
    color_a: str,
    color_b: str,
) -> None:
    from matplotlib.patches import Circle
    only_a = set_a - set_b
    only_b = set_b - set_a
    inter  = set_a & set_b

    fig, ax = plt.subplots(figsize=(7.8, 5.0))
    ax.set_aspect("equal")
    ax.axis("off")
    ax.add_patch(Circle((0.45, 0.52), 0.32, facecolor=color_a, edgecolor=color_a, alpha=0.22, linewidth=2))
    ax.add_patch(Circle((0.65, 0.52), 0.32, facecolor=color_b, edgecolor=color_b, alpha=0.22, linewidth=2))
    ax.text(0.35, 0.86, label_a, ha="center", va="center", fontsize=12)
    ax.text(0.75, 0.86, label_b, ha="center", va="center", fontsize=12)
    ax.text(0.35, 0.52, str(len(only_a)), ha="center", va="center", fontsize=18)
    ax.text(0.55, 0.52, str(len(inter)),  ha="center", va="center", fontsize=18)
    ax.text(0.75, 0.52, str(len(only_b)), ha="center", va="center", fontsize=18)
    examples = sorted(list(inter))[:20]
    if examples:
        ax.text(0.55, 0.12, "Overlap:\n" + "\n".join(examples),
                ha="center", va="top", fontsize=8)
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(out_png, dpi=200)
    fig.savefig(out_png.with_suffix(".pdf"))
    plt.close(fig)


def make_overlap_venns(
    out_root: Path,
    *,
    pair: str,
    dataset: str,
    japan_layer: str,
    china_layer: str,
    Ns: Tuple[int, ...] = (20, 30, 40, 50),
) -> None:
    """
    Draw 2-set Venn diagrams and write overlap_summary.xlsx for top-N features.
    """
    color_a = pair_line_color("japan", pair)
    color_b = pair_line_color("china", pair)

    base_out = (
        out_root / "overlap_venn" / pair / dataset
        / f"japan_{japan_layer}__vs__china_{china_layer}"
    )
    ensure_dir(base_out)

    sets_by_N: Dict[int, Tuple[Set[str], Set[str]]] = {}
    for N in Ns:
        jp_dir = out_root / "japan" / japan_layer / dataset / pair
        cn_dir = out_root / "china" / china_layer / dataset / pair
        jp_set = _load_topN_features(jp_dir, N)
        cn_set = _load_topN_features(cn_dir, N)
        if jp_set is None or cn_set is None:
            print(f"[SKIP] Venn N={N}: missing topN CSV for japan/{japan_layer} or china/{china_layer}")
            continue
        sets_by_N[N] = (jp_set, cn_set)
        _draw_venn2(
            jp_set, cn_set,
            base_out / f"venn_top{N}.png",
            title=f"Top {N} overlap | {pair} | {dataset} | Japan:{japan_layer} vs China:{china_layer}",
            label_a="Japan", label_b="China",
            color_a=color_a, color_b=color_b,
        )

    if not sets_by_N:
        return

    rows = []
    with pd.ExcelWriter(base_out / "overlap_summary.xlsx", engine="openpyxl") as xl:
        for N, (jp_set, cn_set) in sorted(sets_by_N.items()):
            inter  = jp_set & cn_set
            jp_only = jp_set - cn_set
            cn_only = cn_set - jp_set
            rows.append({
                "pair": pair, "dataset": dataset,
                "japan_layer": japan_layer, "china_layer": china_layer,
                "topN": N,
                "japan_only_n": len(jp_only),
                "overlap_n":    len(inter),
                "china_only_n": len(cn_only),
            })
            pd.DataFrame({"feature": sorted(inter)}).to_excel(
                xl, sheet_name=f"N{N}_overlap"[:31],   index=False)
            pd.DataFrame({"feature": sorted(jp_only)}).to_excel(
                xl, sheet_name=f"N{N}_japan_only"[:31], index=False)
            pd.DataFrame({"feature": sorted(cn_only)}).to_excel(
                xl, sheet_name=f"N{N}_china_only"[:31], index=False)
        pd.DataFrame(rows).to_excel(xl, sheet_name="summary", index=False)

    print(f"[OK] Venn overlap -> {base_out}")


# Main entry point

def main() -> None:
    ap = argparse.ArgumentParser(
        description="Within-pair OOF CV runner (main + optional robustness)."
    )
    ap.add_argument("--out_root", default="results/ml/withinpair")
    ap.add_argument(
        "--run_metag_on_matched_unmatched", action="store_true",
        help="Also run metaG on Japan matched/unmatched and China unmatched.",
    )
    ap.add_argument(
        "--only_matched_metab", action="store_true",
        help="Run only the Japan matched_metab layer. Useful to add this layer without rerunning everything.",
    )
    ap.add_argument(
        "--only_unmatched_metab", action="store_true",
        help="Run only the Japan unmatched_metab layer. Useful to add this layer without rerunning everything.",
    )
    args = ap.parse_args()

    out_root = Path(args.out_root)
    ensure_dir(out_root)

    # Main analyses
    # Japan matched       — metaG + ko + species_ko (no metabolome)
    # Japan matched_metab — all 6 datasets (samples with metabolomics)
    # Japan subset        — all 6 datasets (sensitivity check)
    # Japan unmatched     — metaG + ko + species_ko (robustness)
    # Japan unmatched_metab — all 6 datasets (multi-omics robustness)
    # China unmatched     — metaG + ko + species_ko (no metabolome)
    for pair in PAIRS:
        if not args.only_matched_metab and not args.only_unmatched_metab:
            for dataset in ["metaG", "ko", "species_ko"]:
                run_one("japan", "matched", dataset, pair,
                        out_root=out_root, tag="MAIN_matched")
        if not args.only_unmatched_metab:
            for dataset in SUBSET_DATASETS:
                run_one("japan", "matched_metab", dataset, pair,
                        out_root=out_root, tag="MAIN_matched_metab")
        if not args.only_matched_metab:
            for dataset in SUBSET_DATASETS:
                run_one("japan", "subset", dataset, pair,
                        out_root=out_root, tag="MAIN_subset")
            for dataset in ["metaG", "ko", "species_ko"]:
                run_one("japan", "unmatched", dataset, pair,
                        out_root=out_root, tag="MAIN_unmatched_japan")
            if not args.only_matched_metab:
                for dataset in SUBSET_DATASETS:
                    run_one("japan", "unmatched_metab", dataset, pair,
                            out_root=out_root, tag="MAIN_unmatched_metab_japan")
            for dataset in ["metaG", "ko", "species_ko"]:
                run_one("china", "unmatched", dataset, pair,
                        out_root=out_root, tag="MAIN_unmatched")

    # Optional robustness: run on matched/unmatched layers
    # Note: ko added alongside metaG to enable Venn overlap comparisons
    if args.run_metag_on_matched_unmatched:
        for pair in PAIRS:
            for layer in ["matched", "unmatched"]:
                for dataset in ["metaG", "ko"]:
                    run_one("japan", layer, dataset, pair,
                            out_root=out_root, tag="ROBUST_metag_ko")
            for dataset in ["metaG", "ko"]:
                run_one("china", "unmatched", dataset, pair,
                        out_root=out_root, tag="ROBUST_metag_ko")

        # Venn overlaps: Japan matched vs China unmatched (metaG and ko)
        for pair in PAIRS:
            for dataset in ["metaG", "ko"]:
                make_overlap_venns(
                    out_root, pair=pair, dataset=dataset,
                    japan_layer="matched", china_layer="unmatched",
                )
    else:
        print("[NOTE] Venn overlaps need China metaG+ko runs. "
              "Enable with --run_metag_on_matched_unmatched")

    print("DONE. Results:", out_root)


if __name__ == "__main__":
    main()
