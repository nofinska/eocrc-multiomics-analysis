#!/usr/bin/env python3
# scripts/ml/02_run_withinage_cv.py
#
# Within-age group effects (OOF CV).
# Questions: Do microbiome features separate age groups within CRC? Within HC?
# (Not a CRC vs HC classifier)
#
# Pairs: eocrc_vs_locrc (early vs late-onset CRC), yhc_vs_ohc (young vs old HC)
# Cohort/layer: Japan subset (multi-omics available)
# Datasets: metaG, metaB, species_ko, species_metaB, all (unavailable combos skipped)
#
# Enrichment labels show "Enriched in [age_group]" on feature bars.
#
# Run:
#   python -m scripts.ml.02_run_withinage_cv

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
import pandas as pd

from scripts.utils.color_palette import (
    withinage_line_color,
    withinage_bar_palette,
)
from scripts.ml.ml_core import (
    ensure_dir,
    read_table,
    WITHINAGE_PAIRS,
    drop_crc_stage0_only,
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
        "subset": "data/processed/japan/japan_subset_metag_metab_available.csv",
    },
}

ABUND_PATHS: Dict[str, Dict[str, str]] = {
    "japan": {
        "species":    "data/processed/japan/metag_relab_species_clean.csv",
        "ko":         "data/raw/ko_relab_japan.tsv",
        "metabolome": "data/raw/metabolome_japan.tsv",
    },
}

COHORT   = "japan"
LAYER    = "subset"
DATASETS = ["metaG", "metaB", "ko", "species_ko", "species_metaB", "all"]
PAIRS    = ["eocrc_vs_locrc", "yhc_vs_ohc"]


# Within-age pair helpers

def subset_withinage_pair(meta: pd.DataFrame, pair: str) -> pd.DataFrame:
    """Filter metadata to the two age groups in the within-age pair."""
    key = pair.lower().strip()
    if key not in WITHINAGE_PAIRS:
        raise ValueError(f"pair must be one of {list(WITHINAGE_PAIRS.keys())}")
    pos, neg = WITHINAGE_PAIRS[key]
    return meta[meta["age_groups"].isin([pos, neg])].copy()


def build_xy_withinage(
    abund: pd.DataFrame,
    meta: pd.DataFrame,
    *,
    pos_label: str,
    neg_label: str,
) -> Tuple[pd.DataFrame, pd.Series]:
    """
    Build X/y where y=1 for pos_label and y=0 for neg_label.
    Uses age_groups column (not groups column).
    """
    if "sample_id" not in abund.columns:
        raise ValueError("[abundance] missing column: sample_id")
    if "sample_id" not in meta.columns:
        raise ValueError("[metadata] missing column: sample_id")
    if "age_groups" not in meta.columns:
        raise ValueError("[metadata] missing required column: age_groups")

    a = abund.set_index("sample_id")
    m = meta.set_index("sample_id")
    common = a.index.intersection(m.index)
    if len(common) == 0:
        raise ValueError("No overlapping sample_id between abundance and metadata.")
    X  = a.loc[common].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    ag = m.loc[common, "age_groups"].astype(str)
    y  = pd.Series(
        np.where(ag == pos_label, 1, np.where(ag == neg_label, 0, np.nan)),
        index=common,
    )
    if y.isna().any():
        bad = ag[y.isna()].value_counts().to_dict()
        raise ValueError(
            f"Unexpected age_groups values. "
            f"Expected {pos_label}/{neg_label}. Found: {bad}"
        )
    return X, y.astype(int)


# Run single analysis

def run_one(
    cohort: str,
    layer: str,
    dataset: str,
    pair: str,
    *,
    out_root: Path,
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
    if not dataset_available_for_cohort(cohort, dataset, ABUND_PATHS):
        print(
            f"[SKIP] {cohort} | {layer} | {dataset} | {pair} "
            f"— required abundance data not available"
        )
        return

    pos_label, neg_label = WITHINAGE_PAIRS[pair]

    # Get colors for plots
    line_color = withinage_line_color(cohort, pair)
    pal_bar    = withinage_bar_palette(cohort, pair)

    out_dir = out_root / cohort / layer / dataset / pair
    ensure_dir(out_dir)

    # Load data
    meta = read_table(meta_fp)
    meta = subset_withinage_pair(meta, pair)
    meta, dropped = drop_crc_stage0_only(meta)

    abund = load_dataset_table(cohort, dataset, ABUND_PATHS)

    # Build X/y
    X, y = build_xy_withinage(abund, meta, pos_label=pos_label, neg_label=neg_label)

    # Run repeated CV (enrichment labels show group names on feature bars)
    fparams = filter_params_for_dataset(dataset)
    cv      = CVConfig(scale=False)
    res = run_repeated_cv_oof(
        X, y,
        filter_params=fparams,
        cv=cv,
        enrich_pos_label=pos_label,
        enrich_neg_label=neg_label,
    )

    # Save output tables
    res["predictions_per_model"].to_csv(out_dir / "predictions_per_model.csv",  index=False)
    res["oof_predictions"].to_csv(out_dir / "oof_predictions.csv",              index=False)
    res["metrics_per_fold"].to_csv(out_dir / "metrics_per_fold.csv",            index=False)
    res["feature_importance_per_model"].to_csv(
        out_dir / "feature_importance_per_model.csv", index=False)
    res["feature_importance_mean"].to_csv(out_dir / "feature_importance_mean.csv", index=False)
    res["feature_stability_all"].to_csv(out_dir / "feature_stability_all.csv",     index=False)
    res["feature_stability_top"].to_csv(
        out_dir / f"feature_stability_top{cv.stability_plot_topn}.csv", index=False)

    summary = dict(res["summary"])
    summary.update({
        "cohort": cohort, "layer": layer, "dataset": dataset, "pair": pair,
        "pos_label": pos_label, "neg_label": neg_label,
        "dropped_crc_stage0_n": int(dropped),
    })
    pd.DataFrame([summary]).to_csv(out_dir / "metrics_summary.csv", index=False)

    # Generate plots
    oof = res["oof_predictions"]
    y_true  = oof["y_true"].to_numpy()
    y_score = oof["y_score"].to_numpy()
    title_base = f"{cohort} | {layer} | {dataset} | {pos_label} vs {neg_label}"

    plot_pr_oof_ci95(y_true, y_score, out_dir / "pr_oof_ci95.png",
                     title=f"PR OOF | {title_base}",
                     line_color=line_color, n_boot=cv.pr_boot,
                     seed=cv.random_state, n_grid=cv.pr_grid_n)
    # Feature importance plots (italicize metaG taxa names)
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


# Main entry point

def main() -> None:
    ap = argparse.ArgumentParser(
        description=(
            "Within-age group effects (OOF CV): "
            "eoCRC vs loCRC, yHC vs oHC."
        )
    )
    ap.add_argument("--out_root", default="results/ml/withinage")
    args = ap.parse_args()

    out_root = Path(args.out_root)
    ensure_dir(out_root)

    for pair in PAIRS:
        for dataset in DATASETS:
            run_one(COHORT, LAYER, dataset, pair, out_root=out_root)

    print("DONE. Results:", out_root)


if __name__ == "__main__":
    main()
