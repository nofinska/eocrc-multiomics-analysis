#!/usr/bin/env python3
# scripts/ml/04_run_cross_cohort.py
#
# Cross-cohort transfer: train on Japan, test on China (and vice versa).
#
# Directions (per pair):
#   Japan(matched) -> China(unmatched)
#   China(unmatched) -> Japan(matched)
#
# For each direction:
#   (A) Train cohort OOF CV
#   (B) Fit on full train -> evaluate on external test cohort
#
# Datasets: metaG, ko, species_ko (metabolome combos skipped for China)
#
# Run:
#   python -m scripts.ml.04_run_cross_cohort

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import average_precision_score

from scripts.utils.color_palette import pair_line_color, pair_bar_palette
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
    filter_fit,
    filter_apply,
    plot_pr_oof_ci95,
    plot_topN_importance,
    plot_feature_stability,
    pr_curve_with_ci,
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
        "matched":   "data/processed/china/china_matched_all.csv",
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
        # no metabolome for China — combos requiring it are auto-skipped
    },
}

PAIRS = ["eocrc_vs_yhc", "locrc_vs_ohc"]

# Datasets to run. Any combo where train or test cohort lacks data is skipped
# automatically via dataset_available_for_cohort(). China has no metabolome,
# so only metaG, ko, and species_ko work for cross-cohort transfer
DATASETS = ["metaG", "ko", "species_ko"]


# Run single cross-cohort experiment

def run_cross_cohort_one(
    *,
    train_cohort: str,
    train_layer: str,
    test_cohort: str,
    test_layer: str,
    dataset: str,
    pair: str,
    out_root: Path,
    summary_rows: List[Dict],
) -> None:
    tc  = train_cohort.lower().strip()
    tsc = test_cohort.lower().strip()
    dataset = dataset.strip()
    pair    = pair.lower().strip()

    # Guard: metadata paths exist
    train_meta_fp = (META_PATHS.get(tc)  or {}).get(train_layer)
    test_meta_fp  = (META_PATHS.get(tsc) or {}).get(test_layer)
    if not train_meta_fp:
        print(f"[SKIP] train meta missing: {tc}/{train_layer} | {dataset} | {pair}")
        return
    if not test_meta_fp:
        print(f"[SKIP] test meta missing: {tsc}/{test_layer} | {dataset} | {pair}")
        return
    if not dataset_available_for_cohort(tc, dataset, ABUND_PATHS):
        print(f"[SKIP] {tc} | {dataset} — required abundance data not available (train)")
        return
    if not dataset_available_for_cohort(tsc, dataset, ABUND_PATHS):
        print(f"[SKIP] {tsc} | {dataset} — required abundance data not available (test)")
        return

    # Get colors for plots
    line_color = pair_line_color(tc, pair)
    pal_bar    = pair_bar_palette(tc, pair)

    out_dir = (
        out_root
        / f"{tc}_{train_layer}__to__{tsc}_{test_layer}"
        / dataset
        / pair
    )
    ensure_dir(out_dir)

    # Load metadata
    meta_tr = drop_crc_stage0_only(subset_pair(read_table(train_meta_fp), pair))[0]
    meta_te = drop_crc_stage0_only(subset_pair(read_table(test_meta_fp),  pair))[0]

    # Load abundance data
    abund_tr = load_dataset_table(tc,  dataset, ABUND_PATHS)
    abund_te = load_dataset_table(tsc, dataset, ABUND_PATHS)

    Xtr_raw, ytr = build_xy(abund_tr, meta_tr)
    Xte_raw, yte = build_xy(abund_te, meta_te)

    fparams = filter_params_for_dataset(dataset)
    cv      = CVConfig(scale=False)

    # Train cohort OOF CV
    train_cv = run_repeated_cv_oof(Xtr_raw, ytr, filter_params=fparams, cv=cv)

    train_cv["predictions_per_model"].to_csv(out_dir / "train_cv_predictions_per_model.csv", index=False)
    train_cv["oof_predictions"].to_csv(out_dir / "train_cv_oof_predictions.csv",             index=False)
    train_cv["metrics_per_fold"].to_csv(out_dir / "train_cv_metrics_per_fold.csv",           index=False)
    train_cv["feature_importance_per_model"].to_csv(
        out_dir / "train_cv_feature_importance_per_model.csv", index=False)
    train_cv["feature_importance_mean"].to_csv(out_dir / "train_cv_feature_importance_mean.csv", index=False)
    train_cv["feature_stability_all"].to_csv(out_dir / "train_cv_feature_stability_all.csv",     index=False)
    train_cv["feature_stability_top"].to_csv(
        out_dir / f"train_cv_feature_stability_top{cv.stability_plot_topn}.csv", index=False)

    train_summary = dict(train_cv["summary"])
    train_summary.update({
        "train_cohort": tc,    "train_layer": train_layer,
        "test_cohort":  tsc,   "test_layer":  test_layer,
        "dataset": dataset,    "pair": pair,
    })
    pd.DataFrame([train_summary]).to_csv(out_dir / "train_cv_metrics_summary.csv", index=False)

    oof = train_cv["oof_predictions"]
    title_tr = f"TRAIN CV | {tc}:{train_layer} | {dataset} | {pair}"
    plot_pr_oof_ci95(oof["y_true"].to_numpy(), oof["y_score"].to_numpy(),
                     out_dir / "train_cv_pr_oof_ci95.png",
                     title=title_tr, line_color=line_color,
                     n_boot=cv.pr_boot, seed=cv.random_state, n_grid=cv.pr_grid_n)

    italicize = (dataset == "metaG")
    fi_mean   = train_cv["feature_importance_mean"]
    for N in (20, 30, 40, 50):
        plot_topN_importance(
            fi_mean, N,
            out_dir / f"train_cv_top{N}_feature_importance.png",
            out_dir / f"train_cv_top{N}_feature_importance.csv",
            title=f"TRAIN CV Top {N} | {tc}:{train_layer} | {dataset} | {pair}",
            pal_binary=pal_bar, italicize_taxa=italicize,
        )
    plot_feature_stability(
        train_cv["feature_stability_top"],
        out_dir / f"train_cv_feature_stability_top{cv.stability_plot_topn}.png",
        title=f"TRAIN CV Stability | {tc}:{train_layer} | {dataset} | {pair}",
        pal_binary=pal_bar, top_k=cv.stability_topk, italicize_taxa=italicize,
    )

    # External test evaluation — fit filter on full train cohort
    kept  = filter_fit(Xtr_raw, fparams)
    Xtr   = filter_apply(Xtr_raw, kept)
    Xte   = filter_apply(Xte_raw, kept).reindex(columns=Xtr.columns, fill_value=0.0)

    if Xtr.shape[1] == 0:
        print(f"[WARN] No features after filtering for external test: {tc}/{train_layer} | {dataset} | {pair}")
        return

    clf = RandomForestClassifier(
        n_estimators=cv.n_estimators,
        random_state=cv.random_state,
        n_jobs=-1,
        class_weight="balanced",
    )
    clf.fit(Xtr.to_numpy(dtype=float), ytr.to_numpy())
    yhat_te = clf.predict_proba(Xte.to_numpy(dtype=float))[:, 1]

    test_pred = pd.DataFrame({
        "sample_id": Xte.index.astype(str),
        "y_true":    yte.to_numpy().astype(int),
        "y_score":   yhat_te.astype(float),
    })
    test_pred.to_csv(out_dir / "test_external_predictions.csv", index=False)

    title_te = (
        f"EXTERNAL TEST | {tc}:{train_layer} -> {tsc}:{test_layer} "
        f"| {dataset} | {pair}"
    )
    plot_pr_oof_ci95(test_pred["y_true"].to_numpy(), test_pred["y_score"].to_numpy(),
                     out_dir / "test_external_pr_ci95.png",
                     title=title_te, line_color=line_color,
                     n_boot=cv.pr_boot, seed=cv.random_state, n_grid=cv.pr_grid_n)

    test_auprc = float(average_precision_score(test_pred["y_true"], test_pred["y_score"]))

    test_sum = {
        "train_cohort": tc,    "train_layer": train_layer,
        "test_cohort":  tsc,   "test_layer":  test_layer,
        "dataset": dataset,    "pair": pair,
        "n_train":           int(Xtr.shape[0]),
        "n_test":            int(Xte.shape[0]),
        "n_features_filtered": int(Xtr.shape[1]),
        "test_auprc": test_auprc,
        "train_cv_oof_auprc": train_summary.get("oof_auprc"),
    }
    pd.DataFrame([test_sum]).to_csv(out_dir / "test_external_metrics_summary.csv", index=False)
    summary_rows.append(test_sum)

    print(
        f"[OK] {tc}:{train_layer} -> {tsc}:{test_layer} | {dataset} | {pair}"
    )


# ============================================================
# Main
# ============================================================

def main() -> None:
    ap = argparse.ArgumentParser(description="Cross-cohort transfer runner.")
    ap.add_argument("--out_root", default="results/ml/crosscohort")
    ap.add_argument(
        "--datasets", nargs="+", default=DATASETS,
        help="Dataset tags to run (default: all supported).",
    )
    args = ap.parse_args()

    out_root = Path(args.out_root)
    ensure_dir(out_root)

    # Fixed layers: Japan matched <-> China unmatched (only valid combination)
    JAPAN_LAYER = "matched"
    CHINA_LAYER = "unmatched"
    summary_rows: List[Dict] = []

    for dataset in args.datasets:
        for pair in PAIRS:
            # Japan matched -> China unmatched
            run_cross_cohort_one(
                train_cohort="japan", train_layer=JAPAN_LAYER,
                test_cohort= "china", test_layer= CHINA_LAYER,
                dataset=dataset, pair=pair,
                out_root=out_root, summary_rows=summary_rows,
            )
            # China unmatched -> Japan matched
            run_cross_cohort_one(
                train_cohort="china", train_layer=CHINA_LAYER,
                test_cohort= "japan", test_layer= JAPAN_LAYER,
                dataset=dataset, pair=pair,
                out_root=out_root, summary_rows=summary_rows,
            )

    if summary_rows:
        pd.DataFrame(summary_rows).to_csv(
            out_root / "crosscohort_all_runs.csv", index=False
        )
    print("DONE. Results:", out_root)


if __name__ == "__main__":
    main()
