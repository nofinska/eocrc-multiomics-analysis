#!/usr/bin/env python3
# scripts/ml/03_run_cross_age.py
#
# Cross-age transfer: train on one age group, test on another.
#
# Directions (per cohort):
#   train_young_test_old  — train eoCRC vs yHC -> test loCRC vs oHC
#   train_old_test_young  — train loCRC vs oHC -> test eoCRC vs yHC
#
# Layers:
#   matched  — metaG only
#   subset   — metaG, metaB, species_ko, species_metaB, all
#     (metabolome/KO combos skipped for China when unavailable)
#
# Cohorts: japan, china
#
# Run:
#   python -m scripts.ml.03_run_cross_age

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import average_precision_score
from sklearn.preprocessing import StandardScaler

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
    pr_curve_with_ci,
    plot_pr_oof_ci95,
    filter_fit,
    filter_apply,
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
        "matched":   "data/processed/china/china_matched_all.csv",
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
        # no metabolome for China — combos requiring it are auto-skipped
    },
}

# Directions: (train_pair, test_pair, output_tag)
DIRECTIONS: List[Tuple[str, str, str]] = [
    ("eocrc_vs_yhc", "locrc_vs_ohc", "train_young_test_old"),
    ("locrc_vs_ohc", "eocrc_vs_yhc", "train_old_test_young"),
]

SUBSET_DATASETS = ["metaG", "metaB", "ko", "species_ko", "species_metaB", "all"]


# Fit and test on external set

def fit_and_test(
    Xtr_raw: pd.DataFrame,
    ytr: pd.Series,
    Xte_raw: pd.DataFrame,
    yte: pd.Series,
    *,
    fparams: FilterParams,
    cv: CVConfig,
) -> Optional[Dict]:
    """
    Fit feature filter on train set, apply to both sets, train RF on full train,
    evaluate on external test set. Returns None if no features survive filtering.
    """
    kept = filter_fit(Xtr_raw, fparams)
    Xtr  = filter_apply(Xtr_raw, kept)
    # Reindex test to train's feature space (fill any missing features with 0)
    Xte  = filter_apply(Xte_raw, kept).reindex(columns=Xtr.columns, fill_value=0.0)

    if Xtr.shape[1] == 0:
        return None

    if cv.scale:
        from sklearn.preprocessing import StandardScaler
        sc  = StandardScaler()
        Xtr = pd.DataFrame(sc.fit_transform(Xtr), index=Xtr.index, columns=Xtr.columns)
        Xte = pd.DataFrame(sc.transform(Xte),     index=Xte.index, columns=Xte.columns)

    clf = RandomForestClassifier(
        n_estimators=cv.n_estimators,
        random_state=cv.random_state,
        n_jobs=-1,
        class_weight="balanced",
    )
    clf.fit(Xtr, ytr)
    prob = clf.predict_proba(Xte)[:, 1]

    y_np = yte.to_numpy()
    _, _, _, _, auprc_hat, auprc_lo, auprc_hi, pr_used = pr_curve_with_ci(
        y_np, prob, n_boot=cv.pr_boot, seed=cv.random_state, n_grid=cv.pr_grid_n
    )

    return {
        "n_features_used": int(Xtr.shape[1]),
        "y_pred":          prob,
        "auprc":           float(auprc_hat),
        "auprc_ci_2p5":    float(auprc_lo),
        "auprc_ci_97p5":   float(auprc_hi),
        "pr_boot_used":    int(pr_used),
    }


# Run single cross-age experiment

def run_one_cross_age(
    cohort: str,
    layer: str,
    dataset: str,
    train_pair: str,
    test_pair: str,
    tag: str,
    *,
    out_root: Path,
    runs: List[Dict],
) -> None:
    cohort  = cohort.lower().strip()
    dataset = dataset.strip()

    # Guard: metadata path exists
    meta_fp = (META_PATHS.get(cohort) or {}).get(layer)
    if not meta_fp:
        print(f"[SKIP] {cohort} | {layer} | {dataset} | {tag} — no metadata path")
        return
    if not dataset_available_for_cohort(cohort, dataset, ABUND_PATHS):
        print(
            f"[SKIP] {cohort} | {layer} | {dataset} | {tag} "
            f"— required abundance data not available"
        )
        return

    # Get colors (use train_pair)
    line_color = pair_line_color(cohort, train_pair)

    # Load metadata and split by pair
    meta_full = read_table(meta_fp)
    meta_tr   = drop_crc_stage0_only(subset_pair(meta_full, train_pair))[0]
    meta_te   = drop_crc_stage0_only(subset_pair(meta_full, test_pair))[0]

    # Load abundance data
    abund = load_dataset_table(cohort, dataset, ABUND_PATHS)
    Xtr, ytr = build_xy(abund, meta_tr)
    Xte, yte = build_xy(abund, meta_te)

    fparams = filter_params_for_dataset(dataset)
    cv      = CVConfig(scale=False)

    res = fit_and_test(Xtr, ytr, Xte, yte, fparams=fparams, cv=cv)
    if res is None:
        print(f"[SKIP] {cohort} | {layer} | {dataset} | {tag} — no features survived filtering")
        return

    out_dir = out_root / cohort / layer / dataset / f"{tag}__{train_pair}__to__{test_pair}"
    ensure_dir(out_dir)

    # Generate plots
    title = f"Cross-age | {cohort} | {layer} | {dataset} | {tag}"
    plot_pr_oof_ci95(yte.to_numpy(), res["y_pred"], out_dir / "pr_ci95.png",
                     title=title, line_color=line_color,
                     n_boot=cv.pr_boot, seed=cv.random_state, n_grid=cv.pr_grid_n)

    # Save predictions
    pd.DataFrame({
        "sample_id": Xte.index.astype(str),
        "y_true":    yte.to_numpy().astype(int),
        "y_score":   res["y_pred"].astype(float),
    }).to_csv(out_dir / "predictions.csv", index=False)

    # Save metrics
    row = {
        "cohort": cohort, "layer": layer, "dataset": dataset, "tag": tag,
        "train_pair": train_pair, "test_pair": test_pair,
        "n_train": len(Xtr), "n_test": len(Xte),
        **{k: v for k, v in res.items() if k != "y_pred"},
    }
    pd.DataFrame([row]).to_csv(out_dir / "metrics.csv", index=False)
    runs.append(row)
    print(f"[OK] {cohort} | {layer} | {dataset} | {tag}")


# Main entry point

def main() -> None:
    ap = argparse.ArgumentParser(description="Cross-age transfer runner.")
    ap.add_argument("--out_root", default="results/ml/cross_age")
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
    runs: List[Dict] = []

    # Japan matched       — metaG + ko + species_ko (no metabolome)
    # Japan matched_metab — all 5 datasets (samples with metabolomics)
    # Japan subset        — all 5 datasets (sensitivity)
    # China unmatched     — metaG + ko + species_ko (no metabolome)
    if not args.only_matched_metab:
        for dataset in ["metaG", "ko", "species_ko"]:
            for train_pair, test_pair, tag in DIRECTIONS:
                run_one_cross_age("japan", "matched", dataset,
                                  train_pair, test_pair, tag, out_root=out_root, runs=runs)
    for dataset in SUBSET_DATASETS:
        for train_pair, test_pair, tag in DIRECTIONS:
            run_one_cross_age("japan", "matched_metab", dataset,
                              train_pair, test_pair, tag, out_root=out_root, runs=runs)
    if not args.only_matched_metab:
        for dataset in SUBSET_DATASETS:
            for train_pair, test_pair, tag in DIRECTIONS:
                run_one_cross_age("japan", "subset", dataset,
                                  train_pair, test_pair, tag, out_root=out_root, runs=runs)
        for dataset in ["metaG", "ko", "species_ko"]:
            for train_pair, test_pair, tag in DIRECTIONS:
                run_one_cross_age("japan", "unmatched", dataset,
                                  train_pair, test_pair, tag, out_root=out_root, runs=runs)
        if not args.only_matched_metab:
            for dataset in SUBSET_DATASETS:
                for train_pair, test_pair, tag in DIRECTIONS:
                    run_one_cross_age("japan", "unmatched_metab", dataset,
                                      train_pair, test_pair, tag, out_root=out_root, runs=runs)
        if not args.only_matched_metab and not args.only_unmatched_metab:
            for dataset in ["metaG", "ko", "species_ko"]:
                for train_pair, test_pair, tag in DIRECTIONS:
                    run_one_cross_age("china", "unmatched", dataset,
                                      train_pair, test_pair, tag, out_root=out_root, runs=runs)

    if runs:
        pd.DataFrame(runs).to_csv(out_root / "cross_age_all_runs.csv", index=False)
    print("DONE. Results:", out_root)


if __name__ == "__main__":
    main()
