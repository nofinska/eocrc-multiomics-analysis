#!/usr/bin/env python3
# Sensitivity analysis for KO prevalence filtering.
# Sweeps prevalence thresholds (0.00–0.25) to test whether KO's lower
# AUPRC reflects feature noise rather than weak biological signal.

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

matplotlib.rcParams['font.family']  = 'DejaVu Sans'
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype']  = 42
matplotlib.rcParams['font.size']    = 12

from scripts.utils.color_palette import pair_line_color
from scripts.ml.ml_core import (
    ensure_dir,
    read_table,
    subset_pair,
    drop_crc_stage0_only,
    build_xy,
    FilterParams,
    CVConfig,
    filter_fit,
    load_dataset_table,
    run_repeated_cv_oof,
    save_png_pdf,
)

# ── Data paths ───────────────────────────────────────────────
META_PATHS: Dict[str, Dict[str, str]] = {
    "japan": {
        "matched": "data/processed/japan/japan_matched_all.csv",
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
        "species": "data/processed/china/metag_relab_species_clean.csv",
        "ko":      "data/raw/ko_relab_china.tsv",
    },
}

COHORT_LAYERS = {
    "japan": "matched",
    "china": "unmatched",
}

PAIRS = ["eocrc_vs_yhc", "locrc_vs_ohc"]

PAIR_LABELS = {
    "eocrc_vs_yhc": "EO-CRC (eoCRC vs yHC)",
    "locrc_vs_ohc": "LO-CRC (loCRC vs oHC)",
}

# Prevalence thresholds to sweep
PREVALENCE_THRESHOLDS = [0.00, 0.05, 0.10, 0.15, 0.20, 0.25]

# For reference: also run species at its default (0.05) so we can
# draw a horizontal reference line on the plot
SPECIES_PREVALENCE = 0.05

# Pair colours for plot lines
PAIR_COLORS = {
    "eocrc_vs_yhc": "#E8892A",
    "locrc_vs_ohc": "#C87EC8",
}


# ── Core: Single threshold run ───────────────────────────────

def run_one(
    cohort: str,
    layer: str,
    pair: str,
    prevalence: float,
    *,
    out_root: Path,
) -> Dict:
    tag = f"prev_{prevalence:.2f}".replace(".", "p")
    out_dir = out_root / cohort / layer / pair / tag
    ensure_dir(out_dir)

    summary_fp = out_dir / "metrics_summary.csv"
    if summary_fp.exists():
        row = pd.read_csv(summary_fp).iloc[0].to_dict()
        print(f"  [cached] {cohort}/{pair} prev={prevalence:.2f}  "
              f"AUPRC={row['oof_auprc']:.3f}")
        return row

    meta_fp = META_PATHS[cohort][layer]
    meta    = drop_crc_stage0_only(subset_pair(read_table(meta_fp), pair))[0]
    abund   = load_dataset_table(cohort, "ko", ABUND_PATHS)
    X, y    = build_xy(abund, meta)

    # Count features that survive this threshold (on full data for reporting)
    fparams_count = FilterParams(prevalence_floor=prevalence, abundance_floor=0.0)
    n_features_surviving = len(filter_fit(X, fparams_count))

    fparams = FilterParams(prevalence_floor=prevalence, abundance_floor=0.0)
    cv      = CVConfig(scale=False)
    res     = run_repeated_cv_oof(X, y, filter_params=fparams, cv=cv)

    # save predictions for downstream use
    res["oof_predictions"].to_csv(out_dir / "oof_predictions.csv", index=False)

    summary = dict(res["summary"])
    summary.update({
        "cohort": cohort, "layer": layer, "pair": pair,
        "dataset": "ko",
        "prevalence_floor": prevalence,
        "n_features_input": int(X.shape[1]),
        "n_features_surviving_full": n_features_surviving,
    })
    pd.DataFrame([summary]).to_csv(summary_fp, index=False)

    print(f"  [OK] {cohort}/{pair} prev={prevalence:.2f}  "
          f"AUPRC={summary['oof_auprc']:.3f}  "
          f"features={n_features_surviving}/{X.shape[1]}")
    return summary


# ── Reference: Species baseline ──────────────────────────────

def run_species_reference(
    cohort: str,
    layer: str,
    pair: str,
    *,
    out_root: Path,
) -> Dict:
    tag     = "species_ref"
    out_dir = out_root / cohort / layer / pair / tag
    ensure_dir(out_dir)

    summary_fp = out_dir / "metrics_summary.csv"
    if summary_fp.exists():
        row = pd.read_csv(summary_fp).iloc[0].to_dict()
        print(f"  [cached] {cohort}/{pair} species ref  "
              f"AUPRC={row['oof_auprc']:.3f}")
        return row

    meta_fp = META_PATHS[cohort][layer]
    meta    = drop_crc_stage0_only(subset_pair(read_table(meta_fp), pair))[0]
    abund   = load_dataset_table(cohort, "metaG", ABUND_PATHS)
    X, y    = build_xy(abund, meta)

    fparams = FilterParams(prevalence_floor=SPECIES_PREVALENCE, abundance_floor=1e-6)
    cv      = CVConfig(scale=False)
    res     = run_repeated_cv_oof(X, y, filter_params=fparams, cv=cv)

    res["oof_predictions"].to_csv(out_dir / "oof_predictions.csv", index=False)

    summary = dict(res["summary"])
    summary.update({
        "cohort": cohort, "layer": layer, "pair": pair,
        "dataset": "metaG",
        "prevalence_floor": SPECIES_PREVALENCE,
        "n_features_input": int(X.shape[1]),
        "n_features_surviving_full": len(filter_fit(X, fparams)),
    })
    pd.DataFrame([summary]).to_csv(summary_fp, index=False)
    print(f"  [OK] {cohort}/{pair} species ref  AUPRC={summary['oof_auprc']:.3f}")
    return summary


# ── Plot ─────────────────────────────────────────────────────

def make_plot(
    rows: List[Dict],
    species_refs: List[Dict],
    out_dir: Path,
    cohort: str,
    layer: str,
) -> None:
    df    = pd.DataFrame(rows)
    df_sp = pd.DataFrame(species_refs)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    fig.subplots_adjust(wspace=0.35)

    # ── Left: AUPRC vs prevalence threshold ──────────────────
    ax = axes[0]

    for pair, grp in df.groupby("pair"):
        grp = grp.sort_values("prevalence_floor")
        color = PAIR_COLORS[pair]
        label = PAIR_LABELS[pair]

        ax.plot(grp["prevalence_floor"], grp["oof_auprc"],
                color=color, lw=2.5, marker="o", markersize=7,
                label=f"KO — {label}")
        ax.fill_between(
            grp["prevalence_floor"],
            grp["oof_auprc_ci_2p5"],
            grp["oof_auprc_ci_97p5"],
            color=color, alpha=0.12,
        )

        # species reference line
        sp_rows = df_sp[df_sp["pair"] == pair]
        if not sp_rows.empty:
            sp_val = float(sp_rows["oof_auprc"].iloc[0])
            sp_lo  = float(sp_rows["oof_auprc_ci_2p5"].iloc[0])
            sp_hi  = float(sp_rows["oof_auprc_ci_97p5"].iloc[0])
            ax.hlines(sp_val, PREVALENCE_THRESHOLDS[0], PREVALENCE_THRESHOLDS[-1],
                      colors=color, linestyles="--", lw=1.5, alpha=0.6)
            ax.annotate(
                f"Species {PAIR_LABELS[pair].split('(')[0].strip()}\n"
                f"AUPRC={sp_val:.3f}",
                xy=(PREVALENCE_THRESHOLDS[-1], sp_val),
                xytext=(6, 0), textcoords="offset points",
                fontsize=8, color=color, va="center", alpha=0.8,
            )

    ax.set_xlabel("KO Prevalence Floor (fraction of samples)", fontsize=12)
    ax.set_ylabel("AUPRC (OOF, 95% CI band)", fontsize=12)
    ax.set_title(f"KO AUPRC vs Prevalence Filter\n{cohort.title()} · {layer}",
                 fontsize=13, fontweight="bold")
    ax.set_xlim(PREVALENCE_THRESHOLDS[0] - 0.01, PREVALENCE_THRESHOLDS[-1] + 0.01)
    ax.set_ylim(0.4, 1.0)
    ax.set_xticks(PREVALENCE_THRESHOLDS)

    # annotate current default
    ax.axvline(0.00, color="grey", lw=1, ls=":", alpha=0.5)
    ax.text(0.005, 0.42, "current\ndefault", fontsize=8, color="grey", va="bottom")

    legend_handles = [
        Line2D([0], [0], color=PAIR_COLORS["eocrc_vs_yhc"], lw=2.5, marker="o",
               label="KO — EO-CRC"),
        Line2D([0], [0], color=PAIR_COLORS["locrc_vs_ohc"], lw=2.5, marker="o",
               label="KO — LO-CRC"),
        Line2D([0], [0], color="grey", lw=1.5, ls="--",
               label="Species reference (dashed)"),
    ]
    ax.legend(handles=legend_handles, fontsize=9, loc="lower right")

    for spine in ax.spines.values():
        spine.set_edgecolor("black"); spine.set_linewidth(1.1)
    ax.tick_params(labelsize=10)

    # ── Right: Feature count vs prevalence threshold ──────────
    ax2 = axes[1]

    for pair, grp in df.groupby("pair"):
        grp   = grp.sort_values("prevalence_floor")
        color = PAIR_COLORS[pair]
        ax2.plot(grp["prevalence_floor"], grp["n_features_surviving_full"],
                 color=color, lw=2.5, marker="s", markersize=7,
                 label=PAIR_LABELS[pair])
        for _, r in grp.iterrows():
            ax2.annotate(
                str(int(r["n_features_surviving_full"])),
                xy=(r["prevalence_floor"], r["n_features_surviving_full"]),
                xytext=(0, 8), textcoords="offset points",
                fontsize=8, ha="center", color=color,
            )

    # draw species feature count as reference
    for pair, grp_sp in df_sp.groupby("pair"):
        color = PAIR_COLORS[pair]
        sp_n  = int(grp_sp["n_features_surviving_full"].iloc[0])
        ax2.hlines(sp_n, PREVALENCE_THRESHOLDS[0], PREVALENCE_THRESHOLDS[-1],
                   colors=color, linestyles="--", lw=1.5, alpha=0.6)
        ax2.annotate(
            f"Species={sp_n}",
            xy=(PREVALENCE_THRESHOLDS[-1], sp_n),
            xytext=(6, 0), textcoords="offset points",
            fontsize=8, color=color, va="center", alpha=0.8,
        )

    ax2.set_xlabel("KO Prevalence Floor (fraction of samples)", fontsize=12)
    ax2.set_ylabel("# Features surviving filter", fontsize=12)
    ax2.set_title(f"KO Feature Count vs Prevalence Filter\n{cohort.title()} · {layer}",
                  fontsize=13, fontweight="bold")
    ax2.set_xlim(PREVALENCE_THRESHOLDS[0] - 0.01, PREVALENCE_THRESHOLDS[-1] + 0.01)
    ax2.set_xticks(PREVALENCE_THRESHOLDS)
    ax2.legend(fontsize=9, loc="upper right")

    for spine in ax2.spines.values():
        spine.set_edgecolor("black"); spine.set_linewidth(1.1)
    ax2.tick_params(labelsize=10)

    fig.suptitle(
        f"KO Filter Sensitivity Analysis — Does prevalence filtering explain low KO AUPRC?\n"
        f"Dashed lines = Species reference (prev=0.05, abund=1e-6)",
        fontsize=11, y=1.02,
    )
    fig.tight_layout()
    out_fp = out_dir / f"ko_filter_sensitivity_{cohort}_{layer}"
    save_png_pdf(fig, out_fp.with_suffix(".png"), dpi=200)
    plt.close(fig)
    print(f"\n  [OK] Plot -> {out_fp}.png/.pdf")


# ── Interpretation helper ────────────────────────────────────

def print_interpretation(rows: List[Dict], species_refs: List[Dict]) -> None:
    df    = pd.DataFrame(rows)
    df_sp = pd.DataFrame(species_refs)

    print("\n" + "=" * 60)
    print("INTERPRETATION GUIDE")
    print("=" * 60)

    for pair in PAIRS:
        grp    = df[df["pair"] == pair].sort_values("prevalence_floor")
        sp_row = df_sp[df_sp["pair"] == pair]
        if grp.empty:
            continue

        best_row   = grp.loc[grp["oof_auprc"].idxmax()]
        default_row = grp[grp["prevalence_floor"] == 0.00]
        sp_auprc   = float(sp_row["oof_auprc"].iloc[0]) if not sp_row.empty else None

        print(f"\n{PAIR_LABELS[pair]}:")
        print(f"  KO default (prev=0.00): AUPRC={float(default_row['oof_auprc'].iloc[0]):.3f}  "
              f"features={int(default_row['n_features_surviving_full'].iloc[0])}")
        print(f"  KO best    (prev={best_row['prevalence_floor']:.2f}): "
              f"AUPRC={best_row['oof_auprc']:.3f}  "
              f"features={int(best_row['n_features_surviving_full'])}")
        if sp_auprc:
            print(f"  Species ref (prev=0.05): AUPRC={sp_auprc:.3f}")

        delta = best_row['oof_auprc'] - float(default_row['oof_auprc'].iloc[0])
        print(f"  → AUPRC gain from stricter filter: +{delta:.3f}")

        if delta < 0.01:
            print("  ✗ Filter stringency does NOT explain low KO AUPRC.")
            print("    Likely cause: biological (functional redundancy / no taxonomic signal).")
        elif delta < 0.03:
            print("  ~ Small improvement. Filter noise is a minor contributor.")
            print("    Main cause is likely biological.")
        else:
            print("  ✓ Stricter filter meaningfully improves KO AUPRC.")
            print("    Noise features from lenient filter were hurting performance.")
            print(f"    Recommended: set KO prevalence_floor={best_row['prevalence_floor']:.2f}")

    print("\n" + "=" * 60)


# ── Main Script ──────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description="KO prevalence filter sensitivity analysis."
    )
    ap.add_argument("--out_root", default="results/sensitivity/ko_filter")
    ap.add_argument("--cohort", default="japan",
                    choices=["japan", "china"],
                    help="Cohort to run sensitivity on.")
    ap.add_argument("--thresholds", nargs="+", type=float,
                    default=PREVALENCE_THRESHOLDS,
                    help="Prevalence thresholds to sweep.")
    args = ap.parse_args()

    cohort   = args.cohort.lower()
    layer    = COHORT_LAYERS[cohort]
    out_root = Path(args.out_root)
    ensure_dir(out_root)

    print("=" * 60)
    print(f"KO Filter Sensitivity — {cohort.title()} | {layer}")
    print(f"Thresholds: {args.thresholds}")
    print("=" * 60)

    rows:         List[Dict] = []
    species_refs: List[Dict] = []

    # ── KO sweep ─────────────────────────────────────────────
    for pair in PAIRS:
        print(f"\n── {PAIR_LABELS[pair]} ──")
        for prev in args.thresholds:
            row = run_one(cohort, layer, pair, prev, out_root=out_root)
            rows.append(row)

    # ── Species reference ─────────────────────────────────────
    print("\n── Species reference runs ──")
    for pair in PAIRS:
        ref = run_species_reference(cohort, layer, pair, out_root=out_root)
        species_refs.append(ref)

    # ── Save summary CSV ──────────────────────────────────────
    summary_df = pd.DataFrame(rows)
    summary_fp = out_root / f"ko_filter_sensitivity_summary_{cohort}.csv"
    summary_df.to_csv(summary_fp, index=False)

    sp_df = pd.DataFrame(species_refs)
    sp_df.to_csv(out_root / f"species_reference_{cohort}.csv", index=False)

    print(f"\n[OK] Summary -> {summary_fp}")

    # ── Plot ──────────────────────────────────────────────────
    make_plot(rows, species_refs, out_root, cohort, layer)

    # ── Interpretation ────────────────────────────────────────
    print_interpretation(rows, species_refs)

    print(f"\nDONE. All outputs in: {out_root}")
    print(
        "\nKey files:\n"
        f"  {out_root}/ko_filter_sensitivity_plot_{cohort}_{layer}.png\n"
        f"  {out_root}/ko_filter_sensitivity_summary_{cohort}.csv\n"
        f"\nIf AUPRC barely changes across thresholds → biological explanation.\n"
        f"If AUPRC improves at higher thresholds → update filter_params_for_dataset('ko')\n"
        f"  in ml_core.py to use the best prevalence_floor."
    )


if __name__ == "__main__":
    main()
