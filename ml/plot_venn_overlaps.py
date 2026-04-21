#!/usr/bin/env python3
# Feature overlap Venn diagrams for cross-cohort and within-cohort comparisons.
# Shows which top-N features are shared between Japan and China models,
# with full feature lists included (no truncation).

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Circle

matplotlib.rcParams['font.family']  = 'DejaVu Sans'
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype']  = 42

from scripts.ml.ml_core import ensure_dir, save_png_pdf
from scripts.utils.color_palette import pair_line_color

# ── Constants ────────────────────────────────────────────────

PAIRS = ["eocrc_vs_yhc", "locrc_vs_ohc"]
PAIR_LABELS = {
    "eocrc_vs_yhc": "EO-CRC (eoCRC vs yHC)",
    "locrc_vs_ohc": "LO-CRC (loCRC vs oHC)",
}

# TYPE 1 — cross-cohort
# FIX: japan_layer is now "matched" not "subset"
CROSSCOHORT_JAPAN_LAYER = "matched"
CROSSCOHORT_CHINA_LAYER = "unmatched"
# FIX: add "ko" alongside "metaG"
CROSSCOHORT_DATASETS = ["metaG", "ko"]

# TYPE 2 — within-Japan young vs old model
WITHINJAPAN_LAYERS   = ["matched", "matched_metab", "subset"]
WITHINJAPAN_DATASETS = {
    "matched":       ["metaG", "ko"],
    "matched_metab": ["metaG", "ko", "metaB"],
    "subset":        ["metaG", "ko", "metaB"],
}

# Colors
JAPAN_COLOR = "#E8892A"
CHINA_COLOR = "#5B9BD5"
EO_COLOR    = "#E8892A"
LO_COLOR    = "#C87EC8"
METAB_COLOR = "#7EC8A0"

DATASET_COLORS = {
    "metaG": "#E8892A",
    "ko":    "#9B6BB5",
    "metaB": "#7EC8A0",
}


# ── Feature loading ──────────────────────────────────────────

def load_topN_features(results_root: Path, cohort: str, layer: str,
                       dataset: str, pair: str, N: int) -> Optional[Set[str]]:
    fp = results_root / cohort / layer / dataset / pair / f"top{N}_feature_importance.csv"
    if not fp.exists():
        print(f"  [MISSING] {fp}")
        return None
    df = pd.read_csv(fp)
    if "feature" not in df.columns:
        return None
    return set(df["feature"].astype(str))


def load_topN_with_importance(results_root: Path, cohort: str, layer: str,
                               dataset: str, pair: str, N: int) -> Optional[pd.DataFrame]:
    """Load top-N with importance scores for richer feature list display."""
    fp = results_root / cohort / layer / dataset / pair / f"top{N}_feature_importance.csv"
    if not fp.exists():
        fp2 = results_root / cohort / layer / dataset / pair / "feature_importance_mean.csv"
        if not fp2.exists():
            return None
        df = pd.read_csv(fp2).head(N)
    else:
        df = pd.read_csv(fp)
    if "feature" not in df.columns:
        return None
    return df[["feature"] + [c for c in ["importance", "log2FC", "enrichment", "cliffs_delta"]
                              if c in df.columns]].head(N)


# ── Core Venn drawing — dynamic sizing, no cropping ─────────

def draw_venn_with_featurelist(
    set_a: Set[str],
    set_b: Set[str],
    out_path: Path,
    *,
    label_a: str,
    label_b: str,
    color_a: str,
    color_b: str,
    title: str,
    subtitle: str = "",
    topN: int = 30,
    df_a: Optional[pd.DataFrame] = None,
    df_b: Optional[pd.DataFrame] = None,
) -> None:
    """
    Venn diagram with FULL feature lists beside each circle.
    Figure height is dynamically calculated so nothing is cropped.
    """
    only_a = sorted(set_a - set_b)
    only_b = sorted(set_b - set_a)
    inter  = sorted(set_a & set_b)

    # ── Dynamic figure sizing ─────────────────────────────────
    max_rows   = max(len(only_a), len(only_b), len(inter), 1)
    # 0.22 inches per row + fixed header/footer
    fig_height = max(9.0, max_rows * 0.22 + 5.5)
    fig_width  = 18.0   # fixed wide: Venn centre + two feature list columns

    fig = plt.figure(figsize=(fig_width, fig_height))

    # Layout: [left_list | venn | right_list]
    # Using gridspec for precise control
    from matplotlib.gridspec import GridSpec
    gs = GridSpec(1, 3, figure=fig,
                  left=0.02, right=0.98, top=0.88, bottom=0.04,
                  wspace=0.04)

    ax_left  = fig.add_subplot(gs[0, 0])   # A-only features
    ax_venn  = fig.add_subplot(gs[0, 1])   # Venn circles + overlap list
    ax_right = fig.add_subplot(gs[0, 2])   # B-only features

    for ax in [ax_left, ax_right, ax_venn]:
        ax.axis("off")

    # ── Venn circles ─────────────────────────────────────────
    ax_venn.set_xlim(0, 1)
    ax_venn.set_ylim(0, 1)
    ax_venn.set_aspect("equal")

    r = 0.28
    cx_a, cx_b, cy = 0.35, 0.65, 0.60

    circle_a = Circle((cx_a, cy), r, facecolor=color_a, edgecolor=color_a,
                       alpha=0.22, linewidth=2, transform=ax_venn.transAxes,
                       zorder=2)
    circle_b = Circle((cx_b, cy), r, facecolor=color_b, edgecolor=color_b,
                       alpha=0.22, linewidth=2, transform=ax_venn.transAxes,
                       zorder=2)
    ax_venn.add_patch(circle_a)
    ax_venn.add_patch(circle_b)

    # Labels above circles
    ax_venn.text(cx_a - 0.02, cy + r + 0.06, label_a,
                 ha="center", va="bottom", fontsize=12, fontweight="bold",
                 color=color_a, transform=ax_venn.transAxes)
    ax_venn.text(cx_b + 0.02, cy + r + 0.06, label_b,
                 ha="center", va="bottom", fontsize=12, fontweight="bold",
                 color=color_b, transform=ax_venn.transAxes)

    # Counts in circles
    ax_venn.text(cx_a - 0.10, cy, str(len(only_a)),
                 ha="center", va="center", fontsize=22, fontweight="bold",
                 transform=ax_venn.transAxes)
    ax_venn.text(0.50, cy, str(len(inter)),
                 ha="center", va="center", fontsize=22, fontweight="bold",
                 transform=ax_venn.transAxes)
    ax_venn.text(cx_b + 0.10, cy, str(len(only_b)),
                 ha="center", va="center", fontsize=22, fontweight="bold",
                 transform=ax_venn.transAxes)

    # Sub-labels
    ax_venn.text(cx_a - 0.10, cy - 0.12, f"{label_a} only",
                 ha="center", va="center", fontsize=8, color="grey",
                 transform=ax_venn.transAxes)
    ax_venn.text(0.50, cy - 0.12, "shared",
                 ha="center", va="center", fontsize=8, color="grey",
                 transform=ax_venn.transAxes)
    ax_venn.text(cx_b + 0.10, cy - 0.12, f"{label_b} only",
                 ha="center", va="center", fontsize=8, color="grey",
                 transform=ax_venn.transAxes)

    # Overlap feature list inside / below Venn
    if inter:
        overlap_header = f"Shared features (n={len(inter)}):"
        overlap_lines  = [overlap_header] + [f"  {f}" for f in inter]
        overlap_text   = "\n".join(overlap_lines)
        ax_venn.text(0.50, cy - 0.20, overlap_text,
                     ha="center", va="top", fontsize=6.5,
                     color="#333333", family="monospace",
                     transform=ax_venn.transAxes,
                     bbox=dict(boxstyle="round,pad=0.3", facecolor="#f5f5f5",
                               edgecolor="#cccccc", alpha=0.8))

    # ── Left panel: A-only features ──────────────────────────
    ax_left.set_xlim(0, 1)
    ax_left.set_ylim(0, 1)

    ax_left.text(0.5, 0.97, f"{label_a} only  (n={len(only_a)})",
                 ha="center", va="top", fontsize=11, fontweight="bold",
                 color=color_a, transform=ax_left.transAxes)
    ax_left.plot([0.05, 0.95], [0.94, 0.94],
                 color=color_a, lw=0.8, alpha=0.4,
                 transform=ax_left.transAxes)

    if only_a:
        # rank label if importance available
        lines_a = []
        if df_a is not None:
            df_a_only = df_a[df_a["feature"].isin(set(only_a))]
            ranked = df_a_only["feature"].tolist()
            ranked += [f for f in only_a if f not in ranked]
            for i, feat in enumerate(ranked, 1):
                row_imp = df_a[df_a["feature"] == feat]
                if not row_imp.empty and "importance" in row_imp.columns:
                    imp = float(row_imp["importance"].iloc[0])
                    lines_a.append(f"{i:>2}. {feat}  [{imp:.4f}]")
                else:
                    lines_a.append(f"{i:>2}. {feat}")
        else:
            lines_a = [f"{i:>2}. {f}" for i, f in enumerate(only_a, 1)]

        feature_text_a = "\n".join(lines_a)
        ax_left.text(0.03, 0.92, feature_text_a,
                     ha="left", va="top", fontsize=6.5,
                     family="monospace", color="#222222",
                     transform=ax_left.transAxes,
                     wrap=False)
    else:
        ax_left.text(0.5, 0.5, "(none)", ha="center", va="center",
                     fontsize=10, color="grey", transform=ax_left.transAxes)

    # ── Right panel: B-only features ─────────────────────────
    ax_right.set_xlim(0, 1)
    ax_right.set_ylim(0, 1)

    ax_right.text(0.5, 0.97, f"{label_b} only  (n={len(only_b)})",
                  ha="center", va="top", fontsize=11, fontweight="bold",
                  color=color_b, transform=ax_right.transAxes)
    ax_right.plot([0.05, 0.95], [0.94, 0.94],
                  color=color_b, lw=0.8, alpha=0.4,
                  transform=ax_right.transAxes)

    if only_b:
        lines_b = []
        if df_b is not None:
            df_b_only = df_b[df_b["feature"].isin(set(only_b))]
            ranked = df_b_only["feature"].tolist()
            ranked += [f for f in only_b if f not in ranked]
            for i, feat in enumerate(ranked, 1):
                row_imp = df_b[df_b["feature"] == feat]
                if not row_imp.empty and "importance" in row_imp.columns:
                    imp = float(row_imp["importance"].iloc[0])
                    lines_b.append(f"{i:>2}. {feat}  [{imp:.4f}]")
                else:
                    lines_b.append(f"{i:>2}. {feat}")
        else:
            lines_b = [f"{i:>2}. {f}" for i, f in enumerate(only_b, 1)]

        feature_text_b = "\n".join(lines_b)
        ax_right.text(0.03, 0.92, feature_text_b,
                      ha="left", va="top", fontsize=6.5,
                      family="monospace", color="#222222",
                      transform=ax_right.transAxes,
                      wrap=False)
    else:
        ax_right.text(0.5, 0.5, "(none)", ha="center", va="center",
                      fontsize=10, color="grey", transform=ax_right.transAxes)

    # ── Title ─────────────────────────────────────────────────
    fig.suptitle(
        title + (f"\n{subtitle}" if subtitle else ""),
        fontsize=13, fontweight="bold", y=0.96,
    )

    # ── Border lines between panels ───────────────────────────
    for x_pos in [0.355, 0.645]:
        fig.add_artist(
            plt.Line2D([x_pos, x_pos], [0.02, 0.92],
                       transform=fig.transFigure,
                       color="#dddddd", lw=0.8)
        )

    ensure_dir(out_path.parent)
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    fig.savefig(out_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    print(f"  [OK] {out_path.name}")




# ── Enrichment direction barplot for shared features ─────────

def draw_enrichment_barplot(
    inter: List[str],
    df_a: Optional[pd.DataFrame],
    df_b: Optional[pd.DataFrame],
    out_path: Path,
    *,
    label_a: str,
    label_b: str,
    color_a: str,
    color_b: str,
    pos_label: str,
    neg_label: str,
    pal_binary_a: Dict[str, str],
    pal_binary_b: Dict[str, str],
    title: str,
    subtitle: str = "",
) -> None:
    """
    Paired horizontal bar chart for shared features.

    X-axis = MDI feature importance (not Cliff's delta).
    Colour  = Cliff's delta sign:
                positive -> enriched in pos_label (CRC colour)
                negative -> enriched in neg_label (HC colour)
    Sorted  = by Source A (Japan / young) MDI descending (highest at top).

    Layout: [Source A MDI bars] | [feature names + concordance] | [Source B MDI bars]
    """
    if not inter or df_a is None or df_b is None:
        print(f"  [SKIP barplot] inter empty or df missing: {out_path.name}")
        return

    # ── Build merged table ──────────────────────────────────────
    rows = []
    for feat in inter:
        ra = df_a[df_a["feature"] == feat]
        rb = df_b[df_b["feature"] == feat]

        # MDI importance
        imp_a = float(ra["importance"].iloc[0]) if (not ra.empty and "importance" in ra.columns) else 0.0
        imp_b = float(rb["importance"].iloc[0]) if (not rb.empty and "importance" in rb.columns) else 0.0

        # Cliff's delta sign for colour (fallback to log2FC sign)
        cd_a = float(ra["cliffs_delta"].iloc[0]) if (not ra.empty and "cliffs_delta" in ra.columns and ra["cliffs_delta"].notna().any()) else np.nan
        cd_b = float(rb["cliffs_delta"].iloc[0]) if (not rb.empty and "cliffs_delta" in rb.columns and rb["cliffs_delta"].notna().any()) else np.nan
        if np.isnan(cd_a) and not ra.empty and "log2FC" in ra.columns:
            cd_a = float(ra["log2FC"].iloc[0])
        if np.isnan(cd_b) and not rb.empty and "log2FC" in rb.columns:
            cd_b = float(rb["log2FC"].iloc[0])

        enr_a = str(ra["enrichment"].iloc[0]) if (not ra.empty and "enrichment" in ra.columns) else pos_label
        enr_b = str(rb["enrichment"].iloc[0]) if (not rb.empty and "enrichment" in rb.columns) else pos_label

        concordant = (not np.isnan(cd_a) and not np.isnan(cd_b) and cd_a * cd_b > 0)
        rows.append({
            "feature":    feat,
            "imp_a":      imp_a, "imp_b":  imp_b,
            "cd_a":       cd_a,  "cd_b":   cd_b,
            "enr_a":      enr_a, "enr_b":  enr_b,
            "concordant": concordant,
        })

    if not rows:
        return

    df = pd.DataFrame(rows)
    # Sort by Source A MDI descending — highest importance at TOP of barh
    df = df.sort_values("imp_a", ascending=True)   # barh draws bottom-up
    n  = len(df)

    # ── Colour by Cliff's delta sign ────────────────────────────
    labels_a = list(pal_binary_a.keys())   # [pos_label, neg_label]
    labels_b = list(pal_binary_b.keys())

    def _sign_color(cd_val, enr_val, pal, lbl_list):
        if pd.isna(cd_val):
            return pal.get(str(enr_val), "lightgrey")
        return pal[lbl_list[0]] if float(cd_val) > 0 else pal[lbl_list[1]]

    colors_a = [_sign_color(r.cd_a, r.enr_a, pal_binary_a, labels_a) for _, r in df.iterrows()]
    colors_b = [_sign_color(r.cd_b, r.enr_b, pal_binary_b, labels_b) for _, r in df.iterrows()]

    # ── Figure ──────────────────────────────────────────────────
    FS_TITLE = 15
    FS_LABEL = 14
    FS_TICK  = 12
    FS_FEAT  = 12
    FS_LEG   = 12

    row_h  = 0.46
    fig_h  = max(7.0, n * row_h + 4.0)
    fig_w  = 16.0

    fig, (ax_a, ax_mid, ax_b) = plt.subplots(
        1, 3, figsize=(fig_w, fig_h),
        gridspec_kw={"width_ratios": [4.5, 2.5, 4.5]},
    )
    fig.subplots_adjust(left=0.03, right=0.97, top=0.88, bottom=0.10, wspace=0.06)

    y_pos = np.arange(n)

    # ── Left panel: Source A MDI (mirrored — bars grow rightward toward centre) ──
    imp_a_vals = df["imp_a"].values
    x_max_a = max(imp_a_vals.max() * 1.2, 1e-4)
    ax_a.barh(y_pos, imp_a_vals, color=colors_a,
              edgecolor="white", linewidth=0.4, height=0.68, align="center")
    ax_a.set_xlim(x_max_a, 0)        # invert so bars grow toward centre
    ax_a.axvline(0, color="black", lw=1.0)
    ax_a.set_yticks([])
    ax_a.set_xlabel("MDI importance", fontsize=FS_LABEL)
    ax_a.set_title(label_a, fontsize=FS_TITLE, fontweight="bold", color=color_a, pad=8)
    ax_a.tick_params(axis="x", labelsize=FS_TICK)
    for spine in ["top", "left"]:
        ax_a.spines[spine].set_visible(False)
    # enrichment direction note
    ax_a.text(x_max_a * 0.98, -0.9,
              f"colour: enriched in {pos_label} (CRC) or {neg_label} (HC)",
              ha="left", va="top", fontsize=FS_TICK - 1, color="grey", style="italic")

    # ── Right panel: Source B MDI ────────────────────────────────
    imp_b_vals = df["imp_b"].values
    x_max_b = max(imp_b_vals.max() * 1.2, 1e-4)
    ax_b.barh(y_pos, imp_b_vals, color=colors_b,
              edgecolor="white", linewidth=0.4, height=0.68, align="center")
    ax_b.set_xlim(0, x_max_b)
    ax_b.axvline(0, color="black", lw=1.0)
    ax_b.set_yticks([])
    ax_b.set_xlabel("MDI importance", fontsize=FS_LABEL)
    ax_b.set_title(label_b, fontsize=FS_TITLE, fontweight="bold", color=color_b, pad=8)
    ax_b.tick_params(axis="x", labelsize=FS_TICK)
    for spine in ["top", "right"]:
        ax_b.spines[spine].set_visible(False)
    ax_b.text(x_max_b * 0.02, -0.9,
              f"colour: enriched in {pos_label} (CRC) or {neg_label} (HC)",
              ha="left", va="top", fontsize=FS_TICK - 1, color="grey", style="italic")

    # ── Middle panel: feature names + concordance dot ────────────
    ax_mid.set_xlim(0, 1)
    ax_mid.set_ylim(-0.5, n - 0.5)
    ax_mid.axis("off")

    n_conc = int(df["concordant"].sum())
    n_disc = n - n_conc

    for i, (_, row) in enumerate(df.iterrows()):
        dot_color = "#27ae60" if row["concordant"] else "#e74c3c"
        dot_sym   = "o"       if row["concordant"] else "D"
        ax_mid.scatter([0.08], [i], c=dot_color, s=55, marker=dot_sym,
                       zorder=3, linewidths=0)
        ax_mid.text(0.18, i, row["feature"],
                    ha="left", va="center", fontsize=FS_FEAT,
                    color="#111111", style="italic")

    ax_mid.text(0.5, n + 0.15,
                f"n={n}  |  {n_conc} concordant  |  {n_disc} discordant",
                ha="center", va="bottom", fontsize=FS_TICK,
                color="#444444", fontweight="bold")

    # ── Legend ───────────────────────────────────────────────────
    import matplotlib.patches as mpatches
    labels_list = list(pal_binary_a.keys())
    handles = [
        mpatches.Patch(facecolor=pal_binary_a[labels_list[0]],
                       label=f"Enriched in {labels_list[0]} (Cliff's delta > 0)"),
        mpatches.Patch(facecolor=pal_binary_a[labels_list[1]],
                       label=f"Enriched in {labels_list[1]} (Cliff's delta <= 0)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#27ae60",
                   markersize=10, label="Concordant direction"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#e74c3c",
                   markersize=10, label="Discordant direction"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=4,
               fontsize=FS_LEG, framealpha=0.9,
               bbox_to_anchor=(0.5, 0.01))

    # ── Title ────────────────────────────────────────────────────
    fig.suptitle(
        title + (f"\n{subtitle}" if subtitle else ""),
        fontsize=FS_TITLE + 1, fontweight="bold", y=0.97,
    )

    ensure_dir(out_path.parent)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    fig.savefig(out_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    print(f"  [OK] {out_path.name}")


# ── TYPE 1: Cross-cohort Venn ────────────────────────────────

def run_crosscohort_venns(
    results_root: Path,
    out_root: Path,
    *,
    topN_list: List[int],
) -> None:
    """
    Japan MATCHED vs China UNMATCHED — metaG AND ko — both pairs.
    FIX: was using japan/subset. Now correctly uses japan/matched.
    """
    print("\n" + "=" * 60)
    print("TYPE 1 — Cross-cohort Venn: Japan matched vs China unmatched")
    print("Datasets: metaG, ko")
    print("=" * 60)

    for dataset in CROSSCOHORT_DATASETS:
        for pair in PAIRS:
            pair_label = PAIR_LABELS[pair]
            print(f"\n── {dataset} | {pair_label} ──")

            for N in topN_list:
                set_jp = load_topN_features(
                    results_root, "japan", CROSSCOHORT_JAPAN_LAYER,
                    dataset, pair, N)
                set_cn = load_topN_features(
                    results_root, "china", CROSSCOHORT_CHINA_LAYER,
                    dataset, pair, N)

                if set_jp is None or set_cn is None:
                    print(f"  [SKIP] top{N} — missing feature CSV")
                    continue

                df_jp = load_topN_with_importance(
                    results_root, "japan", CROSSCOHORT_JAPAN_LAYER,
                    dataset, pair, N)
                df_cn = load_topN_with_importance(
                    results_root, "china", CROSSCOHORT_CHINA_LAYER,
                    dataset, pair, N)

                # output path — now correctly labeled matched vs unmatched
                out_dir = (
                    out_root / "crosscohort_venn" / pair / dataset
                    / f"japan_{CROSSCOHORT_JAPAN_LAYER}__vs__china_{CROSSCOHORT_CHINA_LAYER}"
                )
                ensure_dir(out_dir)
                out_fp = out_dir / f"venn_top{N}.png"

                ds_label = "Metagenomics (species)" if dataset == "metaG" else "KEGG Ortholog (KO)"
                color_a  = DATASET_COLORS.get(dataset, JAPAN_COLOR)

                draw_venn_with_featurelist(
                    set_jp, set_cn,
                    out_fp,
                    label_a=f"Japan\n({CROSSCOHORT_JAPAN_LAYER})",
                    label_b=f"China\n({CROSSCOHORT_CHINA_LAYER})",
                    color_a=color_a,
                    color_b=CHINA_COLOR,
                    title=f"Cross-cohort Feature Overlap — {ds_label}",
                    subtitle=f"{pair_label}  |  Top {N} features  |  "
                             f"Japan {CROSSCOHORT_JAPAN_LAYER} vs China {CROSSCOHORT_CHINA_LAYER}",
                    topN=N,
                    df_a=df_jp,
                    df_b=df_cn,
                )

                # Enrichment direction barplot for shared features
                inter_set = set_jp & set_cn
                if inter_set:
                    bar_fp  = out_dir / f"enrichment_direction_top{N}.png"
                    pos_lbl = "eoCRC" if pair == "eocrc_vs_yhc" else "loCRC"
                    neg_lbl = "yHC"   if pair == "eocrc_vs_yhc" else "oHC"
                    # palette: same pos/neg labels for both cohorts
                    pal = {pos_lbl: "#C94C6A", neg_lbl: "#9ECAE1"}
                    draw_enrichment_barplot(
                        sorted(inter_set),
                        df_jp, df_cn,
                        bar_fp,
                        label_a=f"Japan ({CROSSCOHORT_JAPAN_LAYER})",
                        label_b=f"China ({CROSSCOHORT_CHINA_LAYER})",
                        color_a=color_a,
                        color_b=CHINA_COLOR,
                        pos_label=pos_lbl,
                        neg_label=neg_lbl,
                        pal_binary_a=pal,
                        pal_binary_b=pal,
                        title=f"Enrichment Direction — Shared Features — {ds_label}",
                        subtitle=f"{pair_label}  |  Top {N}  |  "
                                 f"Japan {CROSSCOHORT_JAPAN_LAYER} vs China {CROSSCOHORT_CHINA_LAYER}",
                    )

            # save xlsx summary for this dataset × pair
            _save_overlap_xlsx(
                results_root, out_root,
                cohort_a="japan", layer_a=CROSSCOHORT_JAPAN_LAYER,
                cohort_b="china", layer_b=CROSSCOHORT_CHINA_LAYER,
                dataset=dataset, pair=pair,
                topN_list=topN_list,
                out_subdir="crosscohort_venn",
            )


# ── TYPE 2: Within-Japan young vs old model Venn ─────────────

def run_withinjapan_venns(
    results_root: Path,
    out_root: Path,
    *,
    topN_list: List[int],
) -> None:
    """
    Within Japan: compare top features from the eoCRC model (young)
    vs loCRC model (old) — per layer × dataset.
    Shows which features are shared between the two age-group classifiers.
    """
    print("\n" + "=" * 60)
    print("TYPE 2 — Within-Japan Venn: young model vs old model")
    print("Layers: matched, matched_metab, subset")
    print("=" * 60)

    for layer in WITHINJAPAN_LAYERS:
        datasets = WITHINJAPAN_DATASETS[layer]
        for dataset in datasets:
            print(f"\n── Japan/{layer}/{dataset} ──")

            for N in topN_list:
                # young model = eocrc_vs_yhc pair
                # old model   = locrc_vs_ohc pair
                set_young = load_topN_features(
                    results_root, "japan", layer, dataset, "eocrc_vs_yhc", N)
                set_old = load_topN_features(
                    results_root, "japan", layer, dataset, "locrc_vs_ohc", N)

                if set_young is None or set_old is None:
                    print(f"  [SKIP] top{N} — missing feature CSV")
                    continue

                df_young = load_topN_with_importance(
                    results_root, "japan", layer, dataset, "eocrc_vs_yhc", N)
                df_old = load_topN_with_importance(
                    results_root, "japan", layer, dataset, "locrc_vs_ohc", N)

                out_dir = (
                    out_root / "withinjapan_venn" / layer / dataset
                )
                ensure_dir(out_dir)
                out_fp = out_dir / f"venn_young_vs_old_top{N}.png"

                ds_label = {
                    "metaG": "Metagenomics (species)",
                    "ko":    "KEGG Ortholog (KO)",
                    "metaB": "Metabolomics",
                }.get(dataset, dataset)

                draw_venn_with_featurelist(
                    set_young, set_old,
                    out_fp,
                    label_a="Young model\n(EO-CRC vs yHC)",
                    label_b="Old model\n(LO-CRC vs oHC)",
                    color_a=EO_COLOR,
                    color_b=LO_COLOR,
                    title=f"Within-Japan Feature Overlap — {ds_label}",
                    subtitle=f"Japan {layer}  |  Top {N} features  |  "
                             f"Young classifier vs Old classifier",
                    topN=N,
                    df_a=df_young,
                    df_b=df_old,
                )

                # Enrichment direction barplot for shared features
                inter_wj = set_young & set_old
                if inter_wj:
                    bar_fp_wj = out_dir / f"enrichment_direction_top{N}.png"
                    pal_eo = {"CRC": "#C94C6A", "HC": "#9ECAE1"}
                    pal_lo = {"CRC": "#C94C6A", "HC": "#9ECAE1"}
                    draw_enrichment_barplot(
                        sorted(inter_wj),
                        df_young, df_old,
                        bar_fp_wj,
                        label_a="Young model (EO-CRC vs yHC)",
                        label_b="Old model (LO-CRC vs oHC)",
                        color_a=EO_COLOR,
                        color_b=LO_COLOR,
                        pos_label="CRC",
                        neg_label="HC",
                        pal_binary_a=pal_eo,
                        pal_binary_b=pal_lo,
                        title=f"Enrichment Direction — Shared Features — {ds_label}",
                        subtitle=f"Japan {layer}  |  Top {N}  |  Young vs Old classifier",
                    )

            # xlsx summary
            _save_withinjapan_xlsx(
                results_root, out_root,
                layer=layer, dataset=dataset,
                topN_list=topN_list,
            )


# ── Excel summary helpers ─────────────────────────────────────

def _save_overlap_xlsx(
    results_root: Path,
    out_root: Path,
    *,
    cohort_a: str, layer_a: str,
    cohort_b: str, layer_b: str,
    dataset: str, pair: str,
    topN_list: List[int],
    out_subdir: str,
) -> None:
    out_dir = (
        out_root / out_subdir / pair / dataset
        / f"{cohort_a}_{layer_a}__vs__{cohort_b}_{layer_b}"
    )
    ensure_dir(out_dir)
    xlsx_fp = out_dir / "overlap_summary.xlsx"

    rows = []
    with pd.ExcelWriter(xlsx_fp, engine="openpyxl") as xl:
        for N in topN_list:
            set_a = load_topN_features(results_root, cohort_a, layer_a, dataset, pair, N)
            set_b = load_topN_features(results_root, cohort_b, layer_b, dataset, pair, N)
            if set_a is None or set_b is None:
                continue
            inter   = set_a & set_b
            only_a  = set_a - set_b
            only_b  = set_b - set_a
            rows.append({
                "pair": pair, "dataset": dataset,
                f"{cohort_a}_layer": layer_a, f"{cohort_b}_layer": layer_b,
                "topN": N,
                f"{cohort_a}_only_n": len(only_a),
                "overlap_n":          len(inter),
                f"{cohort_b}_only_n": len(only_b),
                "jaccard": round(len(inter) / len(set_a | set_b), 3) if (set_a | set_b) else 0,
            })
            pd.DataFrame({"feature": sorted(inter)}).to_excel(
                xl, sheet_name=f"N{N}_overlap"[:31], index=False)
            pd.DataFrame({"feature": sorted(only_a)}).to_excel(
                xl, sheet_name=f"N{N}_{cohort_a}_only"[:31], index=False)
            pd.DataFrame({"feature": sorted(only_b)}).to_excel(
                xl, sheet_name=f"N{N}_{cohort_b}_only"[:31], index=False)
        if rows:
            pd.DataFrame(rows).to_excel(xl, sheet_name="summary", index=False)
    print(f"  [OK] xlsx -> {xlsx_fp.name}")


def _save_withinjapan_xlsx(
    results_root: Path,
    out_root: Path,
    *,
    layer: str,
    dataset: str,
    topN_list: List[int],
) -> None:
    out_dir = out_root / "withinjapan_venn" / layer / dataset
    ensure_dir(out_dir)
    xlsx_fp = out_dir / "overlap_summary_young_vs_old.xlsx"

    rows = []
    with pd.ExcelWriter(xlsx_fp, engine="openpyxl") as xl:
        for N in topN_list:
            set_y = load_topN_features(results_root, "japan", layer, dataset, "eocrc_vs_yhc", N)
            set_o = load_topN_features(results_root, "japan", layer, dataset, "locrc_vs_ohc", N)
            if set_y is None or set_o is None:
                continue
            inter  = set_y & set_o
            only_y = set_y - set_o
            only_o = set_o - set_y
            rows.append({
                "layer": layer, "dataset": dataset, "topN": N,
                "young_only_n": len(only_y),
                "overlap_n":    len(inter),
                "old_only_n":   len(only_o),
                "jaccard": round(len(inter) / len(set_y | set_o), 3) if (set_y | set_o) else 0,
            })
            pd.DataFrame({"feature": sorted(inter)}).to_excel(
                xl, sheet_name=f"N{N}_overlap"[:31], index=False)
            pd.DataFrame({"feature": sorted(only_y)}).to_excel(
                xl, sheet_name=f"N{N}_young_only"[:31], index=False)
            pd.DataFrame({"feature": sorted(only_o)}).to_excel(
                xl, sheet_name=f"N{N}_old_only"[:31], index=False)
        if rows:
            pd.DataFrame(rows).to_excel(xl, sheet_name="summary", index=False)
    print(f"  [OK] xlsx -> {xlsx_fp.name}")


# ── Also fix 02_run_withinpair_cv.py call ────────────────────

def fix_note() -> None:
    print("""
╔══════════════════════════════════════════════════════════════╗
║  BUG FIX NOTE — 02_run_withinpair_cv.py                     ║
║                                                              ║
║  Original code (line 383-385):                               ║
║    make_overlap_venns(                                       ║
║        out_root, pair=pair, dataset="metaG",                 ║
║        japan_layer="subset",   ← WRONG                      ║
║        china_layer="unmatched",                              ║
║    )                                                         ║
║                                                              ║
║  Should be:                                                  ║
║    make_overlap_venns(                                       ║
║        out_root, pair=pair, dataset="metaG",                 ║
║        japan_layer="matched",  ← FIXED                      ║
║        china_layer="unmatched",                              ║
║    )                                                         ║
║  AND call it again with dataset="ko"                         ║
║                                                              ║
║  This script (plot_venn_overlaps.py) supersedes that         ║
║  make_overlap_venns call entirely — use this instead.        ║
╚══════════════════════════════════════════════════════════════╝
""")


# ── Main ─────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description="Generate all Venn overlap diagrams with full feature lists."
    )
    ap.add_argument("--results_root", default="results/ml/withinpair",
                    help="Root of withinpair results (same as 02_run_withinpair_cv.py out_root)")
    ap.add_argument("--out_root", default="results/ml/withinpair",
                    help="Where to write Venn outputs (default: same as results_root)")
    ap.add_argument("--topN", nargs="+", type=int, default=[20, 30, 40, 50],
                    help="Top-N feature thresholds to generate Venns for")
    ap.add_argument("--type", choices=["crosscohort", "withinjapan", "both"],
                    default="both",
                    help="Which Venn type to run")
    args = ap.parse_args()

    results_root = Path(args.results_root)
    out_root     = Path(args.out_root)
    topN_list    = sorted(args.topN)

    fix_note()

    print(f"Results root : {results_root}")
    print(f"Output root  : {out_root}")
    print(f"Top-N values : {topN_list}")

    if args.type in ("crosscohort", "both"):
        run_crosscohort_venns(results_root, out_root, topN_list=topN_list)

    if args.type in ("withinjapan", "both"):
        run_withinjapan_venns(results_root, out_root, topN_list=topN_list)

    print("\nDONE.")
    print(f"\nOutput structure:")
    print(f"  {out_root}/crosscohort_venn/")
    print(f"    {{pair}}/{{dataset}}/japan_matched__vs__china_unmatched/")
    print(f"      venn_top20.png  venn_top30.png  venn_top40.png  venn_top50.png")
    print(f"      overlap_summary.xlsx  (Japan-only / overlap / China-only per N)")
    print(f"  {out_root}/withinjapan_venn/")
    print(f"    {{layer}}/{{dataset}}/")
    print(f"      venn_young_vs_old_top20.png  ...top50.png")
    print(f"      overlap_summary_young_vs_old.xlsx")


if __name__ == "__main__":
    main()
