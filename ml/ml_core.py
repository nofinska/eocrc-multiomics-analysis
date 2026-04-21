#!/usr/bin/env python3
# Shared ML functions used by all analysis scripts.
# Covers data loading, feature filtering, repeated OOF cross-validation,
# bootstrap confidence intervals for ROC-AUC and AUPRC, feature importance,
# and all plotting helpers.

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import (
    average_precision_score,
    precision_recall_curve,
)
from sklearn.preprocessing import StandardScaler


# --- IO helpers ---

def ensure_dir(p: Path) -> None:
    p.mkdir(parents=True, exist_ok=True)


def read_table(path: str) -> pd.DataFrame:
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Missing file: {path}")
    if path.lower().endswith((".tsv", ".txt")):
        df = pd.read_csv(path, sep="\t", low_memory=False)
    else:
        df = pd.read_csv(path, low_memory=False)
    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]
    if "sample_id" in df.columns:
        df["sample_id"] = df["sample_id"].astype(str).str.strip()
    return df


def save_png_pdf(fig: plt.Figure, out_png: Path, *, dpi: int = 200) -> None:
    fig.savefig(out_png, dpi=dpi)
    fig.savefig(out_png.with_suffix(".pdf"))


# --- Dataset loading and merging ---

def _prefix_columns(df: pd.DataFrame, prefix: str) -> pd.DataFrame:
    """Add prefix__ to every column except sample_id."""
    out = df.copy()
    out.columns = [
        "sample_id" if c == "sample_id" else f"{prefix}__{c}"
        for c in out.columns
    ]
    return out


def clean_feature_names_metag(abund: pd.DataFrame, dataset: str) -> pd.DataFrame:
    """Strip s__/g__ prefixes; replace underscores with spaces for species."""
    ds = dataset.lower()
    if ds not in ["species", "genus"]:
        return abund
    out = abund.copy()
    new_cols = []
    for c in out.columns:
        if c == "sample_id":
            new_cols.append(c)
            continue
        name = str(c)
        if ds == "species" and name.startswith("s__"):
            name = name[3:]
        if ds == "genus" and name.startswith("g__"):
            name = name[3:]
        if ds == "species":
            name = name.replace("_", " ")
        new_cols.append(name)
    out.columns = new_cols
    return out


# ============================================================
# Shared dataset loader
# ============================================================

VALID_DATASETS = frozenset(["metaG", "metaB", "ko", "species_ko", "species_metaB", "all"])

# Which data sources each tag needs
_NEEDS_METAB = frozenset(["metaB", "species_metaB", "all"])
_NEEDS_KO    = frozenset(["ko", "species_ko", "all"])


def dataset_available_for_cohort(
    cohort: str,
    dataset: str,
    abund_paths: Dict[str, dict],
) -> bool:
    """
    Return True if all required abundance files are configured
    for (cohort, dataset). Use this before load_dataset_table
    to skip unavailable combos gracefully.
    """
    paths = abund_paths.get(cohort.lower(), {}) or {}
    if dataset in _NEEDS_METAB and not paths.get("metabolome"):
        return False
    if dataset in _NEEDS_KO and not paths.get("ko"):
        return False
    return True


def load_dataset_table(
    cohort: str,
    dataset: str,
    abund_paths: Dict[str, dict],
) -> pd.DataFrame:
    """
    Load and merge the abundance table(s) for a (cohort, dataset) combo.

    Dataset tags:
      metaG         metagenomics species (no prefix)
      metaB         metabolome (no prefix)
      ko            KEGG ortholog abundances (no prefix)
      species_ko    species (sp__) merged with KO (ko__)
      species_metaB species (sp__) merged with metabolome (met__)
      all           species + KO + metabolome (sp__, ko__, met__ prefixes)

    Feature prefixes allow the model to distinguish data layers in merged tables.
    Raises ValueError for unknown dataset tag or missing path configuration.
    """
    c = cohort.lower().strip()
    paths = abund_paths.get(c)
    if paths is None:
        raise ValueError(f"No abundance paths configured for cohort '{cohort}'.")

    def _species() -> pd.DataFrame:
        df = read_table(paths["species"])
        return clean_feature_names_metag(df, "species")

    def _ko() -> pd.DataFrame:
        if "ko" not in paths:
            raise ValueError(
                f"KO abundance path not configured for cohort '{cohort}'. "
                f"Cannot load dataset '{dataset}'."
            )
        return read_table(paths["ko"])

    def _metab() -> pd.DataFrame:
        if "metabolome" not in paths:
            raise ValueError(
                f"Metabolome path not configured for cohort '{cohort}'. "
                f"Cannot load dataset '{dataset}'."
            )
        return read_table(paths["metabolome"])

    if dataset == "metaG":
        return _species()

    if dataset == "metaB":
        return _metab()

    if dataset == "ko":
        return _ko()

    if dataset == "species_ko":
        sp = _prefix_columns(_species(), "sp")
        ko = _prefix_columns(_ko(), "ko")
        return sp.merge(ko, on="sample_id", how="inner")

    if dataset == "species_metaB":
        sp  = _prefix_columns(_species(), "sp")
        met = _prefix_columns(_metab(), "met")
        return sp.merge(met, on="sample_id", how="inner")

    if dataset == "all":
        sp  = _prefix_columns(_species(), "sp")
        ko  = _prefix_columns(_ko(), "ko")
        met = _prefix_columns(_metab(), "met")
        tmp = sp.merge(ko,  on="sample_id", how="inner")
        return tmp.merge(met, on="sample_id", how="inner")

    raise ValueError(
        f"Unknown dataset '{dataset}'. Valid options: {sorted(VALID_DATASETS)}"
    )


def filter_params_for_dataset(dataset: str) -> "FilterParams":
    """
    Filter thresholds per dataset tag:
      metaG         prevalence 0.05, abundance 1e-6  (sparse compositional data)
      metaB         no filtering (metabolite intensities; near-zero values are meaningful)
      ko            prevalence 0.05 only (KO near-zero values are legitimate)
      species_ko    prevalence 0.05 (KO columns include near-zero values)
      species_metaB prevalence 0.05
      all           prevalence 0.05
    """
    if dataset == "metaG":
        return FilterParams(prevalence_floor=0.05, abundance_floor=1e-6)
    if dataset == "metaB":
        return FilterParams(prevalence_floor=0.0, abundance_floor=0.0)
    return FilterParams(prevalence_floor=0.05, abundance_floor=0.0)


# --- Pair and group definitions ---

PAIR_TO_AGEGROUPS: Dict[str, List[str]] = {
    "eocrc_vs_yhc": ["eoCRC", "yHC"],
    "locrc_vs_ohc": ["loCRC", "oHC"],
}

WITHINAGE_PAIRS: Dict[str, Tuple[str, str]] = {
    "eocrc_vs_locrc": ("eoCRC", "loCRC"),
    "yhc_vs_ohc":     ("yHC",   "oHC"),
}


def subset_pair(meta: pd.DataFrame, pair: str) -> pd.DataFrame:
    key = pair.lower()
    if key not in PAIR_TO_AGEGROUPS:
        raise ValueError(f"pair must be one of {list(PAIR_TO_AGEGROUPS.keys())}")
    keep = PAIR_TO_AGEGROUPS[key]
    return meta[meta["age_groups"].isin(keep)].copy()


def drop_crc_stage0_only(
    meta: pd.DataFrame,
    stage_col: str = "stage",
    groups_col: str = "groups",
) -> Tuple[pd.DataFrame, int]:
    if stage_col not in meta.columns:
        return meta, 0
    m = meta.copy()
    s = m[stage_col].astype(str).str.strip().str.replace(" ", "_", regex=False)
    s = s.replace({"S0": "Stage_0", "Stage0": "Stage_0", "Stage_0": "Stage_0"})
    m["_stage_norm"] = s
    is_crc = (m[groups_col].astype(str) == "CRC")
    before = int(m.shape[0])
    m = m[~(is_crc & (m["_stage_norm"] == "Stage_0"))].copy()
    m = m.drop(columns=["_stage_norm"])
    return m, before - int(m.shape[0])


# ============================================================
# X/y construction
# ============================================================

def build_xy(
    abund: pd.DataFrame,
    meta: pd.DataFrame,
    *,
    pos: str = "CRC",
    neg: str = "HC",
) -> Tuple[pd.DataFrame, pd.Series]:
    for col in ["sample_id"]:
        if col not in abund.columns:
            raise ValueError(f"[abundance] missing column: {col}")
        if col not in meta.columns:
            raise ValueError(f"[metadata] missing column: {col}")
    for col in ["groups", "age_groups"]:
        if col not in meta.columns:
            raise ValueError(f"[metadata] missing required column: {col}")

    a = abund.set_index("sample_id")
    m = meta.set_index("sample_id")
    common = a.index.intersection(m.index)
    if len(common) == 0:
        raise ValueError(
            "No overlapping sample_id between abundance and metadata."
        )
    X = a.loc[common].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    g = m.loc[common, "groups"].astype(str)
    y = pd.Series(
        np.where(g == pos, 1, np.where(g == neg, 0, np.nan)),
        index=common,
    )
    if y.isna().any():
        bad = g[y.isna()].value_counts().to_dict()
        raise ValueError(
            f"Unexpected groups values. Expected {pos}/{neg}. Found: {bad}"
        )
    return X, y.astype(int)


# ============================================================
# Filtering / pseudocount / enrichment
# ============================================================

@dataclass
class FilterParams:
    prevalence_floor: float = 0.05
    abundance_floor: float = 0.0
    min_var: Optional[float] = None
    max_features: Optional[int] = None


def compute_pseudocount(
    X: pd.DataFrame,
    method: str = "half_min_nonzero",
) -> float:
    method = method.lower()
    if method == "fixed_1e-9":
        return 1e-9
    vals = X.to_numpy().ravel()
    nz = vals[vals > 0]
    if nz.size == 0:
        return 1e-12
    if method == "q1_nonzero":
        return max(float(np.quantile(nz, 0.01)), 1e-12)
    return max(float(np.min(nz) * 0.5), 1e-12)


def enrichment_direction_log2(
    X_raw: pd.DataFrame,
    y: pd.Series,
    pseudo: float,
    *,
    pos_label: str = "CRC",
    neg_label: str = "HC",
) -> pd.DataFrame:
    """
    Compute log2FC on log2(X+pseudo): mean(y==1) - mean(y==0).
    Labels enrichment as pos_label (log2FC > 0) or neg_label (log2FC <= 0).
    For within-age runs, pass e.g. pos_label="eoCRC", neg_label="loCRC".
    """
    Z = np.log2(X_raw + pseudo)
    stat = Z[y == 1].mean(axis=0) - Z[y == 0].mean(axis=0)
    out = stat.rename("log2FC").reset_index()
    out.columns = ["feature", "log2FC"]
    out["enrichment"] = np.where(out["log2FC"] > 0, pos_label, neg_label)
    return out


def cliffs_delta_vectorized(
    X: pd.DataFrame,
    y: pd.Series,
    *,
    pos_label: int = 1,
    neg_label: int = 0,
) -> pd.DataFrame:
    """
    Compute Cliff's delta for every feature column.

    Cliff's delta = (# pairs where pos > neg - # pairs where pos < neg)
                    / (n_pos * n_neg)
    Range: [-1, +1].
      +1  = all pos values exceed all neg values
      -1  = all neg values exceed all pos values
       0  = no tendency

    Interpretation thresholds (Romano et al.):
      |d| < 0.147  negligible
      |d| < 0.330  small
      |d| < 0.474  medium
      >= 0.474     large
    """
    pos_vals = X.loc[y == pos_label].to_numpy(dtype=float)  # (n_pos, n_feat)
    neg_vals = X.loc[y == neg_label].to_numpy(dtype=float)  # (n_neg, n_feat)
    n_pos, n_neg = pos_vals.shape[0], neg_vals.shape[0]
    denom = n_pos * n_neg

    # Broadcast comparison: (n_pos, n_neg, n_feat)
    # Use chunked approach to avoid OOM on large feature sets
    n_feat  = pos_vals.shape[1]
    delta   = np.zeros(n_feat, dtype=float)
    chunk   = 50  # features per chunk
    for start in range(0, n_feat, chunk):
        end    = min(start + chunk, n_feat)
        p_c    = pos_vals[:, start:end][:, np.newaxis, :]  # (n_pos, 1, c)
        n_c    = neg_vals[np.newaxis, :, start:end]        # (1, n_neg, c)
        gt     = (p_c > n_c).sum(axis=(0, 1))
        lt     = (p_c < n_c).sum(axis=(0, 1))
        delta[start:end] = (gt - lt) / denom

    out = pd.DataFrame({
        "feature":     X.columns.tolist(),
        "cliffs_delta": delta.tolist(),
    })
    return out


def filter_fit(X_train: pd.DataFrame, params: FilterParams) -> List[str]:
    prev    = (X_train > 0).mean(axis=0)
    mean_ab = X_train.mean(axis=0)
    keep    = (prev >= params.prevalence_floor) & (mean_ab >= params.abundance_floor)
    if params.min_var is not None:
        keep = keep & (X_train.var(axis=0) >= float(params.min_var))
    kept = X_train.columns[keep].tolist()
    if params.max_features is not None and len(kept) > int(params.max_features):
        Xtmp   = X_train.loc[:, kept]
        rank_df = pd.DataFrame({
            "feature": Xtmp.columns,
            "prev":    (Xtmp > 0).mean(axis=0).values,
            "mean":    Xtmp.mean(axis=0).values,
        }).sort_values(["prev", "mean"], ascending=False)
        kept = rank_df["feature"].head(int(params.max_features)).tolist()
    return kept


def filter_apply(X: pd.DataFrame, kept_features: List[str]) -> pd.DataFrame:
    common = [c for c in kept_features if c in X.columns]
    return X.loc[:, common].copy().fillna(0.0)


# ============================================================
# Bootstrap CI helpers
# ============================================================

def _interp_pr_to_grid(
    p: np.ndarray,
    r: np.ndarray,
    recall_grid: np.ndarray,
) -> np.ndarray:
    r_inc, p_inc = r[::-1], p[::-1]
    r_u, idx = np.unique(r_inc, return_index=True)
    p_u = p_inc[idx]
    if r_u.size == 1:
        return np.full_like(recall_grid, float(p_u[0]), dtype=float)
    return np.interp(recall_grid, r_u, p_u, left=float(p_u[0]), right=float(p_u[-1]))


def pr_curve_with_ci(
    y_true: np.ndarray,
    y_score: np.ndarray,
    *,
    n_boot: int,
    seed: int,
    n_grid: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float, float, int]:
    rng          = np.random.default_rng(seed)
    recall_grid  = np.linspace(0, 1, n_grid)
    p, r, _      = precision_recall_curve(y_true, y_score)
    prec_hat     = _interp_pr_to_grid(p, r, recall_grid)
    auprc_hat    = float(average_precision_score(y_true, y_score))
    boot_c, boot_a = [], []
    n = len(y_true)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt, ys = y_true[idx], y_score[idx]
        if len(np.unique(yt)) < 2:
            continue
        pb, rb, _ = precision_recall_curve(yt, ys)
        boot_c.append(_interp_pr_to_grid(pb, rb, recall_grid))
        boot_a.append(float(average_precision_score(yt, ys)))
    boot_c = np.asarray(boot_c)
    boot_a = np.asarray(boot_a)
    if boot_c.size == 0:
        nan_arr = np.full_like(recall_grid, np.nan, dtype=float)
        return recall_grid, prec_hat, nan_arr, nan_arr, auprc_hat, np.nan, np.nan, 0
    return (
        recall_grid, prec_hat,
        np.quantile(boot_c, 0.025, axis=0),
        np.quantile(boot_c, 0.975, axis=0),
        auprc_hat,
        float(np.quantile(boot_a, 0.025)),
        float(np.quantile(boot_a, 0.975)),
        int(len(boot_a)),
    )


# ============================================================
# Plots
# ============================================================

def plot_pr_oof_ci95(
    y_true: np.ndarray,
    y_score: np.ndarray,
    out_png: Path,
    *,
    title: str,
    line_color: str,
    n_boot: int,
    seed: int,
    n_grid: int,
) -> Tuple[float, float, float, int]:
    recall_grid, prec_hat, prec_lo, prec_hi, auprc_hat, auprc_lo, auprc_hi, used = (
        pr_curve_with_ci(y_true, y_score, n_boot=n_boot, seed=seed, n_grid=n_grid)
    )
    fig, ax = plt.subplots()
    ax.plot(recall_grid, prec_hat, color=line_color, linewidth=2,
            label=f"AUPRC={auprc_hat:.3f} (95% CI {auprc_lo:.3f}–{auprc_hi:.3f})")
    ax.fill_between(recall_grid, prec_lo, prec_hi, color=line_color, alpha=0.2,
                    label=f"95% CI band (n_boot={used})")
    base = float(np.mean(y_true))
    ax.hlines(base, 0, 1, linestyles="--", linewidth=1,
              label=f"Baseline prevalence={base:.3f}")
    ax.set_xlabel("Recall")
    ax.set_ylabel("Precision")
    ax.set_title(title)
    ax.legend(loc="lower left")
    fig.tight_layout()
    save_png_pdf(fig, out_png, dpi=200)
    plt.close(fig)
    return float(auprc_hat), float(auprc_lo), float(auprc_hi), int(used)


def plot_topN_importance(
    fi_mean: pd.DataFrame,
    N: int,
    out_png: Path,
    out_csv: Path,
    *,
    title: str,
    pal_binary: Dict[str, str],
    italicize_taxa: bool = False,
) -> None:
    """
    Horizontal bar chart: top-N features by mean MDI importance.
    Bar colour = Cliff's delta sign -> CRC or HC palette colour (flat, no gradient).
    Falls back to log2FC enrichment colour if cliffs_delta absent.

    pal_binary: 2-key dict, e.g. {"CRC": "#C94C6A", "HC": "#9ECAE1"}
    """
    df     = fi_mean.head(N).copy().sort_values("importance", ascending=True)
    df.to_csv(out_csv, index=False)
    labels = list(pal_binary.keys())   # [pos_label, neg_label]

    # Colour by Cliff's delta sign; fall back to log2FC enrichment
    has_cd = "cliffs_delta" in df.columns and df["cliffs_delta"].notna().any()
    if has_cd:
        colors = [
            pal_binary[labels[0]] if float(d) > 0 else pal_binary[labels[1]]
            if not pd.isna(d) else pal_binary.get(str(e), "grey")
            for d, e in zip(df["cliffs_delta"], df["enrichment"])
        ]
    else:
        colors = df["enrichment"].map(pal_binary).fillna("grey").tolist()

    FS_LABEL = 13
    FS_TICK  = 12
    FS_TITLE = 14
    FS_LEG   = 11

    fig, ax = plt.subplots(figsize=(10, max(7, 0.32 * N + 2)))
    ax.barh(df["feature"].astype(str), df["importance"],
            color=colors, edgecolor="white", linewidth=0.4, height=0.72)

    if italicize_taxa:
        for tick in ax.get_yticklabels():
            tick.set_fontstyle("italic")
            tick.set_fontsize(FS_TICK)
    else:
        ax.tick_params(axis="y", labelsize=FS_TICK)
    ax.tick_params(axis="x", labelsize=FS_TICK)
    ax.set_xlabel("Mean feature importance (MDI)", fontsize=FS_LABEL)
    ax.set_title(title, fontsize=FS_TITLE, fontweight="bold", pad=8)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    from matplotlib.patches import Patch as _Patch
    ax.legend(
        handles=[
            _Patch(facecolor=pal_binary[labels[0]],
                   label=f"Enriched in {labels[0]}"),
            _Patch(facecolor=pal_binary[labels[1]],
                   label=f"Enriched in {labels[1]}"),
        ],
        fontsize=FS_LEG, loc="lower right", framealpha=0.85,
    )

    fig.tight_layout()
    save_png_pdf(fig, out_png, dpi=200)
    plt.close(fig)


def compute_feature_stability(
    fi_df: pd.DataFrame,
    enrich_df: pd.DataFrame,
    *,
    top_k: int,
    cliffs_df: Optional[pd.DataFrame] = None,
) -> pd.DataFrame:
    fi_s = fi_df.sort_values(
        ["model_id", "importance"], ascending=[True, False]
    ).copy()
    fi_s["rank_in_model"] = fi_s.groupby("model_id").cumcount() + 1
    sel = fi_s[fi_s["rank_in_model"] <= top_k].copy()
    n_models = int(fi_df["model_id"].nunique())
    sel_counts = sel.groupby("feature", as_index=False).agg(
        selected_models=("model_id", "nunique"),
        mean_importance_selected=("importance", "mean"),
    )
    sel_counts["n_models"] = n_models
    sel_counts["selection_frequency"] = sel_counts["selected_models"] / n_models
    result = (
        sel_counts
        .merge(enrich_df, on="feature", how="left")
        .sort_values(
            ["selection_frequency", "mean_importance_selected"], ascending=False
        )
    )
    # Merge cliffs_delta so plot_feature_stability can colour by effect size sign
    if cliffs_df is not None and "cliffs_delta" in cliffs_df.columns:
        result = result.merge(cliffs_df[["feature", "cliffs_delta"]], on="feature", how="left")
    return result


def plot_feature_stability(
    stab_top: pd.DataFrame,
    out_png: Path,
    *,
    title: str,
    pal_binary: Dict[str, str],
    top_k: int,
    italicize_taxa: bool = False,
) -> None:
    """
    Horizontal bar chart: feature selection frequency across CV models.
    Bar colour = Cliff's delta sign (falls back to log2FC enrichment).
    pal_binary: same convention as plot_topN_importance.
    """
    df     = stab_top.copy().sort_values("selection_frequency", ascending=True)
    labels = list(pal_binary.keys())
    N      = df.shape[0]

    has_cd = "cliffs_delta" in df.columns and df["cliffs_delta"].notna().any()
    if has_cd:
        colors = [
            pal_binary[labels[0]] if float(d) > 0 else pal_binary[labels[1]]
            if not pd.isna(d) else pal_binary.get(str(e), "grey")
            for d, e in zip(df["cliffs_delta"], df["enrichment"])
        ]
    else:
        colors = df["enrichment"].map(pal_binary).fillna("grey").tolist()

    FS_LABEL = 13
    FS_TICK  = 12
    FS_TITLE = 14
    FS_LEG   = 11

    fig, ax = plt.subplots(figsize=(10, max(7, 0.32 * N + 2)))
    ax.barh(df["feature"].astype(str), df["selection_frequency"],
            color=colors, edgecolor="white", linewidth=0.4, height=0.72)
    if italicize_taxa:
        for tick in ax.get_yticklabels():
            tick.set_fontstyle("italic")
            tick.set_fontsize(FS_TICK)
    else:
        ax.tick_params(axis="y", labelsize=FS_TICK)
    ax.tick_params(axis="x", labelsize=FS_TICK)
    ax.set_xlabel(
        f"Selection frequency (Top-{top_k} per model; fraction of CV models)",
        fontsize=FS_LABEL,
    )
    ax.set_title(title, fontsize=FS_TITLE, fontweight="bold", pad=8)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    ax.legend(
        handles=[
            Patch(facecolor=pal_binary[labels[0]],
                  label=f"Enriched in {labels[0]}"),
            Patch(facecolor=pal_binary[labels[1]],
                  label=f"Enriched in {labels[1]}"),
        ],
        fontsize=FS_LEG, loc="lower right", framealpha=0.85,
    )
    fig.tight_layout()
    save_png_pdf(fig, out_png, dpi=200)
    plt.close(fig)


# ============================================================
# Core: repeated CV with fold-safe filtering / scaling
# ============================================================

@dataclass
class CVConfig:
    kfold: int = 5
    repeats: int = 10
    n_estimators: int = 500
    random_state: int = 42

    pr_boot: int = 1000
    pr_grid_n: int = 200

    pseudocount_method: str = "half_min_nonzero"
    scale: bool = False          # usually False for RF

    stability_topk: int = 50
    stability_plot_topn: int = 50


def run_repeated_cv_oof(
    X_raw: pd.DataFrame,
    y: pd.Series,
    *,
    filter_params: FilterParams,
    cv: CVConfig,
    enrich_pos_label: str = "CRC",
    enrich_neg_label: str = "HC",
) -> Dict:
    """
    Repeated stratified K-fold OOF CV.
    Filter + scaler are fit on the train split only (no leakage).

    Parameters
    ----------
    enrich_pos_label, enrich_neg_label
        Labels for the enrichment column in feature importance tables.
        Defaults to "CRC" / "HC".
        For within-age runs pass e.g. "eoCRC" / "loCRC".

    Returns
    -------
    Dict with keys:
        predictions_per_model, oof_predictions, metrics_per_fold,
        feature_importance_per_model, feature_importance_mean,
        feature_stability_all, feature_stability_top, summary
    """
    pseudo_full   = compute_pseudocount(X_raw, method=cv.pseudocount_method)
    enrich_df_full = enrichment_direction_log2(
        X_raw, y, pseudo_full,
        pos_label=enrich_pos_label,
        neg_label=enrich_neg_label,
    )

    pred_rows, fi_rows, fold_rows = [], [], []
    model_id = 0

    for r in range(cv.repeats):
        skf = StratifiedKFold(
            n_splits=cv.kfold, shuffle=True,
            random_state=cv.random_state + r,
        )
        for fold, (tr_idx, te_idx) in enumerate(skf.split(X_raw, y)):
            model_id += 1
            Xtr0 = X_raw.iloc[tr_idx]
            Xte0 = X_raw.iloc[te_idx]
            ytr  = y.iloc[tr_idx]
            yte  = y.iloc[te_idx]

            kept = filter_fit(Xtr0, filter_params)
            Xtr  = filter_apply(Xtr0, kept)
            Xte  = filter_apply(Xte0, kept)

            if Xtr.shape[1] == 0:
                continue

            if cv.scale:
                scaler = StandardScaler()
                Xtr = pd.DataFrame(
                    scaler.fit_transform(Xtr),
                    index=Xtr.index, columns=Xtr.columns,
                )
                Xte = pd.DataFrame(
                    scaler.transform(Xte),
                    index=Xte.index, columns=Xte.columns,
                )

            clf = RandomForestClassifier(
                n_estimators=cv.n_estimators,
                random_state=cv.random_state,
                n_jobs=-1,
                class_weight="balanced",
            )
            clf.fit(Xtr, ytr)
            prob = clf.predict_proba(Xte)[:, 1]

            auprc_val = float(average_precision_score(yte, prob))

            fold_rows.append({
                "model_id": model_id, "repeat": r, "fold": fold,
                "n_train": int(len(tr_idx)), "n_test": int(len(te_idx)),
                "n_features_train": int(Xtr.shape[1]),
                "auprc": float(auprc_val),
            })
            for sid, yt, ys in zip(Xte.index, yte.values, prob):
                pred_rows.append({
                    "model_id": model_id, "repeat": r, "fold": fold,
                    "sample_id": str(sid), "y_true": int(yt), "y_score": float(ys),
                })
            for feat, val in zip(Xtr.columns, clf.feature_importances_):
                fi_rows.append({
                    "model_id": model_id, "repeat": r, "fold": fold,
                    "feature": str(feat), "importance": float(val),
                })

    preds_df = pd.DataFrame(pred_rows)
    fi_df    = pd.DataFrame(fi_rows)
    fold_df  = pd.DataFrame(fold_rows)

    if preds_df.empty:
        raise ValueError(
            "No predictions produced. Check filtering params — "
            "possibly too strict for this dataset."
        )

    oof = (
        preds_df
        .groupby("sample_id", as_index=False)
        .agg(y_true=("y_true", "first"), y_score=("y_score", "mean"))
    )
    y_true_oof  = oof["y_true"].to_numpy()
    y_score_oof = oof["y_score"].to_numpy()

    _, _, _, _, auprc_hat, auprc_lo, auprc_hi, pr_used = pr_curve_with_ci(
        y_true_oof, y_score_oof,
        n_boot=cv.pr_boot, seed=cv.random_state, n_grid=cv.pr_grid_n,
    )

    # Cliff's delta on full dataset (not fold-split — characterises overall effect size)
    cliffs_df = cliffs_delta_vectorized(X_raw, y)
    fi_mean = (
        fi_df.groupby("feature", as_index=False)["importance"]
        .mean()
        .merge(enrich_df_full, on="feature", how="left")
        .merge(cliffs_df,      on="feature", how="left")
        .sort_values("importance", ascending=False)
    )
    stab_all = compute_feature_stability(
        fi_df, enrich_df_full, top_k=cv.stability_topk, cliffs_df=cliffs_df
    )
    stab_top = stab_all.head(cv.stability_plot_topn).copy()

    summary = {
        "kfold": cv.kfold, "repeats": cv.repeats,
        "n_models_used":  int(fold_df.shape[0]),
        "n_samples":      int(X_raw.shape[0]),
        "scale":          bool(cv.scale),
        "pseudocount_method": cv.pseudocount_method,
        "pseudocount_value":  float(pseudo_full),
        "filter_prevalence_floor": float(filter_params.prevalence_floor),
        "filter_abundance_floor":  float(filter_params.abundance_floor),
        "filter_min_var":          filter_params.min_var,
        "filter_max_features":     filter_params.max_features,
        "oof_auprc":          float(auprc_hat),
        "oof_auprc_ci_2p5":   float(auprc_lo),
        "oof_auprc_ci_97p5":  float(auprc_hi),
        "oof_pr_boot_used":   int(pr_used),
    }

    return {
        "predictions_per_model":        preds_df,
        "oof_predictions":              oof,
        "metrics_per_fold":             fold_df,
        "feature_importance_per_model": fi_df,
        "feature_importance_mean":      fi_mean,
        "feature_stability_all":        stab_all,
        "feature_stability_top":        stab_top,
        "summary":                      summary,
    }
