#!/usr/bin/env python3
# Selects a top-N feature threshold for visualization based on overlap
# and cumulative importance across Japan and China models.
# This is a diagnostic script — does not affect model training.

from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

CONFIG = {
    "pair": "eocrc_vs_yhc",
    "japan_dir": "results/ml/withinpair/japan/matched/metaG/eocrc_vs_yhc",
    "china_dir": "results/ml/withinpair/china/unmatched/metaG/eocrc_vs_yhc",
    "out_dir": "results/ml/topN_justification/eocrc_vs_yhc",
}

def load_csv(path):
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Missing file: {p}")
    return pd.read_csv(p)

def prepare_fi(df):
    required = {"feature", "importance"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"feature_importance_mean.csv missing columns: {missing}")
    out = df.copy().sort_values("importance", ascending=False).reset_index(drop=True)
    if "cliffs_delta" not in out.columns:
        out["cliffs_delta"] = np.nan
    return out

def prepare_stability(path):
    p = Path(path)
    if not p.exists():
        return None
    df = pd.read_csv(p)
    if {"feature", "selection_frequency"}.issubset(df.columns):
        return df[["feature", "selection_frequency"]].copy()
    return None

def mean_stability(top_df, stab_df):
    if stab_df is None:
        return np.nan
    x = top_df.merge(stab_df, on="feature", how="left")
    return x["selection_frequency"].mean()

def compute_stats(jp_fi, cn_fi, jp_stab, cn_stab, n):
    jp_top = jp_fi.head(n).copy()
    cn_top = cn_fi.head(n).copy()

    jp_set = set(jp_top["feature"])
    cn_set = set(cn_top["feature"])
    overlap = jp_set & cn_set
    union = jp_set | cn_set

    jaccard = len(overlap) / len(union) if union else np.nan

    jp_cum = jp_top["importance"].sum() / jp_fi["importance"].sum()
    cn_cum = cn_top["importance"].sum() / cn_fi["importance"].sum()

    # concordance among shared features
    shared = sorted(overlap)
    concordant = 0
    evaluable = 0
    jp_cd = jp_top.set_index("feature")["cliffs_delta"].to_dict()
    cn_cd = cn_top.set_index("feature")["cliffs_delta"].to_dict()

    for feat in shared:
        a = jp_cd.get(feat, np.nan)
        b = cn_cd.get(feat, np.nan)
        if pd.notna(a) and pd.notna(b):
            evaluable += 1
            if np.sign(a) == np.sign(b):
                concordant += 1
    concordance = concordant / evaluable if evaluable > 0 else np.nan

    return {
        "N": n,
        "overlap": len(overlap),
        "jaccard": jaccard,
        "shared_direction_concordance": concordance,
        "jp_cum": jp_cum,
        "cn_cum": cn_cum,
        "jp_mean_selection_frequency": mean_stability(jp_top, jp_stab),
        "cn_mean_selection_frequency": mean_stability(cn_top, cn_stab),
    }

def choose_best(df):
    max_j = df["jaccard"].max()
    max_o = df["overlap"].max()

    good = df[
        (df["jaccard"] >= 0.95 * max_j) &
        (df["overlap"] >= 0.95 * max_o) &
        (df["jp_cum"] >= 0.90) &
        (df["cn_cum"] >= 0.90)
    ]
    if len(good) > 0:
        return int(good.sort_values("N").iloc[0]["N"])

    df2 = df.copy()
    df2["score"] = (
        df2["jaccard"].rank(pct=True) +
        df2["overlap"].rank(pct=True) +
        df2["jp_cum"].rank(pct=True) +
        df2["cn_cum"].rank(pct=True)
    )
    return int(df2.sort_values(["score", "N"], ascending=[False, True]).iloc[0]["N"])

def save_lineplot(df, y, ylabel, outpath):
    plt.figure(figsize=(6, 4))
    plt.plot(df["N"], df[y], marker="o")
    plt.xlabel("Top-N threshold")
    plt.ylabel(ylabel)
    plt.title(ylabel)
    plt.tight_layout()
    plt.savefig(outpath, dpi=200)
    plt.savefig(Path(outpath).with_suffix(".pdf"))
    plt.close()

def save_dualplot(df, outpath):
    plt.figure(figsize=(6.5, 4.5))
    plt.plot(df["N"], df["jp_cum"], marker="o", label="Japan cumulative importance")
    plt.plot(df["N"], df["cn_cum"], marker="o", label="China cumulative importance")
    plt.xlabel("Top-N threshold")
    plt.ylabel("Cumulative importance fraction")
    plt.title("Cumulative importance captured")
    plt.legend()
    plt.tight_layout()
    plt.savefig(outpath, dpi=200)
    plt.savefig(Path(outpath).with_suffix(".pdf"))
    plt.close()

def main():
    jp_dir = Path(CONFIG["japan_dir"])
    cn_dir = Path(CONFIG["china_dir"])
    out_dir = Path(CONFIG["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    print("Loading files...")
    print(f"Japan dir: {jp_dir}")
    print(f"China dir: {cn_dir}")

    jp_fi = prepare_fi(load_csv(jp_dir / "feature_importance_mean.csv"))
    cn_fi = prepare_fi(load_csv(cn_dir / "feature_importance_mean.csv"))
    jp_stab = prepare_stability(jp_dir / "feature_stability_all.csv")
    cn_stab = prepare_stability(cn_dir / "feature_stability_all.csv")

    rows = []
    for n in range(10, 101, 10):
        rows.append(compute_stats(jp_fi, cn_fi, jp_stab, cn_stab, n))

    df = pd.DataFrame(rows)
    best_n = choose_best(df)

    df.to_csv(out_dir / "summary.csv", index=False)

    save_lineplot(df, "overlap", "Shared top-N feature count", out_dir / "overlap.png")
    save_lineplot(df, "jaccard", "Jaccard similarity", out_dir / "jaccard.png")
    save_lineplot(df, "shared_direction_concordance", "Shared direction concordance", out_dir / "direction_concordance.png")
    save_lineplot(df, "jp_mean_selection_frequency", "Japan mean selection frequency", out_dir / "jp_selection_frequency.png")
    save_lineplot(df, "cn_mean_selection_frequency", "China mean selection frequency", out_dir / "cn_selection_frequency.png")
    save_dualplot(df, out_dir / "cumulative_importance.png")

    with open(out_dir / "recommended_N.txt", "w") as f:
        f.write(f"Recommended top N: {best_n}\n")
        f.write("This is a visualization threshold, not a model-fitting parameter.\n")

    print("\nDONE")
    print(df.to_string(index=False))
    print(f"\nRecommended N = {best_n}")
    print(f"Output saved to: {out_dir}")

if __name__ == "__main__":
    main()

