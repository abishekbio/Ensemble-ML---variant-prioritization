#!/usr/bin/env python3
"""
03_eda.py  -  Stage 4: exploratory analysis of the feature table.

Usage (from the project root):
    python scripts/03_eda.py \
        --features data/processed/clinvar_features.csv \
        --spec     data/processed/feature_columns.json \
        --figdir   results/figures \
        --report   results/reports/eda_report.md

Questions this answers (no model is trained here):
    1. How imbalanced are the classes?
    2. Is missingness different between benign and pathogenic? (missingness can leak labels)
    3. How do features distribute by class?
    4. How well does each feature separate the classes on its own? (univariate AUC)
    5. How much does allele frequency look like it defines the benign label?
    6. Which features are redundant (correlated)?
    7. How are labels structured by gene? (matters for gene-held-out validation)
"""
import argparse
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.metrics import average_precision_score, roc_auc_score

CLASS_NAMES = {0: "benign", 1: "pathogenic"}


def md_table(df, floatfmt="{:.3f}"):
    cols = list(df.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for _, row in df.iterrows():
        cells = []
        for v in row:
            cells.append(floatfmt.format(v) if isinstance(v, (float, np.floating)) else str(v))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def safe_auc(y, x):
    """AUC and average precision on rows where x is present; NaN if impossible."""
    m = x.notna()
    if m.sum() < 20 or y[m].nunique() < 2:
        return np.nan, np.nan
    return roc_auc_score(y[m], x[m]), average_precision_score(y[m], x[m])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--features", required=True)
    ap.add_argument("--spec", required=True)
    ap.add_argument("--figdir", required=True)
    ap.add_argument("--report", required=True)
    args = ap.parse_args()

    figdir = Path(args.figdir)
    figdir.mkdir(parents=True, exist_ok=True)
    Path(args.report).parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.features, dtype={"chrom": str})
    spec = json.load(open(args.spec))
    numeric, categorical = spec["numeric"], spec["categorical"]
    df["class"] = df["label"].map(CLASS_NAMES)
    y = df["label"]
    sns.set_theme(style="whitegrid")
    rep = ["# Exploratory analysis report\n"]

    # ---- 1. class balance ----
    n1, n0 = int((y == 1).sum()), int((y == 0).sum())
    prev = n1 / len(df)
    rep.append("## 1. Class balance\n")
    rep.append(f"- Variants: {len(df):,}\n- Pathogenic: {n1:,}\n- Benign: {n0:,}\n"
               f"- Pathogenic fraction (= PR-AUC of a no-skill model): {prev:.3f}\n")

    # ---- 2. missingness by class ----
    cols = [c for c in numeric + categorical if c != "af_missing"]
    miss = pd.DataFrame({
        "feature": cols,
        "missing_all_%": [df[c].isna().mean() * 100 for c in cols],
        "missing_benign_%": [df.loc[y == 0, c].isna().mean() * 100 for c in cols],
        "missing_pathogenic_%": [df.loc[y == 1, c].isna().mean() * 100 for c in cols],
    })
    rows = []
    for c in cols:
        a, _ = safe_auc(y, df[c].isna().astype(float))
        rows.append(a)
    miss["AUC_of_missingness"] = rows
    rep.append("\n## 2. Missingness by class\n")
    rep.append("`AUC_of_missingness` is how well the *is-missing* flag alone predicts the label "
               "(0.5 = no information). Values far from 0.5 mean missingness leaks label "
               "information.\n\n")
    rep.append(md_table(miss, "{:.2f}"))
    long = miss.melt(id_vars="feature", value_vars=["missing_benign_%", "missing_pathogenic_%"],
                     var_name="class", value_name="pct")
    long["class"] = long["class"].str.replace("missing_", "").str.replace("_%", "")
    fig, ax = plt.subplots(figsize=(9, 4.5))
    sns.barplot(data=long, x="feature", y="pct", hue="class", ax=ax)
    ax.set_ylabel("% missing")
    ax.tick_params(axis="x", rotation=60)
    fig.tight_layout()
    fig.savefig(figdir / "eda_missingness.png", dpi=150)
    plt.close(fig)

    # ---- 3. distributions by class ----
    plot_cols = [c for c in ["sift_score", "polyphen_score", "blosum62",
                             "hydrophobicity_delta", "volume_delta"] if c in df.columns]
    df["log10_af_present"] = np.log10(df["af_gnomad_max"].where(df["af_gnomad_max"] > 0))
    plot_cols.append("log10_af_present")
    ncol = 3
    nrow = int(np.ceil(len(plot_cols) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.2 * nrow))
    for ax, c in zip(np.ravel(axes), plot_cols):
        d = df[[c, "class"]].dropna()
        if len(d):
            sns.histplot(data=d, x=c, hue="class", stat="density", common_norm=False,
                         bins=40, element="step", ax=ax)
        ax.set_title(c)
    for ax in np.ravel(axes)[len(plot_cols):]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(figdir / "eda_distributions.png", dpi=150)
    plt.close(fig)
    rep.append("\n## 3. Distributions by class\n\nSee `eda_distributions.png` "
               "(log10_af_present uses only variants seen in gnomAD).\n")

    # ---- 4. univariate discrimination ----
    rows = []
    for c in numeric:
        auc, _ = safe_auc(y, df[c])
        # average precision uses the oriented score so it is comparable with the no-skill value
        apr = safe_auc(y, df[c] if (pd.isna(auc) or auc >= 0.5) else -df[c])[1]
        n = int(df[c].notna().sum())
        rows.append({"feature": c, "n_non_missing": n,
                     "AUC": auc,
                     "oriented_AUC": max(auc, 1 - auc) if pd.notna(auc) else np.nan,
                     "direction": ("higher = pathogenic" if auc > 0.5 else "lower = pathogenic")
                     if pd.notna(auc) else "n/a",
                     "avg_precision_oriented": apr})
    uni = pd.DataFrame(rows).sort_values("oriented_AUC", ascending=False)
    rep.append("\n## 4. Single-feature discrimination (rows where the feature is present)\n\n")
    rep.append(f"Oriented average precision should be compared with the no-skill value {prev:.3f}. "
               "SIFT is expected to point the other way (low score = damaging).\n\n")
    rep.append(md_table(uni))

    # ---- 5. allele frequency vs label ----
    if "af_gnomad_max" in df.columns:
        af = df["af_gnomad_max"]
        bins = pd.cut(af, [0, 1e-4, 1e-3, 1e-2, 1.0], include_lowest=True,
                      labels=["<=1e-4", "1e-4..1e-3", "1e-3..1e-2", ">1e-2"]).astype("object")
        bins[af.isna()] = "absent from gnomAD"
        order = ["absent from gnomAD", "<=1e-4", "1e-4..1e-3", "1e-3..1e-2", ">1e-2"]
        ct = pd.crosstab(pd.Series(bins, name="AF bin"), df["class"], normalize="columns") * 100
        ct = ct.reindex(order).fillna(0).reset_index()
        rep.append("\n## 5. Allele frequency by class (% of each class)\n\n")
        rep.append("ACMG/AMP benign criteria use population frequency, so a strong gap here is "
                   "partly built into the labels. Plan an ablation without allele frequency.\n\n")
        rep.append(md_table(ct, "{:.1f}"))
        ct.set_index("AF bin").plot(kind="bar", ax=plt.subplots(figsize=(7, 4))[1])
        plt.ylabel("% of class")
        plt.tight_layout()
        plt.savefig(figdir / "eda_af_bins.png", dpi=150)
        plt.close()

    # ---- 6. correlations ----
    cnum = [c for c in numeric if c != "af_missing" and df[c].notna().sum() > 20]
    corr = df[cnum].corr(method="spearman")
    fig, ax = plt.subplots(figsize=(7, 6))
    sns.heatmap(corr, annot=True, fmt=".2f", cmap="coolwarm", vmin=-1, vmax=1, ax=ax)
    fig.tight_layout()
    fig.savefig(figdir / "eda_correlation.png", dpi=150)
    plt.close(fig)
    pairs = corr.where(np.triu(np.ones(corr.shape), 1).astype(bool)).stack()
    strong = pairs[pairs.abs() >= 0.7].sort_values(key=abs, ascending=False)
    rep.append("\n## 6. Correlated features (|Spearman| >= 0.7)\n\n")
    if len(strong):
        for (a, b), v in strong.items():
            rep.append(f"- {a} vs {b}: {v:.2f}\n")
    else:
        rep.append("None above the threshold.\n")
    rep.append("\nFull matrix in `eda_correlation.png`. Correlated features share importance in "
               "tree models, so interpret importance with care.\n")

    # ---- consequence by class ----
    if "consequence" in df.columns:
        top = df["consequence"].value_counts().head(8).index
        cc = pd.crosstab(df["consequence"].where(df["consequence"].isin(top), "other"),
                         df["class"])
        cc["pathogenic_%"] = cc.get("pathogenic", 0) / cc.sum(axis=1) * 100
        rep.append("\n## Consequence by class (top 8)\n\n")
        rep.append(md_table(cc.reset_index(), "{:.1f}"))

    # ---- 7. gene structure ----
    g = df.groupby("gene_symbol")["label"].agg(n="size", frac_path="mean")
    big = g[g["n"] >= 5]
    single = big[(big["frac_path"] <= 0.05) | (big["frac_path"] >= 0.95)]
    in_single = df["gene_symbol"].isin(single.index).mean()
    top10 = g["n"].sort_values(ascending=False).head(10)
    rep.append("\n## 7. Gene structure (matters for gene-held-out validation)\n\n")
    rep.append(f"- Distinct genes: {len(g):,}\n"
               f"- Variants per gene: median {g['n'].median():.0f}, "
               f"90th percentile {g['n'].quantile(0.9):.0f}, max {g['n'].max():,}\n"
               f"- Top 10 genes hold {top10.sum() / len(df):.1%} of variants\n"
               f"- Genes with >=5 variants: {len(big):,}; of these {len(single):,} "
               f"({len(single) / max(len(big), 1):.0%}) are >=95% one class\n"
               f"- Share of all variants sitting in those one-class genes: {in_single:.1%}\n")
    rep.append("\nIf many genes are almost entirely one class, a random split lets the model "
               "memorise gene identity through correlated features, which gene-held-out "
               "splits will expose.\n")

    text = re.sub(r"(^#+ .*\n)(?!\n)", r"\1\n", "".join(rep), flags=re.M)
    Path(args.report).write_text(text)
    print(f"Wrote {args.report}")
    print(f"Figures in {figdir}: eda_missingness, eda_distributions, eda_af_bins, eda_correlation")


if __name__ == "__main__":
    main()
