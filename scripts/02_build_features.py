#!/usr/bin/env python3
"""
02_build_features.py  -  Stage 3: merge VEP annotation onto the labelled ClinVar table.

Usage (from the project root):
    python scripts/02_build_features.py \
        --labels data/processed/clinvar_labelled_missense.csv \
        --vep    data/processed/clinvar_vep.tsv \
        --out    data/processed/clinvar_features.csv \
        --report results/reports/feature_report.md

What it does
    1. Reads the VEP --tab output (skips '##' header lines).
    2. Joins it to the labels. VEP echoes the VCF ID column (= ClinVar Variation ID)
       as 'Uploaded_variation'; if that fails it falls back to chrom:pos:alt.
    3. Keeps only rows where the picked transcript consequence includes missense_variant.
    4. Builds features. Missing values stay missing (never turned into zero).
    5. Writes an explicit feature-column list (feature_columns.json) so modelling code
       never has to guess which columns are safe to use.

Outputs
    clinvar_features.csv      one row per variant: provenance + features + label
    feature_columns.json      numeric / categorical / provenance / group / target lists
    feature_report.md         funnel, missingness overall and by label
"""
import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

# Kyte-Doolittle hydropathy and residue volume (A^3, Zamyatnin)
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5,
          L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
VOL = dict(G=60.1, A=88.6, S=89.0, C=108.5, D=111.1, P=112.7, N=114.1, T=116.1, E=138.4,
           V=140.0, Q=143.8, H=153.2, M=162.9, I=166.7, L=166.7, K=168.6, R=173.4,
           F=189.9, Y=193.6, W=227.8)

NUMERIC = ["sift_score", "polyphen_score", "af_gnomad_exomes", "af_gnomad_genomes",
           "af_gnomad_max", "af_missing", "blosum62", "hydrophobicity_delta", "volume_delta"]
CATEGORICAL = ["consequence", "impact", "sift_label", "polyphen_label", "ref_aa", "alt_aa"]


def load_vep(path):
    skip = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                skip += 1
            else:
                break
    df = pd.read_csv(path, sep="\t", skiprows=skip, na_values=["-"], low_memory=False)
    return df.rename(columns={"#Uploaded_variation": "Uploaded_variation"})


def split_score(series):
    """'deleterious(0.01)' -> ('deleterious', 0.01). Missing stays missing."""
    ex = series.astype("string").str.extract(r"^([A-Za-z_]+)\(([0-9.eE+-]+)\)")
    return ex[0], pd.to_numeric(ex[1], errors="coerce")


def first_present(df, names):
    for n in names:
        if n in df.columns:
            return n
    return None


def blosum_func():
    try:
        from Bio.Align import substitution_matrices
        mat = substitution_matrices.load("BLOSUM62")

        def f(r, a):
            try:
                return float(mat[r][a])
            except Exception:
                return np.nan
        return f
    except Exception:
        print("NOTE: Biopython not available, blosum62 will be empty")
        return lambda r, a: np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", required=True)
    ap.add_argument("--vep", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    args = ap.parse_args()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    Path(args.report).parent.mkdir(parents=True, exist_ok=True)

    labels = pd.read_csv(args.labels, dtype={"chrom": str, "variation_id": str})
    vep = load_vep(args.vep)
    print("VEP columns found:", list(vep.columns))
    funnel = {"labelled_variants": len(labels), "vep_rows": len(vep)}

    # ---- one VEP row per variant ----
    vep["Uploaded_variation"] = vep["Uploaded_variation"].astype(str)
    funnel["vep_duplicate_rows_removed"] = int(vep.duplicated("Uploaded_variation").sum())
    vep = vep.drop_duplicates("Uploaded_variation", keep="first")

    # ---- join ----
    coverage = labels["variation_id"].isin(vep["Uploaded_variation"]).mean()
    if coverage >= 0.5:
        merged = labels.merge(vep, left_on="variation_id", right_on="Uploaded_variation",
                              how="left", indicator=True)
        join_method = "variation_id = Uploaded_variation"
    else:
        print(f"WARNING: only {coverage:.1%} matched on ID, falling back to chrom:pos:alt")
        vep["_k"] = vep["Location"].str.replace("chr", "", regex=False).str.split("-").str[0] \
            + ":" + vep["Allele"].astype(str)
        labels["_k"] = labels["chrom"] + ":" + labels["pos"].astype(str) + ":" + labels["alt"]
        merged = labels.merge(vep, on="_k", how="left", indicator=True)
        join_method = "chrom:pos:alt"
    funnel["join_method"] = join_method
    funnel["no_vep_annotation"] = int((merged["_merge"] == "left_only").sum())
    merged = merged[merged["_merge"] == "both"].copy()

    # ---- keep missense in the picked transcript ----
    is_missense = merged["Consequence"].astype("string").str.contains("missense_variant", na=False)
    funnel["picked_consequence_not_missense"] = int((~is_missense).sum())
    dropped_conseq = merged.loc[~is_missense, "Consequence"].value_counts().head(10).to_dict()
    merged = merged[is_missense].copy()
    funnel["final_variants"] = len(merged)

    # ---- features ----
    f = pd.DataFrame(index=merged.index)
    f["consequence"] = merged["Consequence"]
    f["impact"] = merged["IMPACT"] if "IMPACT" in merged else np.nan
    f["sift_label"], f["sift_score"] = split_score(merged.get("SIFT", pd.Series(index=merged.index, dtype="string")))
    f["polyphen_label"], f["polyphen_score"] = split_score(merged.get("PolyPhen", pd.Series(index=merged.index, dtype="string")))

    ce = first_present(merged, ["gnomADe_AF", "gnomAD_AF"])
    cg = first_present(merged, ["gnomADg_AF"])
    if ce is None or cg is None:
        print(f"WARNING: gnomAD columns missing (exomes={ce}, genomes={cg}); affected feature will be empty")
    f["af_gnomad_exomes"] = pd.to_numeric(merged[ce], errors="coerce") if ce else np.nan
    f["af_gnomad_genomes"] = pd.to_numeric(merged[cg], errors="coerce") if cg else np.nan
    # max of the two where either exists; stays missing only if absent from both
    f["af_gnomad_max"] = f[["af_gnomad_exomes", "af_gnomad_genomes"]].max(axis=1, skipna=True)
    f["af_missing"] = f["af_gnomad_max"].isna().astype(int)   # "not seen in gnomAD" is NOT zero

    aa = merged["Amino_acids"].astype("string").str.split("/", expand=True) \
        if "Amino_acids" in merged else pd.DataFrame(index=merged.index)
    if aa.shape[1] >= 2:
        f["ref_aa"], f["alt_aa"] = aa[0], aa[1]
    else:
        f["ref_aa"], f["alt_aa"] = pd.NA, pd.NA
    # keep only the 20 standard amino acids on both sides (drops '-', '*', 'X', etc.)
    valid = f["ref_aa"].isin(list(KD)) & f["alt_aa"].isin(list(KD))
    f.loc[~valid, ["ref_aa", "alt_aa"]] = pd.NA

    bl = blosum_func()
    f["blosum62"] = [bl(r, a) if pd.notna(r) else np.nan for r, a in zip(f["ref_aa"], f["alt_aa"])]
    f["hydrophobicity_delta"] = f["alt_aa"].map(KD) - f["ref_aa"].map(KD)
    f["volume_delta"] = f["alt_aa"].map(VOL) - f["ref_aa"].map(VOL)

    # ---- provenance kept separate from features ----
    prov_cols = ["variant_key", "chrom", "pos", "ref", "alt", "variation_id", "allele_id",
                 "gene_symbol", "n_genes", "clnsig", "clnrevstat", "review_stars",
                 "conditions", "clinvar_file_date"]
    prov = merged[prov_cols].copy()
    for src, dst in [("Feature", "vep_transcript"), ("SYMBOL", "vep_symbol"),
                     ("CANONICAL", "vep_canonical"), ("MANE_SELECT", "vep_mane_select")]:
        prov[dst] = merged[src] if src in merged else np.nan
    gene_mismatch = float((prov["gene_symbol"] != prov["vep_symbol"]).mean()) if "SYMBOL" in merged else np.nan

    result = pd.concat([prov, f[CATEGORICAL + NUMERIC], merged[["label"]]], axis=1)
    result.to_csv(out, index=False)

    spec = {"numeric": NUMERIC, "categorical": CATEGORICAL, "group": "gene_symbol",
            "target": "label", "provenance_never_features": list(prov.columns)}
    (out.parent / "feature_columns.json").write_text(json.dumps(spec, indent=2))

    # ---- report ----
    with open(args.report, "w") as rep:
        rep.write("# Feature table report\n\n## Funnel\n\n| Step | Value |\n|---|---|\n")
        for k, v in funnel.items():
            rep.write(f"| {k} | {v:,} |\n" if isinstance(v, int) else f"| {k} | {v} |\n")
        if dropped_conseq:
            rep.write("\nPicked consequences dropped (not missense):\n\n")
            for k, v in dropped_conseq.items():
                rep.write(f"- {k}: {v:,}\n")
        n1, n0 = int((result.label == 1).sum()), int((result.label == 0).sum())
        rep.write(f"\n## Final dataset\n\n- Pathogenic (1): {n1:,}\n- Benign (0): {n0:,}\n")
        rep.write(f"- Distinct genes (ClinVar gene_symbol): {result['gene_symbol'].nunique():,}\n")
        rep.write(f"- ClinVar vs VEP gene symbol disagreement: {gene_mismatch:.1%}\n")
        rep.write("\n## Missingness (% missing)\n\n| Feature | All | Benign (0) | Pathogenic (1) |\n|---|---|---|---|\n")
        for c in NUMERIC + CATEGORICAL:
            m = result[c].isna()
            rep.write(f"| {c} | {m.mean():.1%} | {m[result.label == 0].mean():.1%} | "
                      f"{m[result.label == 1].mean():.1%} |\n")
        rep.write("\nNote: af_missing is a 0/1 flag, so its missingness is always 0%; "
                  "see af_gnomad_max for how often a variant is absent from gnomAD.\n")
        rep.write("\nLarge gaps between the Benign and Pathogenic columns mean missingness itself "
                  "carries label information; investigate before modelling.\n")

    print(f"Wrote {out} ({len(result):,} rows)")
    print(f"Wrote {out.parent / 'feature_columns.json'}\nWrote {args.report}")
    for k, v in funnel.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
