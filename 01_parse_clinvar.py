#!/usr/bin/env python3
"""
01_parse_clinvar.py  -  Stage 2: build the labelled missense-SNV dataset from ClinVar.

Usage (from ~/clinical_variant_ml):
    python scripts/01_parse_clinvar.py \
        --input data/raw/clinvar.vcf.gz \
        --outdir data/processed \
        --report results/reports/clinvar_curation_report.md \
        --min-stars 1

Outputs
    data/processed/clinvar_labelled_missense.csv   labels + provenance (no features yet)
    data/processed/clinvar_labelled_missense.vcf   minimal VCF to feed into VEP
    results/reports/clinvar_curation_report.md     filtering funnel + class balance

Label policy (write the same thing in results/reports/label_policy.md):
    scope   : missense SNVs only (CLNVC = single_nucleotide_variant, MC has missense_variant)
    label 1 : Pathogenic / Likely pathogenic (only these terms in CLNSIG)
    label 0 : Benign / Likely benign          (only these terms in CLNSIG)
    dropped : VUS, conflicting, risk factor, drug response, anything mixed
    review  : review stars >= --min-stars
    dupes   : same GRCh38 chrom:pos:ref:alt -> keep one; conflicting labels -> drop
"""
import argparse
import csv
import gzip
import re
from collections import Counter
from pathlib import Path

STAR_MAP = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
    "no_assertion_criteria_provided": 0,
    "no_classification_provided": 0,
    "no_classification_for_the_single_variant": 0,
    "no_assertion_provided": 0,
}
PATH_TERMS = {"pathogenic", "likely_pathogenic"}
BEN_TERMS = {"benign", "likely_benign"}


def parse_info(info):
    out = {}
    for item in info.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
        elif item:
            out[item] = True
    return out


def label_from_clnsig(clnsig):
    """Return (label, reason). label is 1, 0 or None."""
    terms = {t.strip("_").lower() for t in re.split(r"[/|,]", clnsig) if t.strip("_")}
    if terms and terms <= PATH_TERMS:
        return 1, None
    if terms and terms <= BEN_TERMS:
        return 0, None
    low = clnsig.lower()
    if "conflicting" in low:
        return None, "conflicting"
    if "uncertain" in low:
        return None, "uncertain_significance"
    return None, "other_or_mixed_term"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--report", required=True)
    ap.add_argument("--min-stars", type=int, default=1)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    Path(args.report).parent.mkdir(parents=True, exist_ok=True)

    funnel = Counter()
    unknown_status = Counter()
    star_by_label = Counter()  # (stars, label) before star filter
    file_date = "unknown"
    kept = {}        # variant_key -> row
    conflicted = set()

    with gzip.open(args.input, "rt") as fh:
        for line in fh:
            if line.startswith("##fileDate"):
                file_date = line.strip().split("=", 1)[1]
            if line.startswith("#"):
                continue
            funnel["1_total_records"] += 1
            if funnel["1_total_records"] % 250000 == 0:
                print(f"  ...{funnel['1_total_records']:,} records read", flush=True)
            chrom, pos, vid, ref, alt, _q, _f, info_str = line.rstrip("\n").split("\t")[:8]
            info = parse_info(info_str)

            # scope: SNV
            if info.get("CLNVC") != "single_nucleotide_variant" or len(ref) != 1 or len(alt) != 1:
                funnel["drop_not_snv"] += 1
                continue
            # scope: missense
            if "missense_variant" not in info.get("MC", ""):
                funnel["drop_not_missense"] += 1
                continue
            funnel["2_missense_snvs"] += 1

            # label
            label, reason = label_from_clnsig(info.get("CLNSIG", ""))
            if label is None:
                funnel[f"drop_{reason}"] += 1
                continue
            funnel["3_clean_pathogenic_or_benign"] += 1

            # review status
            revstat = info.get("CLNREVSTAT", "")
            if revstat not in STAR_MAP:
                unknown_status[revstat] += 1
            stars = STAR_MAP.get(revstat, 0)
            star_by_label[(stars, label)] += 1
            if stars < args.min_stars:
                funnel["drop_below_min_stars"] += 1
                continue
            funnel["4_pass_review_filter"] += 1

            # gene
            genes = [g.split(":")[0] for g in info.get("GENEINFO", "").split("|") if g]
            key = f"GRCh38:{chrom}:{pos}:{ref}:{alt}"
            row = {
                "variant_key": key, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                "variation_id": vid, "allele_id": info.get("ALLELEID", ""),
                "gene_symbol": genes[0] if genes else "", "n_genes": len(genes),
                "clnsig": info.get("CLNSIG", ""), "clnrevstat": revstat,
                "review_stars": stars, "label": label,
                "molecular_consequence": info.get("MC", ""),
                "conditions": info.get("CLNDN", ""),
                "clinvar_file_date": file_date,
            }

            # duplicates / conflicts
            if key in conflicted:
                funnel["drop_duplicate_conflicting_label"] += 1
            elif key in kept:
                if kept[key]["label"] == label:
                    funnel["drop_duplicate_same_label"] += 1
                else:
                    del kept[key]
                    conflicted.add(key)
                    funnel["drop_duplicate_conflicting_label"] += 2
            else:
                kept[key] = row

    rows = list(kept.values())
    funnel["5_final_dataset"] = len(rows)

    # ---- write CSV ----
    csv_path = outdir / "clinvar_labelled_missense.csv"
    cols = list(rows[0].keys()) if rows else []
    with open(csv_path, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    # ---- write minimal VCF for VEP ----
    vcf_path = outdir / "clinvar_labelled_missense.vcf"
    with open(vcf_path, "w") as out:
        out.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in rows:
            out.write(f"{r['chrom']}\t{r['pos']}\t{r['variation_id']}\t{r['ref']}\t{r['alt']}\t.\t.\t.\n")

    # ---- report ----
    n1 = sum(1 for r in rows if r["label"] == 1)
    n0 = len(rows) - n1
    genes = Counter(r["gene_symbol"] for r in rows)
    with open(args.report, "w") as rep:
        rep.write("# ClinVar curation report\n\n")
        rep.write(f"- Input: `{args.input}`\n- ClinVar fileDate: {file_date}\n")
        rep.write(f"- Minimum review stars: {args.min_stars}\n\n## Filtering funnel\n\n")
        rep.write("| Step | Records |\n|---|---|\n")
        for k in sorted(funnel):
            rep.write(f"| {k} | {funnel[k]:,} |\n")
        rep.write("\n## Review stars x label (before the star filter)\n\n")
        rep.write("Use this table to choose --min-stars.\n\n| Stars | Benign (0) | Pathogenic (1) |\n|---|---|---|\n")
        for s in range(5):
            rep.write(f"| {s} | {star_by_label[(s, 0)]:,} | {star_by_label[(s, 1)]:,} |\n")
        rep.write(f"\n## Final class balance\n\n- Pathogenic (1): {n1:,}\n- Benign (0): {n0:,}\n")
        if rows:
            rep.write(f"- Pathogenic fraction: {n1 / len(rows):.3f}\n")
        rep.write(f"- Distinct genes: {len(genes):,}\n- Variants with >1 gene in GENEINFO: "
                  f"{sum(1 for r in rows if r['n_genes'] > 1):,}\n\n### Top 10 genes\n\n")
        for g, c in genes.most_common(10):
            rep.write(f"- {g or '(none)'}: {c:,}\n")
        if unknown_status:
            rep.write("\n## Unrecognised CLNREVSTAT values (treated as 0 stars)\n\n")
            for k, c in unknown_status.items():
                rep.write(f"- `{k}`: {c:,}\n")

    print(f"Wrote {csv_path} ({len(rows):,} variants: {n1:,} pathogenic, {n0:,} benign)")
    print(f"Wrote {vcf_path}\nWrote {args.report}")
    if unknown_status:
        print("WARNING: unrecognised CLNREVSTAT values, see report")


if __name__ == "__main__":
    main()
