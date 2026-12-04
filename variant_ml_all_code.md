# Clinical Variant ML Project: All Code Used So Far

Project root used throughout: `~/Bioinformatics/Projects/variant_ml`
VEP executable: `/home/wellgenome/ensembl-vep/vep`   VEP cache: `/home/wellgenome/.vep`

---

## 1. Project setup

### 1.1 Create folders
```bash
cd ~/Bioinformatics/Projects/variant_ml
mkdir -p data/raw data/processed data/external
mkdir -p notebooks scripts models
mkdir -p results/figures results/reports logs docs
```

### 1.2 Create the Conda environment
```bash
conda create -n variant_ml python=3.11 -y
conda activate variant_ml
pip install pandas numpy scipy matplotlib seaborn
pip install scikit-learn xgboost imbalanced-learn
pip install shap joblib jupyterlab cyvcf2 biopython
```

### 1.3 Verify the environment and record details
```bash
python --version
python -c "import pandas, sklearn, xgboost, shap; print('Environment ready')"
free -h
pip freeze > requirements.txt
```

### 1.4 Initialise Git
```bash
git init
printf "data/\n*.vcf\n*.vcf.gz\n*.tbi\nmodels/\nlogs/\n" > .gitignore
```

---

## 2. Download and inspect ClinVar (GRCh38)

### 2.1 Download
```bash
cd data/raw
wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi
date > clinvar_download_date.txt
cd ../..
```

### 2.2 Inspect the INFO fields used for filtering
```bash
zcat data/raw/clinvar.vcf.gz | grep "^##INFO" | grep -E "CLNSIG|CLNREVSTAT|MC|GENEINFO|CLNVC"
zcat data/raw/clinvar.vcf.gz | grep -v "^#" | head -n 3
```

---

## 3. Label curation script (Stage 2)

Save as `scripts/01_parse_clinvar.py`. Uses only the Python standard library.

```python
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
```

### 3.1 Run it (from the project root)
```bash
cd ~/Bioinformatics/Projects/variant_ml
conda activate variant_ml

python scripts/01_parse_clinvar.py \
    --input data/clinvar.vcf.gz \
    --outdir data/processed \
    --report results/reports/clinvar_curation_report.md \
    --min-stars 1
```
Adjust `--input` to wherever your ClinVar file is (`data/raw/clinvar.vcf.gz` if you followed section 2.1).

### 3.2 Read the report
```bash
cat results/reports/clinvar_curation_report.md
```

### 3.3 Check which CLNSIG values were dropped as "other or mixed"
```bash
zcat data/clinvar.vcf.gz | grep -v '^#' | grep -o 'CLNSIG=[^;]*' | sort | uniq -c | sort -rn | head -30
```

---

## 4. Loading the dataset in Python

Always read `chrom` as a string (values include X and Y). Build model inputs from an explicit list of feature columns, never by dropping only `label`.

```python
import pandas as pd

df = pd.read_csv("data/processed/clinvar_labelled_missense.csv", dtype={"chrom": str})

# Robustness subset: 2 or more review stars (69,444 variants)
high_conf = df[df.review_stars >= 2]

# Columns that must NEVER be model inputs (label or provenance)
NEVER_FEATURES = ["clnsig", "clnrevstat", "review_stars", "conditions",
                  "variation_id", "allele_id", "clinvar_file_date", "variant_key"]
```

---

## 5. VEP annotation (Stage 3)

### 5.1 Find VEP and its cache
```bash
find ~ -maxdepth 5 -type f -name vep 2>/dev/null
find ~ -maxdepth 6 -type d -name homo_sapiens 2>/dev/null
```

### 5.2 Check version, cache, supported flags and resources
```bash
cd ~/Bioinformatics/Projects/variant_ml
/home/wellgenome/ensembl-vep/vep --help | head -n 8
ls /home/wellgenome/.vep/homo_sapiens
/home/wellgenome/ensembl-vep/vep --help | grep -oE -- "--(af_gnomad[a-z]*|mane[a-z_]*|pick|canonical)" | sort -u
free -h; nproc; df -h . | tail -n 1
```

### 5.3 Install the GRCh38 cache (only if the listing above has no `_GRCh38` folder)
```bash
/home/wellgenome/ensembl-vep/INSTALL.pl -a cf -s homo_sapiens -y GRCh38 -c /home/wellgenome/.vep
```

### 5.4 Test run on 1,000 variants
```bash
mkdir -p logs results/reports
head -n 1002 data/processed/clinvar_labelled_missense.vcf > data/processed/test_1000.vcf

time /home/wellgenome/ensembl-vep/vep \
  -i data/processed/test_1000.vcf \
  -o data/processed/test_1000_vep.tsv --tab --force_overwrite \
  --offline --cache --dir_cache /home/wellgenome/.vep \
  --species homo_sapiens --assembly GRCh38 \
  --fork 4 --symbol --canonical --mane \
  --sift b --polyphen b \
  --af_gnomade --af_gnomadg \
  --pick \
  --stats_file results/reports/vep_test_summary.html \
  2>&1 | tee logs/vep_test.log
```
If VEP reports an unknown option, remove only the flag it names (most likely `--mane`, `--af_gnomade` or `--af_gnomadg`) and run again. Lower `--fork` to 2 if RAM is tight.

### 5.5 Sanity-check the test output
```bash
grep -v '^##' data/processed/test_1000_vep.tsv | head -n 3 | cut -f1-12
grep -vc '^#' data/processed/test_1000_vep.tsv                      # expect about 1000
grep '^#Uploaded' data/processed/test_1000_vep.tsv | tr '\t' '\n'    # column names
grep -c WARNING logs/vep_test.log
```

### 5.6 Full run in tmux (211,010 variants)
```bash
tmux new -s vep
```
Inside tmux, use the same flags that worked in the test:
```bash
cd ~/Bioinformatics/Projects/variant_ml
time /home/wellgenome/ensembl-vep/vep \
  -i data/processed/clinvar_labelled_missense.vcf \
  -o data/processed/clinvar_vep.tsv --tab --force_overwrite \
  --offline --cache --dir_cache /home/wellgenome/.vep \
  --species homo_sapiens --assembly GRCh38 \
  --fork 4 --symbol --canonical --mane \
  --sift b --polyphen b \
  --af_gnomade --af_gnomadg \
  --pick \
  --stats_file results/reports/vep_summary.html \
  2>&1 | tee logs/vep_full.log
```
Detach with `Ctrl+B` then `D`; reattach with `tmux attach -t vep`; check progress from another terminal with `tail -n 5 logs/vep_full.log`.

---

## 6. GitHub upload

```bash
cd ~/Bioinformatics/Projects/variant_ml
unzip ~/Downloads/variant_ml_repo.zip -d /tmp/
cp -r /tmp/variant_ml_repo/. .
git init
git add README.md .gitignore docs scripts results
git status        # confirm no data/ files are listed
git commit -m "Stage 1-2: ClinVar missense curation pipeline and label policy"
git branch -M main
git remote add origin https://github.com/<your-username>/<repo-name>.git
git push -u origin main
```

---

## Status

| Section | Status |
|---|---|
| 1 Setup, 2 ClinVar download, 3 curation script, 4 loading | Done and run on the real data |
| 5.1 to 5.4 VEP location, checks and test run | VEP confirmed working |
| 5.5 sanity check, 5.6 full run | Next |
