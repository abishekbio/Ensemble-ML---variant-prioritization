#!/usr/bin/env python3
"""Stream ClinVar GRCh38 VCF and curate high-review missense SNVs.

Output is a labelled candidate set, not an ML feature matrix.
Uses Python standard library and SQLite to limit RAM usage.
"""
import csv
import gzip
import sqlite3
from collections import Counter
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
VCF_FILE = PROJECT / "data" / "clinvar.vcf.gz"
OUT_DIR = PROJECT / "data" / "processed"
DB = OUT_DIR / "clinvar_candidates.sqlite"
OUT_CSV = OUT_DIR / "clinvar_missense_training.csv"

PATHOGENIC = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
BENIGN = {"Benign", "Likely_benign", "Benign/Likely_benign"}
REVIEW = {
    "practice_guideline",
    "reviewed_by_expert_panel",
    "criteria_provided,_multiple_submitters,_no_conflicts",
}
MISSENSE = "SO:0001583|missense_variant"
BASES = {"A", "C", "G", "T"}


def parse_info(text):
    result = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
    return result


def main():
    if not VCF_FILE.exists():
        raise FileNotFoundError(f"Place GRCh38 ClinVar VCF at {VCF_FILE}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if DB.exists():
        DB.unlink()

    conn = sqlite3.connect(DB)
    conn.execute("""CREATE TABLE variants (
        chrom TEXT, pos INTEGER, ref TEXT, alt TEXT, allele_id TEXT,
        gene TEXT, clnsig TEXT, review_status TEXT, label INTEGER,
        PRIMARY KEY (chrom, pos, ref, alt))""")

    stats = Counter()
    print(f"Reading {VCF_FILE}")
    with gzip.open(VCF_FILE, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            stats["total_records"] += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                stats["invalid_records"] += 1
                continue
            chrom, pos, _vid, ref, alt = fields[:5]
            info = parse_info(fields[7])

            if len(ref) != 1 or len(alt) != 1:
                stats["not_single_base"] += 1
                continue
            if ref not in BASES or alt not in BASES:
                stats["invalid_alleles"] += 1
                continue
            if ref == alt:
                stats["same_allele"] += 1
                continue
            if info.get("CLNVC") != "single_nucleotide_variant":
                stats["not_snv"] += 1
                continue
            if MISSENSE not in info.get("MC", "").split(","):
                stats["not_missense"] += 1
                continue
            stats["missense_snv"] += 1

            sig = info.get("CLNSIG", "")
            if sig in PATHOGENIC:
                label = 1
            elif sig in BENIGN:
                label = 0
            else:
                stats["excluded_clinical_label"] += 1
                continue
            review = info.get("CLNREVSTAT", "")
            if review not in REVIEW:
                stats["excluded_review_status"] += 1
                continue

            gene_info = info.get("GENEINFO", "")
            gene = gene_info.split("|")[0].split(":")[0] if gene_info else "Unknown"
            conn.execute("""INSERT INTO variants VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
                ON CONFLICT(chrom, pos, ref, alt) DO UPDATE SET
                label = CASE WHEN variants.label = excluded.label
                THEN variants.label ELSE -1 END""",
                (chrom, int(pos), ref, alt, info.get("ALLELEID", ""),
                 gene, sig, review, label))
            stats["eligible_records"] += 1
            if stats["eligible_records"] % 5000 == 0:
                conn.commit()
                print(f"Eligible records processed: {stats['eligible_records']:,}")

    conn.commit()
    with OUT_CSV.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["CHROM", "POS", "REF", "ALT", "ALLELEID",
                         "GENE", "CLNSIG", "CLNREVSTAT", "label"])
        writer.writerows(conn.execute("""SELECT chrom, pos, ref, alt, allele_id,
            gene, clnsig, review_status, label FROM variants
            WHERE label IN (0,1) ORDER BY chrom, pos"""))

    counts = {
        "unique variants stored including conflicts": "SELECT COUNT(*) FROM variants",
        "final labelled unique variants": "SELECT COUNT(*) FROM variants WHERE label IN (0,1)",
        "pathogenic label 1": "SELECT COUNT(*) FROM variants WHERE label=1",
        "benign label 0": "SELECT COUNT(*) FROM variants WHERE label=0",
        "conflicting duplicates excluded": "SELECT COUNT(*) FROM variants WHERE label=-1",
    }
    print("\nCURATION SUMMARY")
    for key, value in sorted(stats.items()):
        print(f"{key}: {value:,}")
    print("\nFINAL DATASET")
    for label, sql in counts.items():
        print(f"{label}: {conn.execute(sql).fetchone()[0]:,}")
    print(f"CSV: {OUT_CSV}")
    print(f"SQLite: {DB}")
    conn.close()


if __name__ == "__main__":
    main()
