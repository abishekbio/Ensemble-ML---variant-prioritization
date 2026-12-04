import csv
from pathlib import Path

input_file = Path("data/processed/clinvar_missense_training.csv")
output_file = Path("data/processed/clinvar_missense_for_vep.vcf")

variants = []

with open(input_file, "r") as f:
    reader = csv.DictReader(f)

    for row in reader:
        chrom = row["CHROM"].strip()
        pos = int(row["POS"])
        ref = row["REF"].strip().upper()
        alt = row["ALT"].strip().upper()
        allele_id = row["ALLELEID"].strip()

        # Keep only single-nucleotide substitutions
        if (
            len(ref) == 1
            and len(alt) == 1
            and ref in "ACGT"
            and alt in "ACGT"
            and ref != alt
        ):
            variants.append((chrom, pos, allele_id, ref, alt))

# Chromosome sorting
def chromosome_order(chrom):
    chrom = chrom.replace("chr", "")

    if chrom.isdigit():
        return (0, int(chrom))

    order = {"X": 23, "Y": 24, "MT": 25}
    return (0, order[chrom]) if chrom in order else (1, chrom)

variants.sort(key=lambda x: (chromosome_order(x[0]), x[1]))

with open(output_file, "w") as out:

    out.write("##fileformat=VCFv4.2\n")
    out.write("##reference=GRCh38\n")

    chromosomes = sorted(
        set(v[0] for v in variants),
        key=chromosome_order
    )

    for chrom in chromosomes:
        out.write(f"##contig=<ID={chrom}>\n")

    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    for chrom, pos, allele_id, ref, alt in variants:
        out.write(
            f"{chrom}\t{pos}\t{allele_id}\t{ref}\t{alt}\t.\tPASS\t.\n"
        )

print("VCF conversion completed.")
print("Total SNVs:", len(variants))
print("Output:", output_file)
