import subprocess
from pathlib import Path
import pandas as pd
import re

# =========================
# Paths
# =========================

vcf_dir = Path("target_variant_200_outputs/vcf")
out_dir = Path("snpeff_impact_200_outputs")
out_dir.mkdir(exist_ok=True)

fixed_vcf_dir = out_dir / "fixed_vcf"
snpeff_vcf_dir = out_dir / "snpeff_vcf"

fixed_vcf_dir.mkdir(exist_ok=True)
snpeff_vcf_dir.mkdir(exist_ok=True)

output_hits = "snpeff_impact_200_all_hits.csv"
output_matrix = "snpeff_impact_200_feature_matrix.csv"

snpEff_db = "Escherichia_coli_str_k_12_substr_mg1655"

# =========================
# Resistance-relevant genes
# =========================

target_genes = [
    "ompC",
    "ompF",
    "ampC",
    "ftsI",
    "marR",
    "acrR",
    "soxS",
    "rob",
    "acrA",
    "acrB",
    "tolC"
]

important_effects = [
    "missense_variant",
    "frameshift_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "disruptive_inframe_insertion",
    "disruptive_inframe_deletion",
    "upstream_gene_variant"
]

# =========================
# Helper: fix chromosome name
# =========================

def fix_chromosome_name(input_vcf, output_vcf):
    with open(input_vcf) as infile, open(output_vcf, "w") as outfile:
        for line in infile:
            if line.startswith("NC_000913.3"):
                line = line.replace("NC_000913.3", "Chromosome", 1)
            outfile.write(line)

# =========================
# Helper: parse SnpEff VCF
# =========================

def parse_snpeff_vcf(snpeff_vcf, assembly):
    records = []

    with open(snpeff_vcf) as f:
        for line in f:

            if line.startswith("#"):
                continue

            cols = line.strip().split("\t")

            if len(cols) < 8:
                continue

            chrom = cols[0]
            pos = cols[1]
            ref = cols[3]
            alt = cols[4]
            info = cols[7]

            ann_match = re.search(r"ANN=([^;]+)", info)

            if not ann_match:
                continue

            ann_entries = ann_match.group(1).split(",")

            for ann in ann_entries:

                fields = ann.split("|")

                if len(fields) < 5:
                    continue

                effect = fields[1]
                impact = fields[2]
                gene = fields[3]

                if gene not in target_genes:
                    continue

                if effect not in important_effects:
                    continue

                records.append({
                    "Assembly": assembly,
                    "Chromosome": chrom,
                    "Position": pos,
                    "REF": ref,
                    "ALT": alt,
                    "Gene": gene,
                    "Effect": effect,
                    "Impact": impact,
                    "Feature": f"Gene_{gene}_has_{effect}"
                })

    return records

# =========================
# Main
# =========================

vcf_files = sorted(vcf_dir.glob("*.vcf"))

print(f"Found {len(vcf_files)} VCF files")

if len(vcf_files) == 0:
    raise SystemExit("No VCF files found.")

all_hits = []
all_assemblies = []

for i, vcf in enumerate(vcf_files, start=1):

    assembly = vcf.stem
    all_assemblies.append(assembly)

    fixed_vcf = fixed_vcf_dir / f"{assembly}.fixed.vcf"
    snpeff_vcf = snpeff_vcf_dir / f"{assembly}.snpeff.vcf"

    print(f"\n[{i}/{len(vcf_files)}] Processing {assembly}")

    # Fix chromosome names
    if not fixed_vcf.exists():
        fix_chromosome_name(vcf, fixed_vcf)

    # Run SnpEff
    if not snpeff_vcf.exists():
        cmd = [
            "snpEff",
            snpEff_db,
            str(fixed_vcf)
        ]

        with open(snpeff_vcf, "w") as out:
            subprocess.run(
                cmd,
                stdout=out,
                stderr=subprocess.DEVNULL,
                check=True
            )
    else:
        print("SnpEff output exists, skipping annotation.")

    # Parse SnpEff annotations
    records = parse_snpeff_vcf(snpeff_vcf, assembly)
    all_hits.extend(records)

# =========================
# Save all hits
# =========================

hits = pd.DataFrame(all_hits)

if hits.empty:
    print("No mutation-impact hits found.")
    pd.DataFrame({"Assembly": sorted(set(all_assemblies))}).to_csv(output_matrix, index=False)
    raise SystemExit

hits.to_csv(output_hits, index=False)

print("\nTotal mutation-impact hits:", hits.shape[0])
print("Assemblies with mutation-impact hits:", hits["Assembly"].nunique())

print("\nEffect counts:")
print(hits["Effect"].value_counts())

print("\nGene counts:")
print(hits["Gene"].value_counts())

# =========================
# Build feature matrix
# =========================

matrix = (
    hits.assign(Value=1)
    .pivot_table(
        index="Assembly",
        columns="Feature",
        values="Value",
        aggfunc="max",
        fill_value=0
    )
    .reset_index()
)

all_assemblies_df = pd.DataFrame({
    "Assembly": sorted(set(all_assemblies))
})

matrix = all_assemblies_df.merge(
    matrix,
    on="Assembly",
    how="left"
)

feature_cols = [c for c in matrix.columns if c != "Assembly"]

matrix[feature_cols] = matrix[feature_cols].fillna(0).astype(int)

matrix.to_csv(output_matrix, index=False)

print("\nSaved:")
print(f"- {output_hits}")
print(f"- {output_matrix}")

print("\nFeature matrix shape:")
print(matrix.shape)

print("\nAssemblies with zero mutation-impact features:")
print((matrix[feature_cols].sum(axis=1) == 0).sum())