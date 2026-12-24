import pandas as pd
import re

# =========================
# 1. Load QC-clean dataset
# =========================
input_file = "ecoli_ampicillin_qc.csv"

df = pd.read_csv(input_file, dtype=str)

print("Input shape:", df.shape)


# =========================
# 2. Fill missing genotype values
# =========================
df["AMR genotypes core"] = df["AMR genotypes core"].fillna("")


# =========================
# 3. Define important ampicillin genes
# =========================
target_genes = [
    "blaTEM",
    "blaCTX-M",
    "blaOXA",
    "blaSHV",
    "blaCMY",
    "blaDHA",
    "blaACC",
    "blaFOX",
    "blaACT",
    "blaMIR",
    "ampC"
]


# =========================
# 4. Create binary gene columns
# =========================
for gene in target_genes:
    df[gene] = df["AMR genotypes core"].str.contains(
        gene,
        case=False,
        regex=False
    ).astype(int)


# =========================
# 5. Count detected genes
# =========================
print("\nGene detection summary:")

for gene in target_genes:
    count = df[gene].sum()
    print(f"{gene}: {count}")


# =========================
# 6. Create gene feature table
# =========================
feature_columns = [
    "Isolate",
    "Ampicillin_label"
] + target_genes

gene_df = df[feature_columns].copy()


# =========================
# 7. Save output
# =========================
output_file = "gene_features.csv"

gene_df.to_csv(output_file, index=False)

print(f"\nSaved gene feature table as: {output_file}")

print("\nFinal feature table shape:")
print(gene_df.shape)