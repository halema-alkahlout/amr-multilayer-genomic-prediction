import pandas as pd
import re
from collections import Counter

# =========================
# 1. Load QC dataset
# =========================
input_file = "ecoli_ampicillin_qc.csv"

df = pd.read_csv(input_file, dtype=str)

print("Input shape:", df.shape)

# Fill missing values
df["AMR genotypes core"] = df["AMR genotypes core"].fillna("")


# =========================
# 2. Extract all allele names
# =========================
all_alleles = []

for text in df["AMR genotypes core"]:

    # Split by commas
    genes = str(text).split(",")

    for gene in genes:
        gene = gene.strip()

        # Keep only beta-lactam related genes
        if (
            "bla" in gene.lower()
            or "ampc" in gene.lower()
        ):
            all_alleles.append(gene)


# =========================
# 3. Count allele frequencies
# =========================
allele_counts = Counter(all_alleles)

allele_df = pd.DataFrame(
    allele_counts.items(),
    columns=["Allele", "Count"]
)

allele_df = allele_df.sort_values(
    by="Count",
    ascending=False
)

print("\nTop detected alleles:")
print(allele_df.head(30))


# =========================
# 4. Keep important alleles
# =========================
# Keep alleles appearing >= 10 times
important_alleles = allele_df[
    allele_df["Count"] >= 10
]["Allele"].tolist()

print(f"\nImportant alleles kept: {len(important_alleles)}")


# =========================
# 5. Create allele feature columns
# =========================
for allele in important_alleles:

    df[allele] = df["AMR genotypes core"].str.contains(
        re.escape(allele),
        case=False,
        regex=True
    ).astype(int)


# =========================
# 6. Build feature table
# =========================
feature_columns = [
    "Isolate",
    "Ampicillin_label"
] + important_alleles

allele_features = df[feature_columns].copy()


# =========================
# 7. Save outputs
# =========================
allele_df.to_csv(
    "allele_frequency_table.csv",
    index=False
)

allele_features.to_csv(
    "allele_features.csv",
    index=False
)

print("\nSaved:")
print("- allele_frequency_table.csv")
print("- allele_features.csv")

print("\nAllele feature table shape:")
print(allele_features.shape)