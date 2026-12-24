import pandas as pd

# =========================
# 1. Load master QC dataset
# =========================
master = pd.read_csv("ecoli_ampicillin_qc.csv", dtype=str)

print("Master dataset:", master.shape)

# Keep only useful master columns
master_keep = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "Contigs",
    "Length",
    "Collection date",
    "Location",
    "Isolation source",
    "Host",
    "Source type"
]

master_keep = [c for c in master_keep if c in master.columns]
master = master[master_keep].copy()

print("Master kept:", master.shape)


# =========================
# 2. Load metadata-derived features
# =========================
gene_features = pd.read_csv("gene_features.csv", dtype=str)
allele_features = pd.read_csv("allele_features.csv", dtype=str)
mutation_features = pd.read_csv("point_mutation_features.csv", dtype=str)

print("Gene features:", gene_features.shape)
print("Allele features:", allele_features.shape)
print("Mutation features:", mutation_features.shape)


# =========================
# 3. Remove duplicate label columns before merge
# =========================
def drop_label_if_present(df):
    cols_to_drop = []
    for col in ["Ampicillin_label"]:
        if col in df.columns:
            cols_to_drop.append(col)
    return df.drop(columns=cols_to_drop)

gene_features = drop_label_if_present(gene_features)
allele_features = drop_label_if_present(allele_features)
mutation_features = drop_label_if_present(mutation_features)


# =========================
# 4. Merge metadata-derived features by Isolate
# =========================
merged = master.merge(gene_features, on="Isolate", how="left")
merged = merged.merge(allele_features, on="Isolate", how="left")
merged = merged.merge(mutation_features, on="Isolate", how="left")

print("After metadata feature merge:", merged.shape)


# =========================
# 5. Load FASTA-derived AMRFinder test features
# =========================
# NOTE: This only contains the 10 test genomes for now.
amrfinder = pd.read_csv("amrfinder_test_feature_matrix.csv", dtype=str)

# Rename AMRFinder feature columns to avoid name collisions
amrfinder = amrfinder.rename(
    columns={
        col: f"AMRFinder_{col}"
        for col in amrfinder.columns
        if col != "Assembly"
    }
)

print("AMRFinder FASTA features:", amrfinder.shape)


# =========================
# 6. Merge AMRFinder features by Assembly
# =========================
merged = merged.merge(amrfinder, on="Assembly", how="left")

print("After AMRFinder merge:", merged.shape)


# =========================
# 7. Fill missing feature values with 0
# =========================
non_feature_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "Contigs",
    "Length",
    "Collection date",
    "Location",
    "Isolation source",
    "Host",
    "Source type"
]

feature_cols = [
    c for c in merged.columns
    if c not in non_feature_cols
]

merged[feature_cols] = merged[feature_cols].fillna(0)

# Convert binary feature columns to integer where possible
for col in feature_cols:
    merged[col] = pd.to_numeric(merged[col], errors="coerce")


# =========================
# 8. Save unified feature table
# =========================
output_file = "unified_feature_table_TEST.csv"
merged.to_csv(output_file, index=False)

print("\nSaved unified feature table as:", output_file)
print("Final shape:", merged.shape)

print("\nLabel counts:")
print(merged["Ampicillin_label"].value_counts())

print("\nNumber of feature columns:", len(feature_cols))
print("Number of AMRFinder test features:", len([c for c in merged.columns if c.startswith("AMRFinder_")]))