import pandas as pd

# =========================
# Load 1000-genome backbone
# =========================

base = pd.read_csv(
    "balanced_1000_amr_plasmid_dataset.csv",
    dtype=str
)

# =========================
# Load SnpEff impact matrix
# =========================

impact = pd.read_csv(
    "snpeff_impact_1000_feature_matrix.csv",
    dtype=str
)

print("Base AMR + plasmid dataset:", base.shape)
print("SnpEff impact matrix:", impact.shape)

# =========================
# Merge by Assembly
# =========================

merged = base.merge(
    impact,
    on="Assembly",
    how="left"
)

print("\nMerged shape before filling:", merged.shape)

# =========================
# Identify columns
# =========================

non_feature_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label"
]

feature_cols = [
    c for c in merged.columns
    if c not in non_feature_cols
]

# Fill missing values
merged[feature_cols] = merged[feature_cols].fillna(0)

# Convert features to numeric
for col in feature_cols:
    merged[col] = (
        pd.to_numeric(merged[col], errors="coerce")
        .fillna(0)
        .astype(int)
    )

# =========================
# Count SnpEff mutation-impact features
# =========================

snpeff_cols = [
    c for c in merged.columns
    if c.startswith("Gene_")
]

merged["SnpEff_impact_feature_count"] = merged[snpeff_cols].sum(axis=1)

print("\nSnpEff impact feature columns:", len(snpeff_cols))

print("\nSnpEff impact count summary:")
print(merged["SnpEff_impact_feature_count"].describe())

print("\nLabel counts:")
print(merged["Ampicillin_label"].value_counts())

# =========================
# Save
# =========================

output_file = "balanced_1000_amr_plasmid_snpeff_dataset.csv"

merged.to_csv(output_file, index=False)

print("\nSaved:", output_file)
print("Final shape:", merged.shape)