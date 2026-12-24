import pandas as pd

# =========================
# Load files
# =========================

base = pd.read_csv(
    "balanced_200_multilayer_with_mlst.csv",
    dtype=str
)

variants = pd.read_csv(
    "target_variant_200_feature_matrix.csv",
    dtype=str
)

print("Base multilayer table:", base.shape)
print("Variant matrix:", variants.shape)

# =========================
# Merge by Assembly
# =========================

merged = base.merge(
    variants,
    on="Assembly",
    how="left"
)

print("\nMerged shape before filling:", merged.shape)

# =========================
# Identify feature columns
# =========================

non_feature_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "Scheme",
    "ST",
    "MLST_QC_warning",
    "AMRFinder_feature_count",
    "Plasmid_feature_count"
]

feature_cols = [
    c for c in merged.columns
    if c not in non_feature_cols
]

# Fill missing feature values
merged[feature_cols] = merged[feature_cols].fillna(0)

# Convert features to numeric
for col in feature_cols:
    merged[col] = (
        pd.to_numeric(merged[col], errors="coerce")
        .fillna(0)
        .astype(int)
    )

# =========================
# Count variant features
# =========================

variant_cols = [
    c for c in merged.columns
    if c.startswith("Variant_")
]

merged["Target_variant_feature_count"] = merged[variant_cols].sum(axis=1)

print("\nVariant feature columns:", len(variant_cols))

print("\nTarget variant count summary:")
print(merged["Target_variant_feature_count"].describe())

print("\nLabel counts:")
print(merged["Ampicillin_label"].value_counts())

# =========================
# Save
# =========================

output_file = "balanced_200_full_multilayer_with_variants.csv"

merged.to_csv(output_file, index=False)

print("\nSaved:", output_file)
print("Final shape:", merged.shape)