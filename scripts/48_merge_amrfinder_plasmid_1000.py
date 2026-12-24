import pandas as pd

# =========================
# Load metadata
# =========================

meta = pd.read_csv(
    "balanced_1000_metadata.csv",
    dtype=str
)

# =========================
# Load AMRFinder matrix
# =========================

amr = pd.read_csv(
    "amrfinder_1000_feature_matrix.csv",
    dtype=str
)

# =========================
# Load Plasmid matrix
# =========================

plasmid = pd.read_csv(
    "plasmidfinder_1000_feature_matrix.csv",
    dtype=str
)

print("Metadata:", meta.shape)
print("AMRFinder:", amr.shape)
print("Plasmid:", plasmid.shape)

# =========================
# Merge
# =========================

merged = meta.merge(
    amr,
    on="Assembly",
    how="left"
)

merged = merged.merge(
    plasmid,
    on="Assembly",
    how="left"
)

print("\nMerged shape:", merged.shape)

# =========================
# Fill missing feature values
# =========================

feature_cols = [
    c for c in merged.columns
    if c not in [
        "Isolate",
        "Assembly",
        "Ampicillin_label"
    ]
]

merged[feature_cols] = (
    merged[feature_cols]
    .fillna(0)
    .astype(int)
)

# =========================
# Feature counts
# =========================

amr_cols = [
    c for c in merged.columns
    if c.startswith("AMRFinder_")
]

plasmid_cols = [
    c for c in merged.columns
    if c.startswith("Plasmid_")
]

merged["AMRFinder_feature_count"] = merged[amr_cols].sum(axis=1)
merged["Plasmid_feature_count"] = merged[plasmid_cols].sum(axis=1)

print("\nAMRFinder feature summary:")
print(merged["AMRFinder_feature_count"].describe())

print("\nPlasmid feature summary:")
print(merged["Plasmid_feature_count"].describe())

print("\nLabel counts:")
print(merged["Ampicillin_label"].value_counts())

# =========================
# Save
# =========================

output_file = "balanced_1000_amr_plasmid_dataset.csv"

merged.to_csv(output_file, index=False)

print("\nSaved:", output_file)
print("Final shape:", merged.shape)