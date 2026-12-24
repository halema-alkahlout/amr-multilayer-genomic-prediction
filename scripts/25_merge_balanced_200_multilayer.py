import pandas as pd

# =========================
# Load datasets
# =========================

master = pd.read_csv("balanced_200_metadata.csv", dtype=str)

amr = pd.read_csv(
    "amrfinder_balanced_200_feature_matrix.csv",
    dtype=str
)

plasmid = pd.read_csv(
    "plasmidfinder_balanced_200_feature_matrix.csv",
    dtype=str
)

print("Master:", master.shape)
print("AMRFinder:", amr.shape)
print("PlasmidFinder:", plasmid.shape)

# =========================
# Rename AMRFinder columns
# =========================

amr = amr.rename(
    columns={
        c: f"AMRFinder_{c}"
        for c in amr.columns
        if c != "Assembly"
    }
)

# =========================
# Merge all layers
# =========================

merged = master.merge(amr, on="Assembly", how="left")
merged = merged.merge(plasmid, on="Assembly", how="left")

print("\nMerged shape:", merged.shape)

# =========================
# Fill missing values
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

merged[feature_cols] = merged[feature_cols].fillna(0)

# Convert to numeric
for col in feature_cols:
    merged[col] = (
        pd.to_numeric(
            merged[col],
            errors="coerce"
        )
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

# =========================
# Summary
# =========================

print("\nLabel counts:")
print(merged["Ampicillin_label"].value_counts())

print("\nAMRFinder feature columns:", len(amr_cols))
print("Plasmid feature columns:", len(plasmid_cols))

print("\nGenomes with AMRFinder hits:")
print((merged["AMRFinder_feature_count"] > 0).sum())

print("\nGenomes with plasmid hits:")
print((merged["Plasmid_feature_count"] > 0).sum())

print("\nTop genomes by AMRFinder feature count:")
print(
    merged[
        [
            "Isolate",
            "Assembly",
            "Ampicillin_label",
            "AMRFinder_feature_count",
            "Plasmid_feature_count"
        ]
    ]
    .sort_values(
        "AMRFinder_feature_count",
        ascending=False
    )
    .head(20)
)

# =========================
# Save
# =========================

output_file = "balanced_200_multilayer_feature_table.csv"

merged.to_csv(output_file, index=False)

print("\nSaved:", output_file)
print("Final shape:", merged.shape)