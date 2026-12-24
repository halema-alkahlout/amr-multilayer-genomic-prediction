import pandas as pd

# =========================
# Load master dataset
# =========================
master = pd.read_csv("ecoli_ampicillin_qc.csv", dtype=str)

print("Master shape:", master.shape)

# Keep important columns
keep_cols = [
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

keep_cols = [c for c in keep_cols if c in master.columns]

master = master[keep_cols].copy()

print("Master kept:", master.shape)

# =========================
# Load AMRFinder 100 matrix
# =========================
amr = pd.read_csv("amrfinder_100_feature_matrix.csv", dtype=str)

print("AMRFinder matrix:", amr.shape)

# Rename AMRFinder columns
amr = amr.rename(
    columns={
        col: f"AMRFinder_{col}"
        for col in amr.columns
        if col != "Assembly"
    }
)

# =========================
# Merge
# =========================
merged = master.merge(amr, on="Assembly", how="left")

print("Merged shape:", merged.shape)

# =========================
# Fill missing values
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

# Convert features to numeric
for col in feature_cols:
    merged[col] = pd.to_numeric(merged[col], errors="coerce").fillna(0)

# =========================
# Count genomes with FASTA features
# =========================
merged["AMRFinder_feature_count"] = merged[feature_cols].sum(axis=1)

tested = merged[merged["AMRFinder_feature_count"] > 0]

print("\nGenomes with AMRFinder features:", tested.shape[0])

print("\nTop assemblies:")
print(
    tested[
        [
            "Isolate",
            "Assembly",
            "Ampicillin_label",
            "AMRFinder_feature_count"
        ]
    ].head(20)
)

# =========================
# Save
# =========================
output_file = "merged_amrfinder_100_dataset.csv"

merged.to_csv(output_file, index=False)

print("\nSaved:", output_file)
print("Final shape:", merged.shape)

print("\nNumber of AMRFinder features:",
      len([c for c in merged.columns if c.startswith('AMRFinder_')]))