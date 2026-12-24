import pandas as pd

# =========================
# Load master dataset
# =========================

master = pd.read_csv(
    "master_clinical_feature_matrix.csv",
    dtype=str
)

# =========================
# Load MLST results
# =========================

mlst = pd.read_csv(
    "mlst_balanced_1000_parsed.csv",
    dtype=str
)

print("Master dataset:", master.shape)
print("MLST dataset:", mlst.shape)

# =========================
# Keep useful MLST columns
# =========================

keep_cols = [
    "Assembly",
    "Scheme",
    "ST",
    "MLST_QC_warning"
]

mlst = mlst[keep_cols]

# =========================
# Merge
# =========================

merged = master.merge(
    mlst,
    on="Assembly",
    how="left"
)

print("\nMerged shape:", merged.shape)

# =========================
# Fill missing MLST values
# =========================

merged["Scheme"] = merged["Scheme"].fillna("Unknown")
merged["ST"] = merged["ST"].fillna("Unknown")
merged["MLST_QC_warning"] = merged["MLST_QC_warning"].fillna("None")

# =========================
# Summary
# =========================

print("\nTop ST counts:")
print(merged["ST"].value_counts().head(20))

print("\nUnique ST count:")
print(merged["ST"].nunique())

# =========================
# Save
# =========================

output_file = "master_clinical_feature_matrix_with_mlst.csv"

merged.to_csv(
    output_file,
    index=False
)

print("\nSaved:", output_file)