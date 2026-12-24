import pandas as pd

# =========================
# Load master clinical matrix
# =========================

master = pd.read_csv(
    "master_clinical_feature_matrix.csv",
    dtype=str
)

# =========================
# Load parsed MLST
# =========================

mlst = pd.read_csv(
    "mlst_balanced_1000_parsed.csv",
    dtype=str
)

print("Master matrix:", master.shape)
print("MLST parsed:", mlst.shape)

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
# Fill missing
# =========================

merged["Scheme"] = merged["Scheme"].fillna("Unknown")
merged["ST"] = merged["ST"].fillna("Unknown")
merged["MLST_QC_warning"] = (
    merged["MLST_QC_warning"]
    .fillna("Missing")
)

# =========================
# Summary
# =========================

print("\nTop ST counts:")
print(merged["ST"].value_counts().head(20))

print("\nUnique ST count:")
print(merged["ST"].nunique())

print("\nQC warnings:")
print(merged["MLST_QC_warning"].value_counts())

# =========================
# Save
# =========================

output_file = "master_clinical_feature_matrix_mlst.csv"

merged.to_csv(
    output_file,
    index=False
)

print("\nSaved:", output_file)