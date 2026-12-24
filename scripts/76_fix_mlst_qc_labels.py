import pandas as pd

# =========================
# Load merged MLST dataset
# =========================

df = pd.read_csv(
    "master_clinical_feature_matrix_mlst.csv",
    dtype=str
)

print("Dataset:", df.shape)

# =========================
# Fix QC labels
# =========================

df["MLST_QC_warning"] = (
    df["MLST_QC_warning"]
    .replace("Missing", "None")
)

# =========================
# Summary
# =========================

print("\nQC warnings:")
print(df["MLST_QC_warning"].value_counts())

# =========================
# Save cleaned version
# =========================

output_file = "master_clinical_feature_matrix_mlst_clean.csv"

df.to_csv(
    output_file,
    index=False
)

print("\nSaved:", output_file)