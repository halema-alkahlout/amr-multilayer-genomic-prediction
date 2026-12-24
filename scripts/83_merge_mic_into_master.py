import pandas as pd
import numpy as np

# =========================
# Load master clinical matrix
# =========================

master = pd.read_csv(
    "master_clinical_feature_matrix_mlst_clean.csv",
    dtype=str
)

# =========================
# Load MIC file
# =========================

mic = pd.read_excel(
    "isolates_with_mic.xlsx",
    dtype=str
)

print("Master matrix:", master.shape)
print("MIC table:", mic.shape)

print("\nMIC columns:")
print(mic.columns.tolist())

# =========================
# Clean MIC column
# =========================

mic["MIC_mg_L"] = pd.to_numeric(
    mic["MIC (mg/L)"],
    errors="coerce"
)

mic = mic[
    ["Isolate", "MIC_mg_L"]
].drop_duplicates(
    subset=["Isolate"]
)

# =========================
# Merge MIC into master
# =========================

merged = master.merge(
    mic,
    on="Isolate",
    how="left"
)

# =========================
# MIC clinical categories
# Ampicillin common breakpoint logic:
# <=8 S
# 16 borderline/intermediate
# >=32 R
# =========================

def mic_category(value):

    if pd.isna(value):
        return "MIC_missing"

    value = float(value)

    if value <= 8:
        return "MIC_susceptible_range"

    elif value == 16:
        return "MIC_borderline_intermediate"

    elif value >= 32:
        return "MIC_resistant_range"

    else:
        return "MIC_unusual_value"

merged["MIC_category"] = merged["MIC_mg_L"].apply(
    mic_category
)

merged["MIC_available"] = merged["MIC_mg_L"].notna().astype(int)

merged["MIC_borderline_flag"] = (
    merged["MIC_category"] == "MIC_borderline_intermediate"
).astype(int)

# =========================
# Summaries
# =========================

print("\nMerged shape:", merged.shape)

print("\nMIC availability:")
print(merged["MIC_available"].value_counts())

print("\nMIC category counts:")
print(merged["MIC_category"].value_counts())

print("\nMIC by Ampicillin label:")
print(
    pd.crosstab(
        merged["Ampicillin_label"],
        merged["MIC_category"]
    )
)

# =========================
# Save
# =========================

output_file = "master_clinical_feature_matrix_mlst_mic.csv"

merged.to_csv(
    output_file,
    index=False
)

print("\nSaved:", output_file)