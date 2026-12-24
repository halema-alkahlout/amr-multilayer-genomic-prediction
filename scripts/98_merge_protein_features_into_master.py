import pandas as pd

# =========================
# Load master dataset
# =========================

master = pd.read_csv(
    "master_clinical_feature_matrix_mlst_mic.csv",
    dtype=str,
    low_memory=False
)

# =========================
# Load protein-impact feature matrix
# =========================

protein = pd.read_csv(
    "protein_impact_1000_feature_matrix_raw.csv",
    dtype=str,
    low_memory=False
)

print("Master:", master.shape)
print("Protein features:", protein.shape)

# =========================
# Merge by Assembly
# =========================

merged = master.merge(
    protein,
    on="Assembly",
    how="left"
)

# =========================
# Fill missing protein features with 0
# =========================

protein_cols = [
    c for c in protein.columns
    if c != "Assembly"
]

for col in protein_cols:
    merged[col] = merged[col].fillna(0)

# =========================
# Save
# =========================

merged.to_csv(
    "master_clinical_feature_matrix_mlst_mic_protein.csv",
    index=False
)

print("\nMerged shape:", merged.shape)
print("Protein feature columns:", len(protein_cols))
print("\nSaved: master_clinical_feature_matrix_mlst_mic_protein.csv")