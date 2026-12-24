import pandas as pd

master = pd.read_csv(
    "master_clinical_feature_matrix_mlst_mic.csv",
    dtype=str,
    low_memory=False
)

protein_v2 = pd.read_csv(
    "protein_impact_v2_filtered_feature_matrix.csv",
    dtype=str,
    low_memory=False
)

print("Master:", master.shape)
print("Protein V2:", protein_v2.shape)

merged = master.merge(
    protein_v2,
    on="Assembly",
    how="left"
)

protein_cols = [
    c for c in protein_v2.columns
    if c != "Assembly"
]

for col in protein_cols:
    merged[col] = merged[col].fillna(0)

merged.to_csv(
    "master_clinical_feature_matrix_mlst_mic_protein_v2.csv",
    index=False
)

print("\nMerged shape:", merged.shape)
print("Protein V2 feature columns:", len(protein_cols))
print("\nSaved: master_clinical_feature_matrix_mlst_mic_protein_v2.csv")