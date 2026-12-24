import pandas as pd

features = pd.read_csv("balanced_200_multilayer_feature_table.csv", dtype=str)
mlst = pd.read_csv("mlst_balanced_200_parsed.csv", dtype=str)

print("Feature table:", features.shape)
print("MLST table:", mlst.shape)

merged = features.merge(
    mlst[["Assembly", "Scheme", "ST"]],
    on="Assembly",
    how="left"
)

merged["MLST_QC_warning"] = merged["Scheme"].apply(
    lambda x: 0 if x == "ecoli_achtman_4" else 1
)

print("\nMerged shape:", merged.shape)

print("\nMLST scheme counts:")
print(merged["Scheme"].value_counts(dropna=False))

print("\nMLST QC warning counts:")
print(merged["MLST_QC_warning"].value_counts())

print("\nTop STs:")
print(merged["ST"].value_counts().head(30))

print("\nLabel counts by MLST QC warning:")
print(pd.crosstab(merged["Ampicillin_label"], merged["MLST_QC_warning"]))

output_file = "balanced_200_multilayer_with_mlst.csv"
merged.to_csv(output_file, index=False)

print("\nSaved:", output_file)