import pandas as pd

base = pd.read_csv("balanced_200_multilayer_with_mlst.csv", dtype=str)
impact = pd.read_csv("snpeff_impact_200_feature_matrix.csv", dtype=str)

print("Base dataset:", base.shape)
print("SnpEff impact matrix:", impact.shape)

merged = base.merge(
    impact,
    on="Assembly",
    how="left"
)

non_feature_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "Scheme",
    "ST",
    "MLST_QC_warning",
    "AMRFinder_feature_count",
    "Plasmid_feature_count"
]

feature_cols = [c for c in merged.columns if c not in non_feature_cols]

merged[feature_cols] = merged[feature_cols].fillna(0)

for col in feature_cols:
    merged[col] = pd.to_numeric(merged[col], errors="coerce").fillna(0).astype(int)

impact_cols = [c for c in merged.columns if c.startswith("Gene_")]

merged["Mutation_impact_feature_count"] = merged[impact_cols].sum(axis=1)

print("\nMerged shape:", merged.shape)
print("Mutation impact features:", len(impact_cols))

print("\nMutation impact count summary:")
print(merged["Mutation_impact_feature_count"].describe())

print("\nLabel counts:")
print(merged["Ampicillin_label"].value_counts())

merged.to_csv("balanced_200_with_snpeff_impact.csv", index=False)

print("\nSaved: balanced_200_with_snpeff_impact.csv")