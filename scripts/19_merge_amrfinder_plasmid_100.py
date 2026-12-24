import pandas as pd

master = pd.read_csv("ecoli_ampicillin_qc.csv", dtype=str)
amr = pd.read_csv("amrfinder_100_feature_matrix.csv", dtype=str)
plasmid = pd.read_csv("plasmidfinder_100_feature_matrix.csv", dtype=str)

master_keep = [
    "Isolate", "Assembly", "Ampicillin_label",
    "Contigs", "Length", "Collection date",
    "Location", "Isolation source", "Host", "Source type"
]

master_keep = [c for c in master_keep if c in master.columns]
master = master[master_keep].copy()

amr = amr.rename(columns={c: f"AMRFinder_{c}" for c in amr.columns if c != "Assembly"})

merged = master.merge(amr, on="Assembly", how="left")
merged = merged.merge(plasmid, on="Assembly", how="left")

non_feature_cols = master_keep
feature_cols = [c for c in merged.columns if c not in non_feature_cols]

merged[feature_cols] = merged[feature_cols].fillna(0)

for col in feature_cols:
    merged[col] = pd.to_numeric(merged[col], errors="coerce").fillna(0).astype(int)

merged["AMRFinder_feature_count"] = merged[[c for c in merged.columns if c.startswith("AMRFinder_")]].sum(axis=1)
merged["Plasmid_feature_count"] = merged[[c for c in merged.columns if c.startswith("Plasmid_")]].sum(axis=1)

tested = merged[(merged["AMRFinder_feature_count"] > 0) | (merged["Plasmid_feature_count"] > 0)]

print("Final merged shape:", merged.shape)
print("Genomes with AMRFinder/Plasmid features:", tested.shape[0])
print("AMRFinder feature columns:", len([c for c in merged.columns if c.startswith("AMRFinder_")]))
print("Plasmid feature columns:", len([c for c in merged.columns if c.startswith("Plasmid_")]))

print("\nLabel counts among 100 processed genomes:")
print(tested["Ampicillin_label"].value_counts())

output_file = "multi_layer_100_feature_table.csv"
merged.to_csv(output_file, index=False)

print("\nSaved:", output_file)