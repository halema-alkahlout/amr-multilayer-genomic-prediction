import pandas as pd

df = pd.read_csv("unified_feature_table_TEST.csv", dtype=str)

print("Shape:", df.shape)

amr_cols = [c for c in df.columns if c.startswith("AMRFinder_")]

print("AMRFinder feature columns:", len(amr_cols))

# Count isolates that have at least one AMRFinder feature
df[amr_cols] = df[amr_cols].apply(pd.to_numeric, errors="coerce").fillna(0)

df["AMRFinder_feature_count"] = df[amr_cols].sum(axis=1)

tested = df[df["AMRFinder_feature_count"] > 0]

print("Isolates with AMRFinder FASTA features:", tested.shape[0])

print("\nTested assemblies:")
print(tested[["Isolate", "Assembly", "Ampicillin_label", "AMRFinder_feature_count"]].head(20))

print("\nTop AMRFinder features:")
print(df[amr_cols].sum().sort_values(ascending=False).head(30))