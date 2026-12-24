import pandas as pd

# =========================
# Load IntegronFinder hits
# =========================

hits = pd.read_csv("integronfinder_1000_all_hits.csv")
meta = pd.read_csv("balanced_1000_metadata.csv")

assemblies = meta[["Assembly"]].drop_duplicates().copy()

# =========================
# Basic per-assembly features
# =========================

features = assemblies.copy()

features["Integron_present"] = features["Assembly"].isin(hits["Assembly"]).astype(int)

# Type-based presence
for t in ["CALIN", "complete", "In0"]:
    col = f"Integron_type_{t}_present"
    assemblies_with_type = hits.loc[hits["type"] == t, "Assembly"].unique()
    features[col] = features["Assembly"].isin(assemblies_with_type).astype(int)

# Annotation-based presence
for ann in ["attC", "intI", "protein"]:
    col = f"Integron_annotation_{ann}_present"
    assemblies_with_ann = hits.loc[hits["annotation"] == ann, "Assembly"].unique()
    features[col] = features["Assembly"].isin(assemblies_with_ann).astype(int)

# Model-based presence
for model in ["attc_4", "intersection_tyr_intI"]:
    col = f"Integron_model_{model}_present"
    assemblies_with_model = hits.loc[hits["model"] == model, "Assembly"].unique()
    features[col] = features["Assembly"].isin(assemblies_with_model).astype(int)

# =========================
# Count features
# =========================

count_features = hits.groupby("Assembly").agg(
    Integron_total_elements=("element", "count"),
    Integron_unique_integrons=("ID_integron", "nunique"),
    Integron_unique_replicons=("ID_replicon", "nunique"),
    Integron_attC_count=("annotation", lambda x: (x == "attC").sum()),
    Integron_intI_count=("annotation", lambda x: (x == "intI").sum()),
    Integron_protein_count=("annotation", lambda x: (x == "protein").sum()),
    Integron_CALIN_count=("type", lambda x: (x == "CALIN").sum()),
    Integron_complete_count=("type", lambda x: (x == "complete").sum()),
    Integron_In0_count=("type", lambda x: (x == "In0").sum()),
).reset_index()

features = features.merge(count_features, on="Assembly", how="left")

# Fill absent assemblies with zero
for col in features.columns:
    if col != "Assembly":
        features[col] = features[col].fillna(0).astype(int)

# =========================
# Save
# =========================

features.to_csv("integronfinder_1000_feature_matrix.csv", index=False)

print("Saved: integronfinder_1000_feature_matrix.csv")
print("Shape:", features.shape)
print()
print(features.head())

print("\nFeature sums:")
print(features.drop(columns=["Assembly"]).sum().sort_values(ascending=False))
