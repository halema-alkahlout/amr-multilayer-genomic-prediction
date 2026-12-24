import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "balanced_1000_amr_plasmid_snpeff_dataset.csv"
)

print("Dataset shape:", df.shape)

y = df["Ampicillin_label"]

# =========================
# Feature groups
# =========================

amr_cols = [
    c for c in df.columns
    if c.startswith("AMRFinder_")
]

plasmid_cols = [
    c for c in df.columns
    if c.startswith("Plasmid_")
]

snpeff_cols = [
    c for c in df.columns
    if c.startswith("Gene_")
]

# Remove count shortcut columns
amr_cols = [
    c for c in amr_cols
    if c != "AMRFinder_feature_count"
]

plasmid_cols = [
    c for c in plasmid_cols
    if c != "Plasmid_feature_count"
]

snpeff_cols = [
    c for c in snpeff_cols
    if c != "SnpEff_impact_feature_count"
]

# =========================
# Clinical layer sets
# =========================

feature_sets = {
    "AMRFinder_only":
        amr_cols,

    "AMRFinder_plus_Plasmid":
        amr_cols + plasmid_cols,

    "SnpEff_impact_only":
        snpeff_cols,

    "AMRFinder_Plasmid_SnpEff":
        amr_cols + plasmid_cols + snpeff_cols
}

# =========================
# Cross-validation setup
# =========================

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

results = []

# =========================
# Evaluate each layer
# =========================

for name, cols in feature_sets.items():

    print(f"\nRunning: {name}")

    X = df[cols].apply(
        pd.to_numeric,
        errors="coerce"
    ).fillna(0)

    model = RandomForestClassifier(
        n_estimators=1000,
        random_state=42,
        class_weight="balanced",
        max_features="sqrt",
        n_jobs=-1
    )

    scores = cross_val_score(
        model,
        X,
        y,
        cv=cv,
        scoring="accuracy",
        n_jobs=-1
    )

    results.append({
        "Model": name,
        "Feature_count": len(cols),
        "Mean_CV_accuracy": scores.mean(),
        "CV_std": scores.std(),
        "Scores": list(scores)
    })

# =========================
# Results
# =========================

results_df = pd.DataFrame(results)

results_df = results_df.sort_values(
    by="Mean_CV_accuracy",
    ascending=False
)

print("\nClinical layer comparison:")
print(results_df)

# =========================
# Save
# =========================

results_df.to_csv(
    "clinical_layer_comparison_1000.csv",
    index=False
)

print("\nSaved: clinical_layer_comparison_1000.csv")