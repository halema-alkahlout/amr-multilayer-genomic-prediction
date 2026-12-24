import pandas as pd
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.ensemble import RandomForestClassifier

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "master_clinical_feature_matrix_mlst_mic_mob.csv"
)

print("Dataset shape:", df.shape)

# =========================
# Labels
# =========================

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

mob_cols = [
    c for c in df.columns
    if c.startswith("MOB_")
]

# =========================
# Model sets
# =========================

feature_sets = {
    "AMRFinder_only":
        amr_cols,

    "AMRFinder_Plasmid":
        amr_cols +
        plasmid_cols,

    "AMRFinder_Plasmid_SnpEff":
        amr_cols +
        plasmid_cols +
        snpeff_cols,

    "AMRFinder_Plasmid_SnpEff_MOB":
        amr_cols +
        plasmid_cols +
        snpeff_cols +
        mob_cols
}

# =========================
# Compare
# =========================

results = []

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

for name, cols in feature_sets.items():

    print(f"\nRunning: {name}")

    X = df[cols].fillna(0)

    model = RandomForestClassifier(
        n_estimators=500,
        random_state=42,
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
        "CV_mean": scores.mean(),
        "CV_std": scores.std(),
        "Scores": list(scores)
    })

results = pd.DataFrame(results)

print("\nClinical layer comparison:")
print(results)

results.to_csv(
    "mobsuite_layer_comparison.csv",
    index=False
)

print("\nSaved: mobsuite_layer_comparison.csv")