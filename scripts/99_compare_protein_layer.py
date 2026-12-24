import pandas as pd
import numpy as np

from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "master_clinical_feature_matrix_mlst_mic_protein.csv",
    low_memory=False
)

print("Dataset shape:", df.shape)

# =========================
# Labels
# =========================

y = df["Ampicillin_label"]

# =========================
# Correct feature groups
# =========================

amrfinder_cols = [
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

mic_cols = [
    c for c in df.columns
    if c in [
        "MIC_available",
        "MIC_borderline_flag"
    ]
]

protein_cols = [
    c for c in df.columns
    if (
        c.startswith("ProteinImpact_")
        or c.startswith("ProteinRule_")
        or c.startswith("ProteinContext_")
    )
]

# Remove non-useful count-only columns if needed
exclude_cols = {
    "Ampicillin_label",
    "Isolate",
    "Assembly",
    "Scheme",
    "ST",
    "MLST_QC_warning",
    "MIC_mg_L",
    "MIC_category"
}

# =========================
# Model sets
# =========================

feature_sets = {
    "AMRFinder_only":
        amrfinder_cols,

    "AMRFinder_Plasmid_SnpEff_MIC":
        amrfinder_cols
        + plasmid_cols
        + snpeff_cols
        + mic_cols,

    "AMRFinder_Plasmid_SnpEff_MIC_Protein":
        amrfinder_cols
        + plasmid_cols
        + snpeff_cols
        + mic_cols
        + protein_cols
}

# =========================
# Cross-validation
# =========================

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

results = []

for model_name, feature_cols in feature_sets.items():

    feature_cols = [
        c for c in sorted(set(feature_cols))
        if c in df.columns
        and c not in exclude_cols
    ]

    X = df[feature_cols].copy()

    for col in X.columns:
        X[col] = pd.to_numeric(
            X[col],
            errors="coerce"
        ).fillna(0)

    scores = []

    print("\nRunning:", model_name)
    print("Feature count:", len(feature_cols))

    for train_idx, test_idx in cv.split(X, y):

        X_train = X.iloc[train_idx]
        X_test = X.iloc[test_idx]

        y_train = y.iloc[train_idx]
        y_test = y.iloc[test_idx]

        model = RandomForestClassifier(
            n_estimators=500,
            random_state=42,
            n_jobs=-1
        )

        model.fit(
            X_train,
            y_train
        )

        pred = model.predict(
            X_test
        )

        acc = accuracy_score(
            y_test,
            pred
        )

        scores.append(acc)

    results.append({
        "Model": model_name,
        "Feature_count": len(feature_cols),
        "CV_mean": np.mean(scores),
        "CV_std": np.std(scores),
        "Scores": scores
    })

# =========================
# Results
# =========================

results_df = pd.DataFrame(results)

results_df.to_csv(
    "protein_layer_comparison.csv",
    index=False
)

print("\nProtein layer comparison:")
print(results_df)

print("\nSaved:")
print("protein_layer_comparison.csv")