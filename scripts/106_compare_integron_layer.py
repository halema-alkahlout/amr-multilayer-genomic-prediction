import pandas as pd
import numpy as np

from sklearn.model_selection import StratifiedKFold
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score

# =========================
# Files
# =========================

BASE_FILE = "master_clinical_feature_matrix_mlst_mic_protein_v2.csv"
INTEGRON_FILE = "integronfinder_1000_feature_matrix.csv"

# =========================
# Load
# =========================

base = pd.read_csv(BASE_FILE, low_memory=False)
integron = pd.read_csv(INTEGRON_FILE, low_memory=False)

print("Base:", base.shape)
print("Integron:", integron.shape)

# =========================
# Merge
# =========================

df = base.merge(
    integron,
    on="Assembly",
    how="left"
)

integron_cols = [
    c for c in integron.columns
    if c != "Assembly"
]

df[integron_cols] = df[integron_cols].fillna(0)

print("Merged:", df.shape)

# =========================
# Column groups
# =========================

amrfinder_cols = [c for c in df.columns if c.startswith("AMRFinder_")]
plasmid_cols = [c for c in df.columns if c.startswith("Plasmid_")]
snpeff_cols = [c for c in df.columns if c.startswith("Gene_")]
protein_v2_cols = [c for c in df.columns if c.startswith("ProteinV2_")]
integron_cols = [c for c in df.columns if c.startswith("Integron_")]

mic_cols = [
    c for c in df.columns
    if c in ["MIC_available", "MIC_borderline_flag"]
]

exclude_cols = {
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "Scheme",
    "ST",
    "MLST_QC_warning",
    "MIC_mg_L",
    "MIC_category"
}

feature_sets = {
    "AMRFinder_only":
        amrfinder_cols,

    "AMRFinder_Plasmid_SnpEff_MIC":
        amrfinder_cols + plasmid_cols + snpeff_cols + mic_cols,

    "ProteinV2_branch":
        amrfinder_cols + plasmid_cols + snpeff_cols + mic_cols + protein_v2_cols,

    "ProteinV2_plus_Integron":
        amrfinder_cols + plasmid_cols + snpeff_cols + mic_cols + protein_v2_cols + integron_cols,
}

# =========================
# ML setup
# =========================

y = df["Ampicillin_label"]

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

results = []

# =========================
# Run comparisons
# =========================

for name, cols in feature_sets.items():

    cols = [
        c for c in sorted(set(cols))
        if c in df.columns and c not in exclude_cols
    ]

    X = df[cols].copy()

    for col in X.columns:
        X[col] = pd.to_numeric(
            X[col],
            errors="coerce"
        ).fillna(0)

    scores = []

    print("\nRunning:", name)
    print("Feature count:", len(cols))

    for train_idx, test_idx in cv.split(X, y):

        model = RandomForestClassifier(
            n_estimators=500,
            random_state=42,
            n_jobs=-1
        )

        model.fit(X.iloc[train_idx], y.iloc[train_idx])
        pred = model.predict(X.iloc[test_idx])

        scores.append(
            accuracy_score(y.iloc[test_idx], pred)
        )

    results.append({
        "Model": name,
        "Feature_count": len(cols),
        "CV_mean": np.mean(scores),
        "CV_std": np.std(scores),
        "Scores": scores
    })

# =========================
# Save
# =========================

results_df = pd.DataFrame(results)

results_df.to_csv(
    "integron_layer_comparison.csv",
    index=False
)

print("\nIntegron layer comparison:")
print(results_df)

print("\nSaved:")
print("integron_layer_comparison.csv")