import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import (
    StratifiedKFold,
    GroupKFold,
    cross_val_score
)

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "master_clinical_feature_matrix_mlst_clean.csv"
)

print("Dataset:", df.shape)

# =========================
# Labels and groups
# =========================

y = df["Ampicillin_label"]

groups = df["ST"].astype(str)

# =========================
# Remove non-feature columns
# =========================

drop_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "Scheme",
    "ST",
    "MLST_QC_warning"
]

X = df.drop(
    columns=[c for c in drop_cols if c in df.columns]
)

X = X.apply(
    pd.to_numeric,
    errors="coerce"
).fillna(0)

print("\nFeature matrix:", X.shape)

print("\nUnique ST count:")
print(groups.nunique())

print("\nTop ST counts:")
print(groups.value_counts().head(20))

# =========================
# Model
# =========================

model = RandomForestClassifier(
    n_estimators=1000,
    random_state=42,
    class_weight="balanced",
    max_features="sqrt",
    n_jobs=-1
)

# =========================
# Standard stratified CV
# =========================

standard_cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

standard_scores = cross_val_score(
    model,
    X,
    y,
    cv=standard_cv,
    scoring="accuracy",
    n_jobs=-1
)

print("\n=========================")
print("STANDARD STRATIFIED CV")
print("=========================")

print("Scores:")
print(standard_scores)

print("\nMean accuracy:")
print(standard_scores.mean())

print("\nStd:")
print(standard_scores.std())

# =========================
# Lineage-aware GroupKFold
# =========================

group_cv = GroupKFold(
    n_splits=5
)

group_scores = cross_val_score(
    model,
    X,
    y,
    cv=group_cv,
    groups=groups,
    scoring="accuracy",
    n_jobs=-1
)

print("\n=========================")
print("LINEAGE-AWARE GROUPKFOLD")
print("=========================")

print("Scores:")
print(group_scores)

print("\nMean accuracy:")
print(group_scores.mean())

print("\nStd:")
print(group_scores.std())

# =========================
# Compare
# =========================

summary = pd.DataFrame({
    "Validation_type": [
        "Standard Stratified CV",
        "Lineage-aware GroupKFold by ST"
    ],
    "Mean_accuracy": [
        standard_scores.mean(),
        group_scores.mean()
    ],
    "Std": [
        standard_scores.std(),
        group_scores.std()
    ]
})

print("\n=========================")
print("SUMMARY")
print("=========================")

print(summary)

# =========================
# Save
# =========================

summary.to_csv(
    "lineage_aware_validation_1000_summary.csv",
    index=False
)

print("\nSaved: lineage_aware_validation_1000_summary.csv")