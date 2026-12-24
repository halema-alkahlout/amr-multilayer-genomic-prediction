import pandas as pd
import numpy as np

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupKFold, cross_val_score
from sklearn.model_selection import StratifiedKFold

# =========================
# Load 200-genome dataset
# =========================

df = pd.read_csv("balanced_200_with_snpeff_impact.csv")

print("Dataset:", df.shape)

# =========================
# Check MLST columns
# =========================

print("\nColumns related to MLST:")
print([c for c in df.columns if c in ["Scheme", "ST", "MLST_QC_warning"]])

# =========================
# Remove non-feature columns
# =========================

y = df["Ampicillin_label"]

groups = df["ST"].astype(str)

drop_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "Scheme",
    "ST",
    "MLST_QC_warning",
    "AMRFinder_feature_count",
    "Plasmid_feature_count",
    "Mutation_impact_feature_count"
]

X = df.drop(
    columns=[c for c in drop_cols if c in df.columns]
)

X = X.apply(pd.to_numeric, errors="coerce").fillna(0)

print("\nFeature matrix:", X.shape)
print("\nLabel counts:")
print(y.value_counts())

print("\nTop ST counts:")
print(groups.value_counts().head(20))

# =========================
# Standard stratified CV
# =========================

model = RandomForestClassifier(
    n_estimators=800,
    random_state=42,
    class_weight="balanced",
    max_features="sqrt",
    n_jobs=-1
)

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

print("\nStandard CV accuracy:")
print(standard_scores)
print("Mean:", standard_scores.mean())
print("Std:", standard_scores.std())

# =========================
# Lineage-aware GroupKFold
# =========================

unique_st_count = groups.nunique()

n_splits = min(5, unique_st_count)

group_cv = GroupKFold(
    n_splits=n_splits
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

print("\nLineage-aware GroupKFold CV accuracy:")
print(group_scores)
print("Mean:", group_scores.mean())
print("Std:", group_scores.std())

# =========================
# Save summary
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

summary.to_csv(
    "lineage_aware_validation_200_summary.csv",
    index=False
)

print("\nSaved: lineage_aware_validation_200_summary.csv")