import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score

# =========================
# Load dataset
# =========================

df = pd.read_csv("balanced_200_multilayer_feature_table.csv")

print("Dataset shape:", df.shape)

# Labels
y = df["Ampicillin_label"]

# Remove non-feature columns
drop_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "AMRFinder_feature_count",
    "Plasmid_feature_count"
]

X = df.drop(columns=[c for c in drop_cols if c in df.columns])

print("Feature matrix:", X.shape)

# =========================
# Model
# =========================

model = RandomForestClassifier(
    n_estimators=500,
    random_state=42,
    class_weight="balanced"
)

# =========================
# Cross-validation
# =========================

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

scores = cross_val_score(
    model,
    X,
    y,
    cv=cv,
    scoring="accuracy"
)

print("\nCross-validation accuracies:")
print(scores)

print("\nMean CV accuracy:")
print(scores.mean())

print("\nStd deviation:")
print(scores.std())