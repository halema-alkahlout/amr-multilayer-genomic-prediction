import pandas as pd
import numpy as np

from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "balanced_1000_amr_plasmid_dataset.csv"
)

# =========================
# Labels
# =========================

y = df["Ampicillin_label"]

drop_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "AMRFinder_feature_count",
    "Plasmid_feature_count"
]

X = df.drop(
    columns=[c for c in drop_cols if c in df.columns]
)

# =========================
# Train/test split
# =========================

X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.2,
    random_state=42,
    stratify=y
)

# =========================
# Train model
# =========================

model = RandomForestClassifier(
    n_estimators=1000,
    random_state=42,
    class_weight="balanced",
    max_features="sqrt",
    n_jobs=-1
)

model.fit(X_train, y_train)

# =========================
# Predictions
# =========================

preds = model.predict(X_test)

probs = model.predict_proba(X_test)

confidences = probs.max(axis=1)

# =========================
# Global importances
# =========================

importances = pd.Series(
    model.feature_importances_,
    index=X.columns
)

# =========================
# Build explanations
# =========================

explanations = []

for i in range(len(X_test)):

    row = X_test.iloc[i]

    present_features = row[row == 1].index.tolist()

    if len(present_features) == 0:
        top_features = []

    else:

        feature_scores = {
            feat: importances[feat]
            for feat in present_features
        }

        top_features = sorted(
            feature_scores.items(),
            key=lambda x: x[1],
            reverse=True
        )[:5]

    top_feature_names = [
        x[0]
        for x in top_features
    ]

    explanations.append({
        "True_label": y_test.iloc[i],
        "Predicted_label": preds[i],
        "Confidence": confidences[i],
        "Top_features": "; ".join(top_feature_names)
    })

results = pd.DataFrame(explanations)

print("\nFirst prediction explanations:\n")

print(results.head(20))

results.to_csv(
    "prediction_explanations.csv",
    index=False
)

print("\nSaved: prediction_explanations.csv")