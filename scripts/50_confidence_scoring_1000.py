import pandas as pd
import numpy as np

from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "balanced_1000_amr_plasmid_dataset.csv"
)

print("Dataset shape:", df.shape)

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
# Split
# =========================

X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.2,
    random_state=42,
    stratify=y
)

# =========================
# Train RF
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
# Predict probabilities
# =========================

probs = model.predict_proba(X_test)

preds = model.predict(X_test)

# probability of predicted class
confidences = probs.max(axis=1)

# =========================
# Confidence categories
# =========================

def confidence_label(x):

    if x >= 0.95:
        return "Very High"

    elif x >= 0.85:
        return "High"

    elif x >= 0.70:
        return "Medium"

    else:
        return "Low"

confidence_labels = [
    confidence_label(x)
    for x in confidences
]

# =========================
# Results table
# =========================

results = pd.DataFrame({
    "True_label": y_test.values,
    "Predicted_label": preds,
    "Confidence_score": confidences,
    "Confidence_level": confidence_labels
})

results["Correct"] = (
    results["True_label"] ==
    results["Predicted_label"]
)

# =========================
# Accuracy
# =========================

acc = accuracy_score(y_test, preds)

print("\nAccuracy:", acc)

print("\nConfidence level counts:")
print(results["Confidence_level"].value_counts())

print("\nAccuracy by confidence level:")

for level in [
    "Very High",
    "High",
    "Medium",
    "Low"
]:

    subset = results[
        results["Confidence_level"] == level
    ]

    if len(subset) == 0:
        continue

    level_acc = subset["Correct"].mean()

    print(
        f"{level}: "
        f"{len(subset)} predictions | "
        f"accuracy={level_acc:.3f}"
    )

# =========================
# Lowest-confidence predictions
# =========================

print("\nLowest-confidence predictions:")

print(
    results.sort_values(
        "Confidence_score"
    ).head(20)
)

# =========================
# Save
# =========================

results.to_csv(
    "prediction_confidence_results.csv",
    index=False
)

print("\nSaved: prediction_confidence_results.csv")