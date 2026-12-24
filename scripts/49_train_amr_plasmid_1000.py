import pandas as pd

from sklearn.model_selection import (
    train_test_split,
    StratifiedKFold,
    cross_val_score
)

from sklearn.ensemble import RandomForestClassifier

from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix
)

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

# =========================
# Remove metadata columns
# =========================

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

print("Feature matrix:", X.shape)

print("\nLabel counts:")
print(y.value_counts())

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
# Random Forest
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

y_pred = model.predict(X_test)

print("\nAccuracy:")
print(accuracy_score(y_test, y_pred))

print("\nClassification report:")
print(classification_report(y_test, y_pred))

print("\nConfusion matrix:")
print(confusion_matrix(y_test, y_pred))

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
    scoring="accuracy",
    n_jobs=-1
)

print("\nCross-validation accuracies:")
print(scores)

print("\nMean CV accuracy:")
print(scores.mean())

print("\nStd deviation:")
print(scores.std())

# =========================
# Feature importance
# =========================

importances = pd.DataFrame({
    "Feature": X.columns,
    "Importance": model.feature_importances_
})

importances = importances.sort_values(
    "Importance",
    ascending=False
)

print("\nTop 50 features:")
print(importances.head(50))

importances.to_csv(
    "amr_plasmid_1000_feature_importance.csv",
    index=False
)

print("\nSaved: amr_plasmid_1000_feature_importance.csv")