import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import (
    train_test_split,
    StratifiedKFold,
    cross_val_score
)
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix
)

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "balanced_200_with_snpeff_impact.csv"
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
    "Scheme",
    "ST",
    "MLST_QC_warning"
]

X = df.drop(
    columns=[c for c in drop_cols if c in df.columns]
)

X = X.apply(pd.to_numeric, errors="coerce").fillna(0)

print("Feature matrix:", X.shape)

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
# Model
# =========================

model = RandomForestClassifier(
    n_estimators=500,
    random_state=42,
    class_weight="balanced",
    n_jobs=-1
)

# =========================
# Train
# =========================

model.fit(X_train, y_train)

# =========================
# Predict
# =========================

pred = model.predict(X_test)

acc = accuracy_score(y_test, pred)

print("\nAccuracy:")
print(acc)

print("\nClassification report:")
print(classification_report(y_test, pred))

print("\nConfusion matrix:")
print(confusion_matrix(y_test, pred))

# =========================
# Cross-validation
# =========================

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

cv_scores = cross_val_score(
    model,
    X,
    y,
    cv=cv,
    scoring="accuracy",
    n_jobs=-1
)

print("\nCross-validation accuracies:")
print(cv_scores)

print("\nMean CV accuracy:")
print(cv_scores.mean())

print("\nStd deviation:")
print(cv_scores.std())

# =========================
# Feature importance
# =========================

importance = pd.DataFrame({
    "Feature": X.columns,
    "Importance": model.feature_importances_
})

importance = importance.sort_values(
    by="Importance",
    ascending=False
)

print("\nTop 40 features:")
print(importance.head(40))

importance.to_csv(
    "snpeff_impact_feature_importance.csv",
    index=False
)

print("\nSaved: snpeff_impact_feature_importance.csv")