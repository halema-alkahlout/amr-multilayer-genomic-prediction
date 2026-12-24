import pandas as pd
import numpy as np
import joblib

from sklearn.ensemble import RandomForestClassifier
from sklearn.calibration import CalibratedClassifierCV
from sklearn.model_selection import train_test_split
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
    brier_score_loss,
    log_loss
)

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "master_clinical_feature_matrix_mlst_clean.csv"
)

print("Dataset:", df.shape)

# =========================
# Label
# =========================

y = df["Ampicillin_label"]

# Convert labels to binary for calibration metrics
# R = 1, S = 0
y_binary = y.map({
    "S": 0,
    "R": 1
})

# =========================
# Drop metadata / leakage columns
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

print("Feature matrix:", X.shape)

# =========================
# Train / test split
# =========================

X_train, X_test, y_train, y_test, yb_train, yb_test = train_test_split(
    X,
    y,
    y_binary,
    test_size=0.2,
    random_state=42,
    stratify=y
)

# =========================
# Base Random Forest
# =========================

base_model = RandomForestClassifier(
    n_estimators=1000,
    random_state=42,
    class_weight="balanced",
    max_features="sqrt",
    n_jobs=-1
)

base_model.fit(
    X_train,
    y_train
)

base_pred = base_model.predict(
    X_test
)

base_proba = base_model.predict_proba(
    X_test
)

# probability of R
r_index = list(base_model.classes_).index("R")
base_r_proba = base_proba[:, r_index]

# =========================
# Calibrated model
# =========================

calibrated_model = CalibratedClassifierCV(
    estimator=RandomForestClassifier(
        n_estimators=1000,
        random_state=42,
        class_weight="balanced",
        max_features="sqrt",
        n_jobs=-1
    ),
    method="isotonic",
    cv=5
)

calibrated_model.fit(
    X_train,
    y_train
)

cal_pred = calibrated_model.predict(
    X_test
)

cal_proba = calibrated_model.predict_proba(
    X_test
)

cal_r_index = list(calibrated_model.classes_).index("R")
cal_r_proba = cal_proba[:, cal_r_index]

# =========================
# Metrics
# =========================

print("\n====================")
print("BASE RANDOM FOREST")
print("====================")

print("\nAccuracy:")
print(accuracy_score(y_test, base_pred))

print("\nClassification report:")
print(classification_report(y_test, base_pred))

print("\nConfusion matrix:")
print(confusion_matrix(y_test, base_pred))

print("\nBrier score:")
print(brier_score_loss(yb_test, base_r_proba))

print("\nLog loss:")
print(log_loss(y_test, base_proba, labels=base_model.classes_))

print("\n====================")
print("CALIBRATED MODEL")
print("====================")

print("\nAccuracy:")
print(accuracy_score(y_test, cal_pred))

print("\nClassification report:")
print(classification_report(y_test, cal_pred))

print("\nConfusion matrix:")
print(confusion_matrix(y_test, cal_pred))

print("\nBrier score:")
print(brier_score_loss(yb_test, cal_r_proba))

print("\nLog loss:")
print(log_loss(y_test, cal_proba, labels=calibrated_model.classes_))

# =========================
# Confidence table
# =========================

results = pd.DataFrame({
    "True_label": y_test.values,
    "Base_prediction": base_pred,
    "Base_R_probability": base_r_proba,
    "Calibrated_prediction": cal_pred,
    "Calibrated_R_probability": cal_r_proba
})

results["Calibrated_confidence"] = np.where(
    results["Calibrated_prediction"] == "R",
    results["Calibrated_R_probability"],
    1 - results["Calibrated_R_probability"]
)

def warning_from_confidence(conf):
    if conf >= 0.90:
        return "HIGH CONFIDENCE"
    elif conf >= 0.75:
        return "MEDIUM CONFIDENCE - interpret with caution"
    else:
        return "LOW CONFIDENCE - recommend AST/MIC confirmation"

results["Clinical_confidence_warning"] = results[
    "Calibrated_confidence"
].apply(warning_from_confidence)

results["Correct"] = (
    results["True_label"] == results["Calibrated_prediction"]
)

print("\nConfidence warning counts:")
print(results["Clinical_confidence_warning"].value_counts())

print("\nAccuracy by warning group:")
print(
    results.groupby("Clinical_confidence_warning")["Correct"]
    .mean()
)

# =========================
# Save outputs
# =========================

results.to_csv(
    "calibrated_confidence_predictions.csv",
    index=False
)

joblib.dump(
    calibrated_model,
    "calibrated_amr_model.pkl"
)

joblib.dump(
    list(X.columns),
    "calibrated_model_feature_order.pkl"
)

print("\nSaved:")
print("- calibrated_confidence_predictions.csv")
print("- calibrated_amr_model.pkl")
print("- calibrated_model_feature_order.pkl")