import pandas as pd
import joblib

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

print("Feature matrix:", X.shape)

# =========================
# Train final model
# =========================

model = RandomForestClassifier(
    n_estimators=1000,
    random_state=42,
    class_weight="balanced",
    max_features="sqrt",
    n_jobs=-1
)

model.fit(X, y)

# =========================
# Save model
# =========================

joblib.dump(
    model,
    "final_amr_ai_model.pkl"
)

# =========================
# Save feature order
# =========================

joblib.dump(
    list(X.columns),
    "final_model_feature_order.pkl"
)

print("\nSaved:")
print("- final_amr_ai_model.pkl")
print("- final_model_feature_order.pkl")