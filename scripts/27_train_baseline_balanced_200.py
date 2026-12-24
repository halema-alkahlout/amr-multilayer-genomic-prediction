import pandas as pd
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import classification_report, confusion_matrix, accuracy_score

# Load dataset
df = pd.read_csv("balanced_200_multilayer_feature_table.csv")

print("Dataset shape:", df.shape)

# Labels
y = df["Ampicillin_label"]

# Drop non-feature columns
drop_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "AMRFinder_feature_count",
    "Plasmid_feature_count"
]

X = df.drop(columns=[c for c in drop_cols if c in df.columns])

print("Feature matrix:", X.shape)
print("Label counts:")
print(y.value_counts())

# Train/test split
X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.2,
    random_state=42,
    stratify=y
)

# Model
model = RandomForestClassifier(
    n_estimators=500,
    random_state=42,
    class_weight="balanced",
    max_depth=None
)

model.fit(X_train, y_train)

# Predict
y_pred = model.predict(X_test)

print("\nAccuracy:", accuracy_score(y_test, y_pred))

print("\nClassification report:")
print(classification_report(y_test, y_pred))

print("\nConfusion matrix:")
print(confusion_matrix(y_test, y_pred))

# Feature importance
importances = pd.DataFrame({
    "Feature": X.columns,
    "Importance": model.feature_importances_
}).sort_values("Importance", ascending=False)

print("\nTop 30 important features:")
print(importances.head(30))

importances.to_csv("baseline_feature_importance.csv", index=False)

print("\nSaved: baseline_feature_importance.csv")