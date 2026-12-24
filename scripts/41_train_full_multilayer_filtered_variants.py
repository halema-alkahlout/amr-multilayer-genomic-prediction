import pandas as pd
from sklearn.model_selection import train_test_split, StratifiedKFold, cross_val_score
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import classification_report, confusion_matrix, accuracy_score

df = pd.read_csv("balanced_200_filtered_variant_dataset.csv")

print("Dataset shape:", df.shape)

y = df["Ampicillin_label"]

drop_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "Scheme",
    "ST",
    "MLST_QC_warning",
    "AMRFinder_feature_count",
    "Plasmid_feature_count",
    "Target_variant_feature_count"
]

X = df.drop(columns=[c for c in drop_cols if c in df.columns])

print("Feature matrix:", X.shape)
print("\nLabel counts:")
print(y.value_counts())

X_train, X_test, y_train, y_test = train_test_split(
    X, y,
    test_size=0.2,
    random_state=42,
    stratify=y
)

model = RandomForestClassifier(
    n_estimators=800,
    random_state=42,
    class_weight="balanced",
    max_features="sqrt"
)

model.fit(X_train, y_train)

y_pred = model.predict(X_test)

print("\nAccuracy:")
print(accuracy_score(y_test, y_pred))

print("\nClassification report:")
print(classification_report(y_test, y_pred))

print("\nConfusion matrix:")
print(confusion_matrix(y_test, y_pred))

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

importances = pd.DataFrame({
    "Feature": X.columns,
    "Importance": model.feature_importances_
}).sort_values("Importance", ascending=False)

print("\nTop 40 features:")
print(importances.head(40))

importances.to_csv(
    "full_multilayer_filtered_variant_feature_importance.csv",
    index=False
)

print("\nSaved: full_multilayer_filtered_variant_feature_importance.csv")