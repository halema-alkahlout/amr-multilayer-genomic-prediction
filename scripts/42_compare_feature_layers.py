import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.metrics import accuracy_score
from sklearn.model_selection import train_test_split

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "balanced_200_filtered_variant_dataset.csv"
)

print("Dataset shape:", df.shape)

y = df["Ampicillin_label"]

# =========================
# Define feature groups
# =========================

amr_cols = [
    c for c in df.columns
    if c.startswith("AMRFinder_")
]

plasmid_cols = [
    c for c in df.columns
    if c.startswith("Plasmid_")
]

variant_cols = [
    c for c in df.columns
    if c.startswith("Variant_")
]

# =========================
# Model groups
# =========================

feature_sets = {
    "AMRFinder_only": amr_cols,

    "Plasmid_only": plasmid_cols,

    "Variant_only": variant_cols,

    "AMRFinder_Plasmid":
        amr_cols + plasmid_cols,

    "Full_multilayer":
        amr_cols + plasmid_cols + variant_cols
}

results = []

# =========================
# Train/evaluate each
# =========================

for name, cols in feature_sets.items():

    print(f"\n====================")
    print(name)
    print("====================")

    X = df[cols]

    print("Features:", X.shape[1])

    X_train, X_test, y_train, y_test = train_test_split(
        X,
        y,
        test_size=0.2,
        random_state=42,
        stratify=y
    )

    model = RandomForestClassifier(
        n_estimators=500,
        random_state=42,
        class_weight="balanced",
        max_features="sqrt"
    )

    model.fit(X_train, y_train)

    y_pred = model.predict(X_test)

    test_acc = accuracy_score(y_test, y_pred)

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
        scoring="accuracy"
    )

    mean_cv = cv_scores.mean()
    std_cv = cv_scores.std()

    print("Test accuracy:", test_acc)
    print("CV mean:", mean_cv)
    print("CV std:", std_cv)

    results.append({
        "Model": name,
        "Feature_count": X.shape[1],
        "Test_accuracy": test_acc,
        "CV_mean_accuracy": mean_cv,
        "CV_std": std_cv
    })

# =========================
# Final summary
# =========================

results = pd.DataFrame(results)

results = results.sort_values(
    "CV_mean_accuracy",
    ascending=False
)

print("\n====================")
print("FINAL COMPARISON")
print("====================")

print(results)

results.to_csv(
    "feature_layer_comparison.csv",
    index=False
)

print("\nSaved: feature_layer_comparison.csv")