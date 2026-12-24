import pandas as pd
import numpy as np

from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics.pairwise import cosine_similarity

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
# Prediction confidence
# =========================

preds = model.predict(X_test)

probs = model.predict_proba(X_test)

confidences = probs.max(axis=1)

# =========================
# Rare-genome similarity
# =========================

train_matrix = X_train.values

results = []

for i in range(len(X_test)):

    test_vector = X_test.iloc[i].values.reshape(1, -1)

    similarities = cosine_similarity(
        test_vector,
        train_matrix
    )[0]

    max_similarity = similarities.max()

    if max_similarity >= 0.95:
        rarity = "Common / familiar"

    elif max_similarity >= 0.80:
        rarity = "Moderately unusual"

    else:
        rarity = "Rare / out-of-distribution"

    results.append({
        "True_label": y_test.iloc[i],
        "Predicted_label": preds[i],
        "Confidence": confidences[i],
        "Max_similarity_to_training": max_similarity,
        "Genome_rarity_status": rarity
    })

results = pd.DataFrame(results)

print("\nGenome rarity counts:")
print(results["Genome_rarity_status"].value_counts())

print("\nLowest-similarity genomes:")
print(
    results.sort_values(
        "Max_similarity_to_training"
    ).head(20)
)

results.to_csv(
    "rare_genome_detection_results.csv",
    index=False
)

print("\nSaved: rare_genome_detection_results.csv")