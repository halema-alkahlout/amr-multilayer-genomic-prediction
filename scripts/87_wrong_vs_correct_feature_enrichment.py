import pandas as pd
from sklearn.model_selection import train_test_split

# =========================
# Load data
# =========================

master = pd.read_csv(
    "master_clinical_feature_matrix_mlst_mic.csv",
    dtype=str
)

pred = pd.read_csv(
    "calibrated_confidence_predictions.csv"
)

# =========================
# Recreate same test split
# =========================

y = master["Ampicillin_label"]

train_df, test_df = train_test_split(
    master,
    test_size=0.2,
    random_state=42,
    stratify=y
)

test_df = test_df.reset_index(drop=True)
pred = pred.reset_index(drop=True)

combined = pd.concat(
    [test_df, pred],
    axis=1
)

combined["Correct"] = (
    combined["True_label"] ==
    combined["Calibrated_prediction"]
)

print("Combined test set:", combined.shape)
print("\nCorrect counts:")
print(combined["Correct"].value_counts())

# =========================
# Feature columns
# =========================

feature_cols = [
    c for c in master.columns
    if (
        c.startswith("AMRFinder_")
        or c.startswith("Plasmid_")
        or c.startswith("Gene_")
    )
]

feature_cols = [
    c for c in feature_cols
    if not c.endswith("_feature_count")
]

# Convert features to numeric
for col in feature_cols:
    combined[col] = pd.to_numeric(
        combined[col],
        errors="coerce"
    ).fillna(0)

wrong = combined[combined["Correct"] == False]
correct = combined[combined["Correct"] == True]

# =========================
# Compare feature prevalence
# =========================

rows = []

for col in feature_cols:

    wrong_rate = wrong[col].mean()
    correct_rate = correct[col].mean()

    enrichment = wrong_rate - correct_rate

    rows.append({
        "Feature": col,
        "Wrong_prediction_rate": wrong_rate,
        "Correct_prediction_rate": correct_rate,
        "Difference_wrong_minus_correct": enrichment,
        "Wrong_count": int(wrong[col].sum()),
        "Correct_count": int(correct[col].sum())
    })

enrichment_df = pd.DataFrame(rows)

enrichment_df = enrichment_df.sort_values(
    by="Difference_wrong_minus_correct",
    ascending=False
)

# =========================
# Print results
# =========================

print("\nTop features enriched in WRONG predictions:")
print(enrichment_df.head(30))

print("\nTop features enriched in CORRECT predictions:")
print(
    enrichment_df.sort_values(
        by="Difference_wrong_minus_correct",
        ascending=True
    ).head(30)
)

# =========================
# Save
# =========================

enrichment_df.to_csv(
    "wrong_vs_correct_feature_enrichment.csv",
    index=False
)

print("\nSaved: wrong_vs_correct_feature_enrichment.csv")