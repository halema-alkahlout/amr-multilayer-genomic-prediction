import pandas as pd

# =========================
# Load MIC-enhanced master dataset
# =========================

master = pd.read_csv(
    "master_clinical_feature_matrix_mlst_mic.csv",
    dtype=str
)

# =========================
# Load calibrated prediction results
# =========================

pred = pd.read_csv(
    "calibrated_confidence_predictions.csv"
)

print("Master MIC dataset:", master.shape)
print("Prediction table:", pred.shape)

# =========================
# We need the same test split order used in script 80
# Recreate test isolate list using same split
# =========================

from sklearn.model_selection import train_test_split

y = master["Ampicillin_label"]

train_df, test_df = train_test_split(
    master,
    test_size=0.2,
    random_state=42,
    stratify=y
)

test_df = test_df.reset_index(drop=True)
pred = pred.reset_index(drop=True)

# =========================
# Merge test metadata with predictions
# =========================

combined = pd.concat(
    [
        test_df[
            [
                "Isolate",
                "Assembly",
                "Ampicillin_label",
                "MIC_mg_L",
                "MIC_category",
                "MIC_available",
                "MIC_borderline_flag"
            ]
        ],
        pred
    ],
    axis=1
)

# =========================
# Correctness
# =========================

combined["Correct"] = (
    combined["True_label"] ==
    combined["Calibrated_prediction"]
)

# =========================
# Summaries
# =========================

print("\nMIC category counts in test set:")
print(combined["MIC_category"].value_counts())

print("\nAccuracy by MIC category:")
print(
    combined.groupby("MIC_category")["Correct"]
    .agg(["count", "mean"])
)

print("\nClinical warning by MIC category:")
print(
    pd.crosstab(
        combined["MIC_category"],
        combined["Clinical_confidence_warning"]
    )
)

print("\nIncorrect predictions:")
print(
    combined[
        combined["Correct"] == False
    ][
        [
            "Isolate",
            "True_label",
            "Calibrated_prediction",
            "Calibrated_confidence",
            "Clinical_confidence_warning",
            "MIC_mg_L",
            "MIC_category"
        ]
    ]
)

# =========================
# Save
# =========================

combined.to_csv(
    "mic_vs_ai_error_analysis.csv",
    index=False
)

print("\nSaved: mic_vs_ai_error_analysis.csv")