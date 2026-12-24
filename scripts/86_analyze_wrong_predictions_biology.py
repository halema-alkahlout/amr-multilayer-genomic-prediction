import pandas as pd
from sklearn.model_selection import train_test_split

# =========================
# Load MIC-enhanced master dataset
# =========================

master = pd.read_csv(
    "master_clinical_feature_matrix_mlst_mic.csv",
    dtype=str
)

# =========================
# Load calibrated predictions
# =========================

pred = pd.read_csv(
    "calibrated_confidence_predictions.csv"
)

print("Master dataset:", master.shape)
print("Prediction table:", pred.shape)

# =========================
# Recreate same test split as calibrated model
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

# =========================
# Combine metadata + predictions
# =========================

combined = pd.concat(
    [
        test_df.reset_index(drop=True),
        pred
    ],
    axis=1
)

combined["Correct"] = (
    combined["True_label"] ==
    combined["Calibrated_prediction"]
)

wrong = combined[
    combined["Correct"] == False
].copy()

print("\nWrong predictions:", wrong.shape[0])

# =========================
# Feature groups
# =========================

amr_cols = [
    c for c in master.columns
    if c.startswith("AMRFinder_")
]

plasmid_cols = [
    c for c in master.columns
    if c.startswith("Plasmid_")
]

snpeff_cols = [
    c for c in master.columns
    if c.startswith("Gene_")
]

# remove count columns
amr_cols = [
    c for c in amr_cols
    if not c.endswith("_feature_count")
]

plasmid_cols = [
    c for c in plasmid_cols
    if not c.endswith("_feature_count")
]

snpeff_cols = [
    c for c in snpeff_cols
    if not c.endswith("_feature_count")
]

# =========================
# Extract present biological features
# =========================

def present_features(row, cols):
    present = []

    for col in cols:
        try:
            value = float(row[col])
        except:
            value = 0

        if value == 1:
            present.append(col)

    return "; ".join(present[:30])

wrong["Present_AMRFinder_features"] = wrong.apply(
    lambda row: present_features(row, amr_cols),
    axis=1
)

wrong["Present_Plasmid_features"] = wrong.apply(
    lambda row: present_features(row, plasmid_cols),
    axis=1
)

wrong["Present_SnpEff_features"] = wrong.apply(
    lambda row: present_features(row, snpeff_cols),
    axis=1
)

# =========================
# Output useful columns
# =========================

output_cols = [
    "Isolate",
    "Assembly",
    "True_label",
    "Calibrated_prediction",
    "Calibrated_confidence",
    "Clinical_confidence_warning",
    "MIC_mg_L",
    "MIC_category",
    "ST",
    "Present_AMRFinder_features",
    "Present_Plasmid_features",
    "Present_SnpEff_features"
]

output_cols = [
    c for c in output_cols
    if c in wrong.columns
]

wrong_report = wrong[output_cols].copy()

# =========================
# Print
# =========================

print("\nWrong prediction biological summary:")
print(wrong_report)

# =========================
# Save
# =========================

wrong_report.to_csv(
    "wrong_predictions_biology_report.csv",
    index=False
)

print("\nSaved: wrong_predictions_biology_report.csv")