import pandas as pd
import numpy as np

# =========================
# Load calibrated confidence predictions
# =========================

conf = pd.read_csv(
    "calibrated_confidence_predictions.csv"
)

print("Confidence table:", conf.shape)

# =========================
# Load rare/OOD warning table if available
# =========================

try:
    rarity = pd.read_csv(
        "final_confidence_rarity_warnings.csv"
    )

    print("Rarity/OOD table:", rarity.shape)

    use_rarity = True

except FileNotFoundError:
    print("No rarity/OOD table found. Continuing without rarity layer.")
    rarity = None
    use_rarity = False

# =========================
# Build base clinical table
# =========================

clinical = conf.copy()

# =========================
# Add prediction correctness label if true label available
# =========================

if "True_label" in clinical.columns:
    clinical["Correct"] = (
        clinical["True_label"] ==
        clinical["Calibrated_prediction"]
    )

# =========================
# Add OOD / rarity warning
# =========================

if use_rarity:

    # Align by row order because both files came from same held-out test split style
    min_len = min(len(clinical), len(rarity))

    clinical = clinical.iloc[:min_len].copy()
    rarity = rarity.iloc[:min_len].copy()

    if "Genome_rarity_status" in rarity.columns:
        clinical["Genome_rarity_status"] = rarity["Genome_rarity_status"].values

    if "Final_AI_warning" in rarity.columns:
        clinical["OOD_warning"] = rarity["Final_AI_warning"].values

    elif "Clinical_warning" in rarity.columns:
        clinical["OOD_warning"] = rarity["Clinical_warning"].values

    else:
        clinical["OOD_warning"] = "No OOD warning available"

else:

    clinical["Genome_rarity_status"] = "Not evaluated"
    clinical["OOD_warning"] = "Not evaluated"

# =========================
# Final hospital recommendation logic
# =========================

def final_recommendation(row):

    confidence_warning = str(
        row.get("Clinical_confidence_warning", "")
    )

    ood_warning = str(
        row.get("OOD_warning", "")
    )

    rarity_status = str(
        row.get("Genome_rarity_status", "")
    )

    if (
        "LOW CONFIDENCE" in confidence_warning
        or "HIGH RISK" in ood_warning
        or "Rare" in rarity_status
        or "rare" in rarity_status
    ):
        return "DO NOT RELY ALONE - confirm with AST/MIC and manual review"

    if (
        "MEDIUM CONFIDENCE" in confidence_warning
        or "RARE GENOME" in ood_warning
    ):
        return "USE WITH CAUTION - recommend AST/MIC confirmation if clinically important"

    return "PREDICTION ACCEPTABLE AS AI SUPPORT - still follow clinical policy"

clinical["Final_hospital_recommendation"] = clinical.apply(
    final_recommendation,
    axis=1
)

# =========================
# Select useful output columns
# =========================

preferred_cols = [
    "True_label",
    "Calibrated_prediction",
    "Calibrated_R_probability",
    "Calibrated_confidence",
    "Clinical_confidence_warning",
    "Genome_rarity_status",
    "OOD_warning",
    "Final_hospital_recommendation",
    "Correct"
]

existing_cols = [
    c for c in preferred_cols
    if c in clinical.columns
]

clinical_final = clinical[existing_cols].copy()

# =========================
# Summary
# =========================

print("\nFinal hospital recommendation counts:")
print(
    clinical_final["Final_hospital_recommendation"]
    .value_counts()
)

if "Correct" in clinical_final.columns:
    print("\nAccuracy by final recommendation:")
    print(
        clinical_final.groupby(
            "Final_hospital_recommendation"
        )["Correct"].mean()
    )

# =========================
# Save
# =========================

clinical_final.to_csv(
    "final_clinical_safety_table.csv",
    index=False
)

print("\nSaved: final_clinical_safety_table.csv")