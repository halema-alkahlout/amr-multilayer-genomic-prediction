import pandas as pd
from pathlib import Path

# =========================
# Input files
# =========================

INPUTS = {
    "clean_prediction_branch": "master_clinical_feature_matrix_mlst_mic_protein_v2.csv",
    "full_all_layers": "master_final_feature_matrix_1000_all_layers.csv",
}

# =========================
# Output folder
# =========================

out_dir = Path("cmpe_training_files")
out_dir.mkdir(exist_ok=True)

# =========================
# Columns not used as ML features
# =========================

drop_from_features = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "Scheme",
    "ST",
    "MLST_QC_warning",
    "MIC_category",
    "MIC_mg_L",
]

summary_rows = []

for label, file in INPUTS.items():

    print("\n==============================")
    print("Processing:", file)

    df = pd.read_csv(file, low_memory=False)

    print("Original shape:", df.shape)

    # Keep target separately
    if "Ampicillin_label" not in df.columns:
        raise ValueError(f"{file} has no Ampicillin_label column")

    # Drop only columns that exist
    actual_drop = [c for c in drop_from_features if c in df.columns]

    feature_df = df.drop(columns=actual_drop)

    # Convert all feature columns to numeric
    for c in feature_df.columns:
        feature_df[c] = pd.to_numeric(feature_df[c], errors="coerce").fillna(0)

    # Add label back at the end
    final_df = feature_df.copy()
    final_df["Ampicillin_label"] = df["Ampicillin_label"]

    # Save clean ML-ready version
    output_file = out_dir / f"{label}_ML_ready.csv"
    final_df.to_csv(output_file, index=False)

    print("Dropped columns:", actual_drop)
    print("ML-ready shape:", final_df.shape)
    print("Saved:", output_file)

    print("Label counts:")
    print(final_df["Ampicillin_label"].value_counts())

    summary_rows.append({
        "Matrix": label,
        "Input_file": file,
        "Original_rows": df.shape[0],
        "Original_columns": df.shape[1],
        "Dropped_columns": "; ".join(actual_drop),
        "ML_ready_columns": final_df.shape[1],
        "ML_features": final_df.shape[1] - 1,
        "Output_file": str(output_file),
    })

summary = pd.DataFrame(summary_rows)
summary_file = out_dir / "CMPE_training_matrix_summary.csv"
summary.to_csv(summary_file, index=False)

print("\n==============================")
print("SUMMARY")
print(summary)
print("\nSaved summary:", summary_file)