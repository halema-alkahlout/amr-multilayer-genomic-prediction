import pandas as pd

# =========================
# Load master dataset
# =========================

master = pd.read_csv(
    "master_clinical_feature_matrix_mlst_mic.csv",
    dtype=str
)

# =========================
# Load filtered MOB-suite
# =========================

mob = pd.read_csv(
    "mobsuite_1000_feature_matrix_filtered.csv"
)

print("Master:", master.shape)
print("MOB:", mob.shape)

# =========================
# Merge
# =========================

merged = master.merge(
    mob,
    on="Assembly",
    how="left"
)

# =========================
# Fill MOB missing values
# =========================

mob_cols = [
    c for c in mob.columns
    if c != "Assembly"
]

for col in mob_cols:
    merged[col] = merged[col].fillna(0)

# =========================
# Summary
# =========================

print("\nMerged shape:")
print(merged.shape)

print("\nMOB feature columns:")
print(len(mob_cols))

print("\nMOB feature count summary:")

if "MOB_feature_count" in merged.columns:
    print(
        pd.to_numeric(
            merged["MOB_feature_count"],
            errors="coerce"
        ).describe()
    )

# =========================
# Save
# =========================

merged.to_csv(
    "master_clinical_feature_matrix_mlst_mic_mob.csv",
    index=False
)

print("\nSaved:")
print("master_clinical_feature_matrix_mlst_mic_mob.csv")