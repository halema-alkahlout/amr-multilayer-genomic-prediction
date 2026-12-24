import pandas as pd

# =========================
# Load final 1000-genome dataset
# =========================

df = pd.read_csv(
    "balanced_1000_amr_plasmid_snpeff_dataset.csv"
)

print("Loaded dataset:", df.shape)

# =========================
# Identify column groups
# =========================

metadata_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label"
]

amr_cols = [
    c for c in df.columns
    if c.startswith("AMRFinder_")
]

plasmid_cols = [
    c for c in df.columns
    if c.startswith("Plasmid_")
]

snpeff_cols = [
    c for c in df.columns
    if c.startswith("Gene_")
]

count_cols = [
    c for c in df.columns
    if c.endswith("_feature_count")
]

# =========================
# Reorder columns cleanly
# =========================

final_cols = (
    metadata_cols
    + amr_cols
    + plasmid_cols
    + snpeff_cols
    + count_cols
)

# remove duplicates while preserving order
final_cols = list(dict.fromkeys(final_cols))

master = df[final_cols].copy()

# =========================
# Save matrix
# =========================

master.to_csv(
    "master_clinical_feature_matrix.csv",
    index=False
)

# =========================
# Save feature description file
# =========================

feature_info = []

for col in master.columns:

    if col in metadata_cols:
        feature_type = "Metadata / Label"

    elif col.startswith("AMRFinder_"):
        feature_type = "AMRFinder AMR gene / known mutation"

    elif col.startswith("Plasmid_"):
        feature_type = "PlasmidFinder plasmid replicon"

    elif col.startswith("Gene_"):
        feature_type = "SnpEff mutation-impact feature"

    elif col.endswith("_feature_count"):
        feature_type = "Feature count summary"

    else:
        feature_type = "Other"

    feature_info.append({
        "Feature": col,
        "Feature_type": feature_type
    })

feature_info = pd.DataFrame(feature_info)

feature_info.to_csv(
    "master_clinical_feature_description.csv",
    index=False
)

# =========================
# Summary
# =========================

print("\nSaved:")
print("- master_clinical_feature_matrix.csv")
print("- master_clinical_feature_description.csv")

print("\nFinal master matrix shape:")
print(master.shape)

print("\nFeature groups:")
print("AMRFinder features:", len(amr_cols))
print("Plasmid features:", len(plasmid_cols))
print("SnpEff impact features:", len(snpeff_cols))
print("Count summary columns:", len(count_cols))

print("\nLabel counts:")
print(master["Ampicillin_label"].value_counts())