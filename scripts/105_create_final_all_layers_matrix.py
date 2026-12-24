import pandas as pd

# =========================
# Input files
# =========================

MOB_MASTER = "master_clinical_feature_matrix_mlst_mic_mob.csv"
PROTEIN_V2 = "master_clinical_feature_matrix_mlst_mic_protein_v2.csv"
INTEGRON = "integronfinder_1000_feature_matrix.csv"

OUTPUT = "master_final_feature_matrix_1000_all_layers.csv"

# =========================
# Load files
# =========================

mob = pd.read_csv(MOB_MASTER)
protein = pd.read_csv(PROTEIN_V2)
integron = pd.read_csv(INTEGRON)

print("MOB master:", mob.shape)
print("Protein V2:", protein.shape)
print("Integron:", integron.shape)

# =========================
# Validate rows / assemblies
# =========================

for name, df in [
    ("MOB master", mob),
    ("Protein V2", protein),
    ("Integron", integron)
]:
    if "Assembly" not in df.columns:
        raise ValueError(f"{name} is missing Assembly column")
    if df["Assembly"].duplicated().any():
        raise ValueError(f"{name} has duplicated Assembly values")

mob_set = set(mob["Assembly"])
protein_set = set(protein["Assembly"])
integron_set = set(integron["Assembly"])

print("\nAssembly matching:")
print("MOB vs Protein:", mob_set == protein_set)
print("MOB vs Integron:", mob_set == integron_set)

if mob_set != protein_set:
    raise ValueError("MOB and Protein V2 assemblies do not match")

if mob_set != integron_set:
    raise ValueError("MOB and Integron assemblies do not match")

# =========================
# Select only new Protein V2 columns
# =========================

mob_cols = set(mob.columns)

protein_new_cols = [
    c for c in protein.columns
    if c not in mob_cols and c != "Assembly"
]

integron_new_cols = [
    c for c in integron.columns
    if c != "Assembly"
]

print("\nColumns to add:")
print("Protein V2 new columns:", len(protein_new_cols))
print("Integron columns:", len(integron_new_cols))

# =========================
# Merge
# =========================

protein_add = protein[["Assembly"] + protein_new_cols].copy()
integron_add = integron[["Assembly"] + integron_new_cols].copy()

merged = mob.merge(
    protein_add,
    on="Assembly",
    how="left"
)

merged = merged.merge(
    integron_add,
    on="Assembly",
    how="left"
)

# =========================
# Fill missing numeric values
# =========================

feature_cols = [
    c for c in merged.columns
    if c not in ["Isolate", "Assembly", "Ampicillin_label"]
]

merged[feature_cols] = merged[feature_cols].fillna(0)

# =========================
# Final checks
# =========================

print("\nFinal merged matrix:", merged.shape)

print("\nLabel counts:")
print(merged["Ampicillin_label"].value_counts())

print("\nMissing values:")
print(merged.isna().sum().sort_values(ascending=False).head(10))

# Check duplicate columns
dupe_cols = merged.columns[merged.columns.duplicated()].tolist()
print("\nDuplicate columns:", len(dupe_cols))
if dupe_cols:
    print(dupe_cols[:20])
    raise ValueError("Duplicate columns found")

# =========================
# Save
# =========================

merged.to_csv(OUTPUT, index=False)

print("\nSaved:")
print(OUTPUT)

print("\nFeature count excluding ID/label:")
print(len(feature_cols))