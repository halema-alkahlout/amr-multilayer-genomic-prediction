import pandas as pd

input_file = "mlst_balanced_1000.tsv"
output_file = "mlst_balanced_1000_parsed.csv"

# =========================
# Read MLST TSV
# =========================

df = pd.read_csv(
    input_file,
    sep="\t",
    header=None,
    dtype=str
)

print("Raw MLST shape:", df.shape)

# =========================
# Standard mlst columns
# =========================

# Typical format:
# file scheme ST allele1 allele2 ...

base_cols = [
    "File",
    "Scheme",
    "ST"
]

extra_cols = [
    f"Allele_{i}"
    for i in range(df.shape[1] - 3)
]

df.columns = base_cols + extra_cols

# =========================
# Extract assembly name
# =========================

df["Assembly"] = (
    df["File"]
    .str.extract(r"(GCA_[^/]+)")
)

# =========================
# QC warning flag
# =========================

df["MLST_QC_warning"] = "None"

df.loc[
    df["ST"].isna() |
    (df["ST"] == "-"),
    "MLST_QC_warning"
] = "Missing_ST"

# =========================
# Summary
# =========================

print("\nTop ST counts:")
print(df["ST"].value_counts().head(20))

print("\nUnique ST count:")
print(df["ST"].nunique())

print("\nQC warnings:")
print(df["MLST_QC_warning"].value_counts())

# =========================
# Save
# =========================

df.to_csv(
    output_file,
    index=False
)

print("\nSaved:", output_file)