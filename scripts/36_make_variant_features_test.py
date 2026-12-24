import pandas as pd

# =========================
# Load target variants
# =========================

df = pd.read_csv("target_region_variants_test.csv")

# =========================
# Create feature names
# =========================

df["Feature"] = (
    "Variant_" +
    df["Region_name"].astype(str) + "_" +
    df["Position"].astype(str) + "_" +
    df["REF"].astype(str) + "_" +
    df["ALT"].astype(str)
)

# =========================
# Create binary matrix
# =========================

df["Value"] = 1

matrix = df.pivot_table(
    index=None,
    columns="Feature",
    values="Value",
    fill_value=0
)

# one genome row
matrix.index = ["GCA_000770275.1"]

matrix.reset_index(inplace=True)

matrix.rename(
    columns={"index": "Assembly"},
    inplace=True
)

# =========================
# Save
# =========================

matrix.to_csv(
    "variant_feature_matrix_test.csv",
    index=False
)

print("Variant feature matrix shape:")
print(matrix.shape)

print("\nFirst feature columns:")
print(matrix.columns[:20])

print("\nSaved: variant_feature_matrix_test.csv")