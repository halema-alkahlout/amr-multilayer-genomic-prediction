import pandas as pd

df = pd.read_csv(
    "resistance_gene_high_impact_mutations.csv"
)

# =========================
# Build feature names
# =========================

df["Feature"] = (
    "Gene_" +
    df["Gene"].astype(str) +
    "_has_" +
    df["Effect"].astype(str)
)

# =========================
# Unique feature list
# =========================

features = sorted(
    df["Feature"].unique()
)

print("\nMutation-impact features:\n")

for feat in features:
    print(feat)

# =========================
# Build one-row matrix
# =========================

feature_dict = {
    feat: 0
    for feat in features
}

for feat in df["Feature"]:
    feature_dict[feat] = 1

matrix = pd.DataFrame([feature_dict])

print("\nFeature matrix shape:")
print(matrix.shape)

print("\nMatrix preview:")
print(matrix.iloc[:, :20])

matrix.to_csv(
    "mutation_impact_feature_matrix_test.csv",
    index=False
)

print("\nSaved: mutation_impact_feature_matrix_test.csv")