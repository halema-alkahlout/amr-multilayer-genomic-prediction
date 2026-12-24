import pandas as pd
import re
from collections import Counter

# =========================
# 1. Load dataset
# =========================
input_file = "ecoli_ampicillin_qc.csv"

df = pd.read_csv(input_file, dtype=str)

print("Input shape:", df.shape)

df["AMR genotypes core"] = df["AMR genotypes core"].fillna("")


# =========================
# 2. Extract POINT mutations
# =========================
point_mutations = []

for text in df["AMR genotypes core"]:

    genes = str(text).split(",")

    for gene in genes:

        gene = gene.strip()

        if "=POINT" in gene.upper():
            point_mutations.append(gene)


# =========================
# 3. Count mutation frequencies
# =========================
mutation_counts = Counter(point_mutations)

mutation_df = pd.DataFrame(
    mutation_counts.items(),
    columns=["Mutation", "Count"]
)

mutation_df = mutation_df.sort_values(
    by="Count",
    ascending=False
)

print("\nTop point mutations:")
print(mutation_df.head(30))


# =========================
# 4. Keep important mutations
# =========================
important_mutations = mutation_df[
    mutation_df["Count"] >= 5
]["Mutation"].tolist()

print(f"\nImportant mutations kept: {len(important_mutations)}")


# =========================
# 5. Create mutation feature columns
# =========================
for mutation in important_mutations:

    df[mutation] = df["AMR genotypes core"].str.contains(
        re.escape(mutation),
        case=False,
        regex=True
    ).astype(int)


# =========================
# 6. Build feature matrix
# =========================
feature_columns = [
    "Isolate",
    "Ampicillin_label"
] + important_mutations

mutation_features = df[feature_columns].copy()


# =========================
# 7. Save outputs
# =========================
mutation_df.to_csv(
    "point_mutation_frequency_table.csv",
    index=False
)

mutation_features.to_csv(
    "point_mutation_features.csv",
    index=False
)

print("\nSaved:")
print("- point_mutation_frequency_table.csv")
print("- point_mutation_features.csv")

print("\nMutation feature table shape:")
print(mutation_features.shape)