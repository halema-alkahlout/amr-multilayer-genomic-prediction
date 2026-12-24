import pandas as pd

df = pd.read_csv(
    "high_impact_mutation_annotations.csv"
)

target_genes = [
    "ompC",
    "ompF",
    "ampC",
    "ftsI",
    "marR",
    "acrR",
    "soxS",
    "rob",
    "acrA",
    "acrB",
    "tolC"
]

filtered = df[
    df["Gene"].isin(target_genes)
].copy()

print("\nFiltered resistance-gene mutations:\n")

print(filtered.head(50))

print("\nGene counts:")
print(filtered["Gene"].value_counts())

print("\nEffect counts:")
print(filtered["Effect"].value_counts())

filtered.to_csv(
    "resistance_gene_high_impact_mutations.csv",
    index=False
)

print("\nSaved: resistance_gene_high_impact_mutations.csv")