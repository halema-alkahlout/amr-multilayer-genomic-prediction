import pandas as pd

input_file = "point_mutation_frequency_table.csv"
output_file = "point_mutation_categories.csv"

mutations = pd.read_csv(input_file, dtype=str)
mutations["Count"] = pd.to_numeric(mutations["Count"], errors="coerce")

def classify_mutation(mutation):
    m = str(mutation).lower()

    if "ampc" in m and "=point" in m:
        return "ampC_point_mutation"

    if "blatemp" in m and "=point" in m:
        return "blaTEM_promoter_point_mutation"

    if "p_" in m or "promoter" in m:
        return "promoter_or_regulatory_mutation"

    if "bla" in m and "=point" in m:
        return "beta_lactamase_point_mutation"

    return "other_point_mutation"

mutations["Category"] = mutations["Mutation"].apply(classify_mutation)

print("Point mutation category summary:")
print(mutations["Category"].value_counts())

print("\nTop mutations by category:")
for category in mutations["Category"].unique():
    print(f"\n--- {category} ---")
    print(mutations[mutations["Category"] == category].head(20))

mutations.to_csv(output_file, index=False)

print(f"\nSaved as: {output_file}")