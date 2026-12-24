import pandas as pd

input_file = "allele_frequency_table.csv"

alleles = pd.read_csv(input_file, dtype=str)
alleles["Count"] = pd.to_numeric(alleles["Count"], errors="coerce")

def classify_allele(name):
    name_upper = str(name).upper()

    if "=COMPLETE" in name_upper:
        return "complete_allele"

    if "PARTIAL" in name_upper:
        return "partial_low_quality"

    if "MISTRANSLATION" in name_upper:
        return "possible_protein_disruption"

    if "=POINT" in name_upper:
        if "P_" in name_upper or "P" in name_upper:
            return "promoter_or_regulatory_point_mutation"
        else:
            return "point_mutation"

    return "other"

alleles["Category"] = alleles["Allele"].apply(classify_allele)

print("Allele category summary:")
print(alleles["Category"].value_counts())

print("\nTop alleles by category:")
for category in alleles["Category"].unique():
    print(f"\n--- {category} ---")
    print(alleles[alleles["Category"] == category].head(15))

output_file = "allele_categories.csv"
alleles.to_csv(output_file, index=False)

print(f"\nSaved as: {output_file}")