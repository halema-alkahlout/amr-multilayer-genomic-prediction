import pandas as pd
from pathlib import Path

input_dir = Path("amrfinder_test_outputs")
output_file = "amrfinder_test_feature_matrix.csv"
summary_file = "amrfinder_test_all_hits.csv"

all_hits = []

for file in input_dir.glob("*_amrfinder.tsv"):
    assembly = file.name.replace("_amrfinder.tsv", "")

    df = pd.read_csv(file, sep="\t", dtype=str)

    if df.empty:
        continue

    df["Assembly"] = assembly
    all_hits.append(df)

if not all_hits:
    print("No AMRFinder hits found.")
    raise SystemExit

hits = pd.concat(all_hits, ignore_index=True)

print("Total AMRFinder hits:", hits.shape[0])
print("Unique assemblies:", hits["Assembly"].nunique())
print("Columns:")
print(hits.columns.tolist())

# Save combined raw hits
hits.to_csv(summary_file, index=False)

# Create binary feature matrix using Element symbol
feature_matrix = (
    hits.assign(value=1)
    .pivot_table(
        index="Assembly",
        columns="Element symbol",
        values="value",
        aggfunc="max",
        fill_value=0
    )
    .reset_index()
)

feature_matrix.to_csv(output_file, index=False)

print("\nTop detected elements:")
print(hits["Element symbol"].value_counts().head(30))

print("\nSaved:")
print(f"- {summary_file}")
print(f"- {output_file}")

print("\nFeature matrix shape:")
print(feature_matrix.shape)