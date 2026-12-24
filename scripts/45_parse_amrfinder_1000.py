import pandas as pd
from pathlib import Path

input_dir = Path("amrfinder_1000_outputs")

output_matrix = "amrfinder_1000_feature_matrix.csv"
output_hits = "amrfinder_1000_all_hits.csv"

all_hits = []
all_assemblies = []

files = sorted(input_dir.glob("*_amrfinder.tsv"))

print(f"Found {len(files)} AMRFinder files")

if len(files) == 0:
    raise SystemExit("No AMRFinder files found.")

for file in files:
    assembly = file.name.replace("_amrfinder.tsv", "")
    all_assemblies.append(assembly)

    try:
        df = pd.read_csv(file, sep="\t", dtype=str)
    except Exception as e:
        print(f"Error reading {file}: {e}")
        continue

    if df.empty:
        continue

    if "Element symbol" not in df.columns:
        print(f"Missing Element symbol column in {file}")
        continue

    df["Assembly"] = assembly
    all_hits.append(df)

if len(all_hits) == 0:
    print("No AMRFinder hits found.")
    pd.DataFrame({"Assembly": sorted(set(all_assemblies))}).to_csv(output_matrix, index=False)
    raise SystemExit

hits = pd.concat(all_hits, ignore_index=True)

hits.to_csv(output_hits, index=False)

print("\nTotal AMRFinder hits:", hits.shape[0])
print("Assemblies with hits:", hits["Assembly"].nunique())
print("Total assemblies processed:", len(set(all_assemblies)))

matrix = (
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

matrix = matrix.rename(
    columns={
        col: f"AMRFinder_{col}"
        for col in matrix.columns
        if col != "Assembly"
    }
)

all_assemblies_df = pd.DataFrame({"Assembly": sorted(set(all_assemblies))})

matrix = all_assemblies_df.merge(matrix, on="Assembly", how="left")

feature_cols = [c for c in matrix.columns if c != "Assembly"]
matrix[feature_cols] = matrix[feature_cols].fillna(0).astype(int)

matrix.to_csv(output_matrix, index=False)

print("\nTop AMRFinder features:")
print(hits["Element symbol"].value_counts().head(50))

print("\nSaved:")
print(f"- {output_hits}")
print(f"- {output_matrix}")

print("\nFeature matrix shape:")
print(matrix.shape)

print("\nAssemblies with zero AMRFinder hits:")
print((matrix[feature_cols].sum(axis=1) == 0).sum())