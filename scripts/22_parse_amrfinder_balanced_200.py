import pandas as pd
from pathlib import Path

input_dir = Path("amrfinder_balanced_200_outputs")

output_matrix = "amrfinder_balanced_200_feature_matrix.csv"
output_hits = "amrfinder_balanced_200_all_hits.csv"

all_hits = []
all_assemblies = []

files = sorted(input_dir.glob("*_amrfinder.tsv"))

print(f"Found {len(files)} AMRFinder output files")

if len(files) == 0:
    print("No AMRFinder outputs found.")
    raise SystemExit

for file in files:

    assembly = file.name.replace("_amrfinder.tsv", "")
    all_assemblies.append(assembly)

    try:
        df = pd.read_csv(file, sep="\t", dtype=str)

        if df.empty:
            continue

        df["Assembly"] = assembly
        all_hits.append(df)

    except Exception as e:
        print(f"Warning: could not parse {file}: {e}")

# =========================
# Combine hits
# =========================
if len(all_hits) == 0:

    print("No AMRFinder hits found in any assembly.")

    empty_df = pd.DataFrame({"Assembly": sorted(set(all_assemblies))})
    empty_df.to_csv(output_matrix, index=False)

    raise SystemExit

hits = pd.concat(all_hits, ignore_index=True)

hits.to_csv(output_hits, index=False)

print("\nTotal hits:", hits.shape[0])
print("Assemblies with hits:", hits["Assembly"].nunique())
print("Total assemblies processed:", len(set(all_assemblies)))

# =========================
# Create feature matrix
# =========================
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

# Add assemblies with no hits
all_assemblies_df = pd.DataFrame({
    "Assembly": sorted(set(all_assemblies))
})

matrix = all_assemblies_df.merge(
    matrix,
    on="Assembly",
    how="left"
)

feature_cols = [c for c in matrix.columns if c != "Assembly"]

matrix[feature_cols] = (
    matrix[feature_cols]
    .fillna(0)
    .astype(int)
)

matrix.to_csv(output_matrix, index=False)

# =========================
# Summary
# =========================
print("\nTop detected AMR features:")
print(hits["Element symbol"].value_counts().head(50))

print("\nSaved:")
print(f"- {output_hits}")
print(f"- {output_matrix}")

print("\nFeature matrix shape:")
print(matrix.shape)

zero_count = (
    matrix[feature_cols]
    .sum(axis=1) == 0
).sum()

print("\nAssemblies with zero AMRFinder hits:")
print(zero_count)