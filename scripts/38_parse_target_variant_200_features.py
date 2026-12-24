import pandas as pd
from pathlib import Path

input_dir = Path("target_variant_200_outputs/target_variants")

output_hits = "target_variant_200_all_hits.csv"
output_matrix = "target_variant_200_feature_matrix.csv"

all_hits = []
all_assemblies = []

files = sorted(input_dir.glob("*_target_variants.csv"))

print(f"Found {len(files)} target variant files")

if len(files) == 0:
    raise SystemExit("No target variant files found.")

for file in files:
    assembly = file.name.replace("_target_variants.csv", "")
    all_assemblies.append(assembly)

    df = pd.read_csv(file, dtype=str)

    if df.empty:
        continue

    df["Assembly"] = assembly

    df["Variant_feature"] = (
        "Variant_" +
        df["Region_name"].astype(str) + "_" +
        df["Position"].astype(str) + "_" +
        df["REF"].astype(str) + "_" +
        df["ALT"].astype(str)
    )

    all_hits.append(df)

if len(all_hits) == 0:
    print("No target variants detected.")
    pd.DataFrame({"Assembly": all_assemblies}).to_csv(output_matrix, index=False)
    raise SystemExit

hits = pd.concat(all_hits, ignore_index=True)

hits.to_csv(output_hits, index=False)

matrix = (
    hits.assign(value=1)
    .pivot_table(
        index="Assembly",
        columns="Variant_feature",
        values="value",
        aggfunc="max",
        fill_value=0
    )
    .reset_index()
)

all_assemblies_df = pd.DataFrame({"Assembly": sorted(set(all_assemblies))})

matrix = all_assemblies_df.merge(matrix, on="Assembly", how="left")

feature_cols = [c for c in matrix.columns if c != "Assembly"]

matrix[feature_cols] = matrix[feature_cols].fillna(0).astype(int)

matrix.to_csv(output_matrix, index=False)

print("\nTotal target variant hits:", hits.shape[0])
print("Assemblies with target variants:", hits["Assembly"].nunique())
print("Total assemblies processed:", len(set(all_assemblies)))

print("\nTop target variant regions:")
print(hits["Region_name"].value_counts())

print("\nTop individual variants:")
print(hits["Variant_feature"].value_counts().head(30))

print("\nSaved:")
print(f"- {output_hits}")
print(f"- {output_matrix}")

print("\nFeature matrix shape:")
print(matrix.shape)

print("\nAssemblies with zero target variants:")
print((matrix[feature_cols].sum(axis=1) == 0).sum())