import pandas as pd
from pathlib import Path
import json

input_dir = Path("plasmidfinder_1000_outputs")

output_hits = "plasmidfinder_1000_all_hits.csv"
output_matrix = "plasmidfinder_1000_feature_matrix.csv"

all_hits = []
all_assemblies = []

json_files = sorted(input_dir.rglob("data.json"))

print(f"Found {len(json_files)} PlasmidFinder JSON files")

if len(json_files) == 0:
    raise SystemExit("No data.json files found.")

for file in json_files:

    assembly = file.parent.name
    all_assemblies.append(assembly)

    try:
        with open(file) as f:
            data = json.load(f)

    except Exception as e:
        print(f"Error reading {file}: {e}")
        continue

    try:
        results = data["plasmidfinder"]["results"]

    except:
        continue

    plasmids_found = set()

    def extract_plasmids(obj):

        if isinstance(obj, dict):

            for key, value in obj.items():

                if key == "plasmid":
                    plasmids_found.add(str(value))

                extract_plasmids(value)

        elif isinstance(obj, list):

            for item in obj:
                extract_plasmids(item)

    extract_plasmids(results)

    for plasmid in plasmids_found:

        all_hits.append({
            "Assembly": assembly,
            "Feature": f"Plasmid_{plasmid}",
            "Value": 1
        })

hits = pd.DataFrame(all_hits)

if hits.empty:
    print("No plasmid hits found.")
    pd.DataFrame({"Assembly": all_assemblies}).to_csv(output_matrix, index=False)
    raise SystemExit

hits.to_csv(output_hits, index=False)

print("\nTotal plasmid hits:", len(hits))
print("Assemblies with plasmids:", hits["Assembly"].nunique())
print("Total assemblies processed:", len(set(all_assemblies)))

print("\nTop plasmids:")
print(hits["Feature"].value_counts().head(50))

matrix = hits.pivot_table(
    index="Assembly",
    columns="Feature",
    values="Value",
    aggfunc="max",
    fill_value=0
).reset_index()

all_assemblies_df = pd.DataFrame({
    "Assembly": sorted(set(all_assemblies))
})

matrix = all_assemblies_df.merge(
    matrix,
    on="Assembly",
    how="left"
)

feature_cols = [
    c for c in matrix.columns
    if c != "Assembly"
]

matrix[feature_cols] = (
    matrix[feature_cols]
    .fillna(0)
    .astype(int)
)

matrix.to_csv(output_matrix, index=False)

print("\nSaved:")
print(f"- {output_hits}")
print(f"- {output_matrix}")

print("\nFeature matrix shape:")
print(matrix.shape)

print("\nAssemblies with zero plasmids:")
print((matrix[feature_cols].sum(axis=1) == 0).sum())