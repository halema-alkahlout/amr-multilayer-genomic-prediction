import json
import pandas as pd
from pathlib import Path

# =========================
# Improved PlasmidFinder parser
# Keeps all 100 assemblies
# Handles "No hit found" safely
# =========================

input_dir = Path("plasmidfinder_100_outputs")

output_hits = "plasmidfinder_100_all_hits.csv"
output_matrix = "plasmidfinder_100_feature_matrix.csv"

all_hits = []
all_assemblies = []

json_files = sorted(input_dir.rglob("data.json"))

print(f"Found {len(json_files)} PlasmidFinder JSON files")

if len(json_files) == 0:
    print("No PlasmidFinder outputs found.")
    raise SystemExit

for file in json_files:
    assembly = file.parent.name
    all_assemblies.append(assembly)

    try:
        with open(file) as f:
            data = json.load(f)

        results = data.get("plasmidfinder", {}).get("results", {})

        entero = results.get("Enterobacteriaceae", {})

        if not isinstance(entero, dict):
            continue

        plasmids = entero.get("enterobacteriaceae", {})

        if not isinstance(plasmids, dict):
            continue

        for hit_name, hit_data in plasmids.items():

            if not isinstance(hit_data, dict):
                continue

            plasmid = hit_data.get("plasmid")

            if plasmid is None:
                continue

            all_hits.append({
                "Assembly": assembly,
                "Plasmid": plasmid,
                "Identity": hit_data.get("identity"),
                "Coverage": hit_data.get("coverage"),
                "Accession": hit_data.get("accession"),
                "Contig": hit_data.get("contig_name"),
                "Positions": hit_data.get("positions_in_contig")
            })

    except Exception as e:
        print(f"Warning: could not parse {file}: {e}")


# =========================
# Raw hit table
# =========================
hits = pd.DataFrame(all_hits)

if hits.empty:
    print("No plasmid hits detected in any assembly.")
    all_assemblies_df = pd.DataFrame({"Assembly": all_assemblies})
    all_assemblies_df.to_csv(output_matrix, index=False)
    raise SystemExit

hits.to_csv(output_hits, index=False)

print("\nTotal plasmid hits:", hits.shape[0])
print("Assemblies with plasmid hits:", hits["Assembly"].nunique())
print("Total assemblies processed:", len(set(all_assemblies)))


# =========================
# Binary plasmid matrix
# =========================
matrix = (
    hits.assign(value=1)
    .pivot_table(
        index="Assembly",
        columns="Plasmid",
        values="value",
        aggfunc="max",
        fill_value=0
    )
    .reset_index()
)

matrix = matrix.rename(
    columns={
        col: f"Plasmid_{col}"
        for col in matrix.columns
        if col != "Assembly"
    }
)

# Add assemblies with no plasmid hits as all-zero rows
all_assemblies_df = pd.DataFrame({"Assembly": sorted(set(all_assemblies))})

matrix = all_assemblies_df.merge(
    matrix,
    on="Assembly",
    how="left"
)

feature_cols = [c for c in matrix.columns if c != "Assembly"]
matrix[feature_cols] = matrix[feature_cols].fillna(0).astype(int)

matrix.to_csv(output_matrix, index=False)


# =========================
# Summary
# =========================
print("\nTop plasmids:")
print(hits["Plasmid"].value_counts().head(40))

print("\nSaved:")
print(f"- {output_hits}")
print(f"- {output_matrix}")

print("\nFeature matrix shape:")
print(matrix.shape)

print("\nAssemblies with zero plasmid hits:")
zero_count = (matrix[feature_cols].sum(axis=1) == 0).sum()
print(zero_count)