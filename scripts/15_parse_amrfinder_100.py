import pandas as pd
from pathlib import Path

input_dir = Path("amrfinder_100_outputs")

output_matrix = "amrfinder_100_feature_matrix.csv"
output_hits = "amrfinder_100_all_hits.csv"

all_hits = []

# =========================
# Read all AMRFinder outputs
# =========================
for file in input_dir.glob("*_amrfinder.tsv"):

    assembly = file.name.replace("_amrfinder.tsv", "")

    try:
        df = pd.read_csv(file, sep="\t", dtype=str)

        if df.empty:
            continue

        df["Assembly"] = assembly
        all_hits.append(df)

    except Exception as e:
        print(f"Error reading {file}: {e}")

# =========================
# Combine all hits
# =========================
if len(all_hits) == 0:
    print("No AMRFinder hits found.")
    raise SystemExit

hits = pd.concat(all_hits, ignore_index=True)

print("Total hits:", hits.shape[0])
print("Unique assemblies:", hits["Assembly"].nunique())

# Save combined raw hits
hits.to_csv(output_hits, index=False)

# =========================
# Create binary feature matrix
# =========================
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

# Save matrix
feature_matrix.to_csv(output_matrix, index=False)

print("\nTop detected AMR features:")
print(hits["Element symbol"].value_counts().head(40))

print("\nSaved:")
print(f"- {output_hits}")
print(f"- {output_matrix}")

print("\nFeature matrix shape:")
print(feature_matrix.shape)