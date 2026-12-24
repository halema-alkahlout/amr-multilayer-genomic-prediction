from pathlib import Path
import pandas as pd

# =========================
# Parse IntegronFinder pilot outputs
# =========================

root = Path("integronfinder_test10_outputs")

integron_files = sorted(root.rglob("*.integrons"))
summary_files = sorted(root.rglob("*.summary"))

print("Integron files:", len(integron_files))
print("Summary files:", len(summary_files))

all_integron_rows = []
summary_rows = []

def get_assembly_from_path(path):
    # First folder after output root is assembly
    try:
        return path.relative_to(root).parts[0]
    except:
        return "UNKNOWN"

# =========================
# Parse .integrons files
# =========================

for file in integron_files:

    assembly = get_assembly_from_path(file)

    try:
        df = pd.read_csv(
            file,
            sep="\t",
            dtype=str,
            comment="#"
        )

        print("\nFile:", file)
        print("Shape:", df.shape)
        print("Columns:", df.columns.tolist())

        if not df.empty:
            df["Assembly"] = assembly
            all_integron_rows.append(df)

            summary_rows.append({
                "Assembly": assembly,
                "Integron_rows": df.shape[0],
                "Integron_file": str(file)
            })

        else:
            summary_rows.append({
                "Assembly": assembly,
                "Integron_rows": 0,
                "Integron_file": str(file)
            })

    except Exception as e:

        print("ERROR reading:", file)
        print(e)

        summary_rows.append({
            "Assembly": assembly,
            "Integron_rows": 0,
            "Integron_file": str(file),
            "Read_error": str(e)
        })

# =========================
# Combine integron hits
# =========================

if all_integron_rows:
    all_hits = pd.concat(
        all_integron_rows,
        ignore_index=True
    )
else:
    all_hits = pd.DataFrame()

summary = pd.DataFrame(summary_rows)

# =========================
# Save
# =========================

all_hits.to_csv(
    "integronfinder_test10_all_hits.csv",
    index=False
)

summary.to_csv(
    "integronfinder_test10_summary.csv",
    index=False
)

print("\nSaved:")
print("- integronfinder_test10_all_hits.csv")
print("- integronfinder_test10_summary.csv")

print("\nAll hits shape:", all_hits.shape)
print("Summary shape:", summary.shape)

print("\nSummary:")
print(summary)

if not all_hits.empty:
    print("\nAll hit columns:")
    print(all_hits.columns.tolist())

    print("\nPreview:")
    print(all_hits.head())
else:
    print("\nNo integron hits found in pilot.")