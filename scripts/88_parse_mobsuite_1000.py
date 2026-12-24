from pathlib import Path
import pandas as pd

# =========================
# Parse MOB-suite 1000 outputs
# =========================

root = Path("mobsuite_1000_outputs")

assembly_dirs = sorted([
    p for p in root.iterdir()
    if p.is_dir()
])

print(f"Found {len(assembly_dirs)} MOB-suite assembly folders")

summary_rows = []
feature_rows = []

def safe_read_table(file):
    try:
        return pd.read_csv(file, sep="\t", dtype=str)
    except Exception:
        return pd.DataFrame()

for assembly_dir in assembly_dirs:

    assembly = assembly_dir.name

    mobtyper_file = assembly_dir / "mobtyper_results.txt"
    contig_file = assembly_dir / "contig_report.txt"
    mge_file = assembly_dir / "mge.report.txt"

    plasmid_fastas = list(assembly_dir.glob("plasmid_*.fasta"))

    mob = safe_read_table(mobtyper_file)
    contig = safe_read_table(contig_file)
    mge = safe_read_table(mge_file)

    row = {
        "Assembly": assembly,
        "MOB_plasmid_fasta_count": len(plasmid_fastas),
        "MOB_mobtyper_rows": mob.shape[0],
        "MOB_contig_rows": contig.shape[0],
        "MOB_mge_rows": mge.shape[0],
    }

    features = {
        "Assembly": assembly
    }

    # =========================
    # Parse mobtyper_results.txt
    # =========================

    if not mob.empty:

        for col in mob.columns:

            clean_col = col.strip()

            # Cluster IDs / plasmid IDs
            if clean_col.lower() in [
                "primary_cluster_id",
                "secondary_cluster_id",
                "mash_nearest_neighbor",
                "rep_type",
                "relaxase_type",
                "mpf_type",
                "orit_type",
                "predicted_mobility",
                "mobility",
                "plasmid_type"
            ]:

                values = (
                    mob[col]
                    .dropna()
                    .astype(str)
                    .replace("-", pd.NA)
                    .dropna()
                    .unique()
                )

                for value in values:
                    value = str(value).replace(" ", "_").replace(";", "_")
                    feature_name = f"MOB_{clean_col}_{value}"
                    features[feature_name] = 1

        # Generic search through useful columns
        for keyword in [
            "rep",
            "relaxase",
            "mpf",
            "orit",
            "mobility",
            "cluster"
        ]:

            matching_cols = [
                c for c in mob.columns
                if keyword.lower() in c.lower()
            ]

            for col in matching_cols:

                values = (
                    mob[col]
                    .dropna()
                    .astype(str)
                    .replace("-", pd.NA)
                    .dropna()
                    .unique()
                )

                for value in values:
                    value = str(value).replace(" ", "_").replace(";", "_")
                    feature_name = f"MOB_{col}_{value}"
                    features[feature_name] = 1

    # =========================
    # Parse contig_report.txt
    # =========================

    if not contig.empty:

        for keyword in [
            "rep",
            "relaxase",
            "mpf",
            "orit",
            "mobility",
            "cluster"
        ]:

            matching_cols = [
                c for c in contig.columns
                if keyword.lower() in c.lower()
            ]

            for col in matching_cols:

                values = (
                    contig[col]
                    .dropna()
                    .astype(str)
                    .replace("-", pd.NA)
                    .dropna()
                    .unique()
                )

                for value in values:
                    value = str(value).replace(" ", "_").replace(";", "_")
                    feature_name = f"MOB_contig_{col}_{value}"
                    features[feature_name] = 1

    # =========================
    # Parse mge.report.txt
    # =========================

    if not mge.empty:

        row["MOB_mge_feature_count"] = mge.shape[0]

        for col in mge.columns:

            if any(k in col.lower() for k in ["type", "family", "subtype", "element"]):

                values = (
                    mge[col]
                    .dropna()
                    .astype(str)
                    .replace("-", pd.NA)
                    .dropna()
                    .unique()
                )

                for value in values:
                    value = str(value).replace(" ", "_").replace(";", "_")
                    feature_name = f"MOB_MGE_{col}_{value}"
                    features[feature_name] = 1

    else:

        row["MOB_mge_feature_count"] = 0

    summary_rows.append(row)
    feature_rows.append(features)

# =========================
# Save summary
# =========================

summary = pd.DataFrame(summary_rows)

summary.to_csv(
    "mobsuite_1000_summary.csv",
    index=False
)

# =========================
# Build feature matrix
# =========================

feature_df = pd.DataFrame(feature_rows)

feature_df = feature_df.fillna(0)

for col in feature_df.columns:
    if col != "Assembly":
        feature_df[col] = pd.to_numeric(
            feature_df[col],
            errors="coerce"
        ).fillna(0).astype(int)

feature_cols = [
    c for c in feature_df.columns
    if c != "Assembly"
]

feature_df["MOB_feature_count"] = feature_df[feature_cols].sum(axis=1)

feature_df.to_csv(
    "mobsuite_1000_feature_matrix.csv",
    index=False
)

print("\nSaved:")
print("- mobsuite_1000_summary.csv")
print("- mobsuite_1000_feature_matrix.csv")

print("\nSummary shape:", summary.shape)
print("Feature matrix shape:", feature_df.shape)

print("\nMOB feature count summary:")
print(feature_df["MOB_feature_count"].describe())