#!/usr/bin/env python3

from pathlib import Path
import sys
import pandas as pd


# ============================================================
# PATHS
# ============================================================

PROJECT_ROOT = Path("/mnt/c/Users/HP/Desktop/AMPICILIN")

FROZEN_FEATURE_ORDER = (
    PROJECT_ROOT
    / "FINAL_PIPELINE/model/final_model_feature_order.pkl"
)


# ============================================================
# FROZEN PROTEIN V2 BLOCK
# ============================================================

PROTEIN_START = 2548
PROTEIN_END = 2749


def load_frozen_protein_features():
    import joblib

    all_features = joblib.load(FROZEN_FEATURE_ORDER)

    protein_features = list(
        all_features[PROTEIN_START:PROTEIN_END]
    )

    if len(protein_features) != 201:
        raise RuntimeError(
            f"Expected 201 ProteinV2 features, "
            f"found {len(protein_features)}"
        )

    return protein_features


# ============================================================
# BUILD PROTEIN V2 FEATURES
# ============================================================

def build_protein_v2_features(hits: pd.DataFrame) -> pd.DataFrame:

    required_columns = {
        "Assembly",
        "Effect",
        "Protein_impact_rule",
        "Clinical_gene_context",
        "Gene",
        "Protein_change_feature",
    }

    missing = required_columns - set(hits.columns)

    if missing:
        raise RuntimeError(
            "Protein V2 input missing required columns: "
            + ", ".join(sorted(missing))
        )

    hits = hits.copy()

    # --------------------------------------------------------
    # Exact historical hotspot rule:
    # exact protein change present in >=20 genomes
    # --------------------------------------------------------

    hotspot_counts = (
        hits.groupby("Protein_change_feature")["Assembly"]
        .nunique()
        .reset_index(name="Assembly_count")
    )

    hotspots = set(
        hotspot_counts[
            hotspot_counts["Assembly_count"] >= 20
        ]["Protein_change_feature"]
    )

    # --------------------------------------------------------
    # Build one row per assembly
    # --------------------------------------------------------

    assemblies = sorted(
        hits["Assembly"].dropna().unique()
    )

    rows = []

    target_genes = [
        "ompC",
        "ompF",
        "ampC",
        "marR",
        "acrR",
        "soxS",
        "rob",
        "acrA",
        "acrB",
        "tolC",
        "ftsI",
    ]

    for assembly in assemblies:

        sub = hits[
            hits["Assembly"] == assembly
        ]

        row = {
            "Assembly": assembly,

            # Overall burden
            "ProteinV2_total_protein_changes": len(sub),

            "ProteinV2_missense_count": int(
                (
                    sub["Effect"]
                    == "missense_variant"
                ).sum()
            ),

            "ProteinV2_high_disruption_count": int(
                (
                    sub["Protein_impact_rule"]
                    == "HIGH_DISRUPTION"
                ).sum()
            ),

            # Clinical-context burden
            "ProteinV2_porin_change_count": int(
                (
                    sub["Clinical_gene_context"]
                    == "PORIN_PERMEABILITY"
                ).sum()
            ),

            "ProteinV2_efflux_regulatory_change_count": int(
                (
                    sub["Clinical_gene_context"]
                    == "EFFLUX_REGULATORY"
                ).sum()
            ),

            "ProteinV2_efflux_pump_change_count": int(
                (
                    sub["Clinical_gene_context"]
                    == "EFFLUX_PUMP"
                ).sum()
            ),

            "ProteinV2_ampC_change_count": int(
                (
                    sub["Clinical_gene_context"]
                    == "BETA_LACTAMASE_AMP_C"
                ).sum()
            ),

            "ProteinV2_ftsI_change_count": int(
                (
                    sub["Clinical_gene_context"]
                    == "PBP_BETA_LACTAM_TARGET"
                ).sum()
            ),
        }

        # ----------------------------------------------------
        # Gene-level summarized burden
        # ----------------------------------------------------

        for gene in target_genes:

            gene_sub = sub[
                sub["Gene"] == gene
            ]

            row[
                f"ProteinV2_{gene}_change_count"
            ] = len(gene_sub)

            row[
                f"ProteinV2_{gene}_has_change"
            ] = int(len(gene_sub) > 0)

            row[
                f"ProteinV2_{gene}_has_high_disruption"
            ] = int(
                (
                    gene_sub["Protein_impact_rule"]
                    == "HIGH_DISRUPTION"
                ).any()
            )

        # ----------------------------------------------------
        # Exact hotspot features
        # ----------------------------------------------------

        present_hotspots = set(
            sub["Protein_change_feature"]
            .dropna()
            .unique()
        )

        for feat in hotspots:

            if feat in present_hotspots:

                frozen_name = (
                    "ProteinV2_hotspot_"
                    + feat.replace(
                        "ProteinImpact_",
                        ""
                    )
                )

                row[frozen_name] = 1

        rows.append(row)

    feature_df = (
        pd.DataFrame(rows)
        .fillna(0)
    )

    # --------------------------------------------------------
    # Convert numeric columns
    # --------------------------------------------------------

    for col in feature_df.columns:

        if col != "Assembly":

            feature_df[col] = (
                pd.to_numeric(
                    feature_df[col],
                    errors="coerce"
                )
                .fillna(0)
                .astype(int)
            )

    return feature_df


# ============================================================
# PROJECT ONTO FROZEN MODEL ORDER
# ============================================================

def project_to_frozen_order(
    feature_df: pd.DataFrame,
) -> pd.DataFrame:

    frozen = load_frozen_protein_features()

    if "Assembly" not in feature_df.columns:
        raise RuntimeError(
            "Protein V2 matrix has no Assembly column."
        )

    # Keep only frozen biological features.
    # Any missing frozen feature means biological absence
    # and is therefore represented by zero.
    projected = feature_df.reindex(
        columns=["Assembly"] + frozen,
        fill_value=0,
    ).copy()

    # Explicitly guarantee numeric integer values.
    for col in frozen:

        projected[col] = (
            pd.to_numeric(
                projected[col],
                errors="coerce"
            )
            .fillna(0)
            .astype(int)
        )

    # --------------------------------------------------------
    # Safety checks
    # --------------------------------------------------------

    actual = list(projected.columns[1:])

    if actual != frozen:
        raise RuntimeError(
            "Frozen Protein V2 feature order mismatch."
        )

    if len(actual) != 201:
        raise RuntimeError(
            f"Frozen Protein V2 feature count mismatch: "
            f"{len(actual)}"
        )

    if projected[frozen].isna().any().any():
        raise RuntimeError(
            "Protein V2 contains NaN values."
        )

    return projected


# ============================================================
# SINGLE-ISOLATE HELPER
# ============================================================

def build_single_isolate_vector(
    hits: pd.DataFrame,
    assembly: str,
) -> pd.DataFrame:

    result = build_protein_v2_features(hits)

    result = result[
        result["Assembly"] == assembly
    ].copy()

    if len(result) == 0:

        # No protein hits for this isolate:
        # return a biologically absent zero vector.
        frozen = load_frozen_protein_features()

        return pd.DataFrame(
            [[assembly] + [0] * len(frozen)],
            columns=["Assembly"] + frozen,
        )

    if len(result) != 1:
        raise RuntimeError(
            f"Expected one Protein V2 row for {assembly}, "
            f"found {len(result)}"
        )

    return project_to_frozen_order(result)


# ============================================================
# CLI
# ============================================================

def main():

    if len(sys.argv) != 4:

        print(
            "Usage:\n"
            "python protein_v2.py "
            "<detailed_hits_csv> "
            "<assembly> "
            "<output_csv>"
        )

        sys.exit(1)

    input_csv = Path(sys.argv[1])
    assembly = sys.argv[2]
    output_csv = Path(sys.argv[3])

    if not input_csv.exists():
        raise FileNotFoundError(
            f"Input not found: {input_csv}"
        )

    hits = pd.read_csv(
        input_csv,
        dtype=str,
        low_memory=False,
    )

    result = build_single_isolate_vector(
        hits,
        assembly,
    )

    output_csv.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    result.to_csv(
        output_csv,
        index=False,
    )

    frozen = load_frozen_protein_features()

    values = result[frozen].iloc[0]

    print("Protein V2 assembly:", assembly)
    print("Protein V2 features:", len(frozen))
    print(
        "Protein V2 nonzero features:",
        int((values != 0).sum())
    )
    print(
        "Protein V2 total protein changes:",
        int(values["ProteinV2_total_protein_changes"])
    )

    print("\nPROTEIN V2 MODULE: OK")


if __name__ == "__main__":
    main()
