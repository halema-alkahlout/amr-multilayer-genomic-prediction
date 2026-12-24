import pandas as pd

# =========================
# Load detailed protein-impact hits
# =========================

hits = pd.read_csv(
    "protein_impact_1000_detailed_hits.csv",
    dtype=str,
    low_memory=False
)

print("Protein hits:", hits.shape)

# =========================
# Convert useful numeric fields
# =========================

hits["AA_position_parsed"] = pd.to_numeric(
    hits["AA_position_parsed"],
    errors="coerce"
)

# =========================
# Frequent hotspot filtering
# Keep exact protein changes seen in >= 20 genomes
# =========================

hotspot_counts = (
    hits.groupby("Protein_change_feature")["Assembly"]
    .nunique()
    .reset_index(name="Assembly_count")
)

hotspots = hotspot_counts[
    hotspot_counts["Assembly_count"] >= 20
]["Protein_change_feature"].tolist()

print("\nHotspot features kept:", len(hotspots))

# =========================
# Build assembly-level v2 features
# =========================

assemblies = sorted(
    hits["Assembly"].dropna().unique()
)

rows = []

for assembly in assemblies:

    sub = hits[
        hits["Assembly"] == assembly
    ]

    row = {
        "Assembly": assembly,

        # Overall burden
        "ProteinV2_total_protein_changes": len(sub),
        "ProteinV2_missense_count": int((sub["Effect"] == "missense_variant").sum()),
        "ProteinV2_high_disruption_count": int((sub["Protein_impact_rule"] == "HIGH_DISRUPTION").sum()),

        # Clinical-context burden
        "ProteinV2_porin_change_count": int((sub["Clinical_gene_context"] == "PORIN_PERMEABILITY").sum()),
        "ProteinV2_efflux_regulatory_change_count": int((sub["Clinical_gene_context"] == "EFFLUX_REGULATORY").sum()),
        "ProteinV2_efflux_pump_change_count": int((sub["Clinical_gene_context"] == "EFFLUX_PUMP").sum()),
        "ProteinV2_ampC_change_count": int((sub["Clinical_gene_context"] == "BETA_LACTAMASE_AMP_C").sum()),
        "ProteinV2_ftsI_change_count": int((sub["Clinical_gene_context"] == "PBP_BETA_LACTAM_TARGET").sum()),
    }

    # Gene-level summarized burden
    for gene in [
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
        "ftsI"
    ]:

        gene_sub = sub[sub["Gene"] == gene]

        row[f"ProteinV2_{gene}_change_count"] = len(gene_sub)
        row[f"ProteinV2_{gene}_has_change"] = int(len(gene_sub) > 0)
        row[f"ProteinV2_{gene}_has_high_disruption"] = int(
            (gene_sub["Protein_impact_rule"] == "HIGH_DISRUPTION").any()
        )

    # Exact hotspot features only
    present_hotspots = set(
        sub["Protein_change_feature"]
        .dropna()
        .unique()
    )

    for feat in hotspots:
        if feat in present_hotspots:
            row["ProteinV2_hotspot_" + feat.replace("ProteinImpact_", "")] = 1

    rows.append(row)

feature_df = pd.DataFrame(rows).fillna(0)

for col in feature_df.columns:
    if col != "Assembly":
        feature_df[col] = pd.to_numeric(
            feature_df[col],
            errors="coerce"
        ).fillna(0).astype(int)

# =========================
# Save outputs
# =========================

feature_df.to_csv(
    "protein_impact_v2_filtered_feature_matrix.csv",
    index=False
)

hotspot_counts.to_csv(
    "protein_impact_hotspot_frequencies.csv",
    index=False
)

print("\nSaved:")
print("- protein_impact_v2_filtered_feature_matrix.csv")
print("- protein_impact_hotspot_frequencies.csv")

print("\nV2 feature matrix shape:", feature_df.shape)

print("\nFeature preview:")
print(feature_df.head())