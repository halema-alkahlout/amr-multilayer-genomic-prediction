import pandas as pd
import re

# =========================
# Load HGVS detailed SnpEff hits
# =========================

df = pd.read_csv(
    "snpeff_hgvs_1000_detailed_hits.csv",
    dtype=str,
    low_memory=False
)

print("Loaded HGVS hits:", df.shape)

# =========================
# Keep protein-changing mutations
# =========================

protein_effects = [
    "missense_variant",
    "stop_gained",
    "frameshift_variant",
    "start_lost",
    "stop_lost",
    "inframe_insertion",
    "inframe_deletion"
]

protein = df[
    df["Effect"].isin(protein_effects)
].copy()

print("Protein-impact candidate hits:", protein.shape)

# =========================
# Helper functions
# =========================

def extract_ref_alt_aa(hgvs_p):
    """
    Parses HGVS protein strings like:
    p.Asp367Ala
    p.Asn176Ser
    p.Trp77Ter
    """
    if pd.isna(hgvs_p):
        return "", "", ""

    s = str(hgvs_p).replace("p.", "")

    match = re.match(
        r"([A-Za-z]+)([0-9]+)([A-Za-z]+)",
        s
    )

    if match:
        ref = match.group(1)
        pos = match.group(2)
        alt = match.group(3)
        return ref, pos, alt

    return "", "", ""


def classify_aa_change(effect, hgvs_p):
    """
    Rule-based clinical protein-impact classification.
    This is not SIFT/AlphaMissense yet.
    It is a biologically interpretable intermediate layer.
    """

    effect = str(effect)
    hgvs_p = str(hgvs_p)

    if effect in [
        "stop_gained",
        "frameshift_variant",
        "start_lost",
        "stop_lost"
    ]:
        return "HIGH_DISRUPTION"

    if effect in [
        "inframe_insertion",
        "inframe_deletion"
    ]:
        return "MODERATE_INFRAME_CHANGE"

    if "Ter" in hgvs_p or "*" in hgvs_p:
        return "HIGH_DISRUPTION"

    if effect == "missense_variant":
        return "MISSENSE_UNKNOWN_IMPACT"

    return "UNKNOWN"


def clinical_gene_context(gene):
    gene = str(gene)

    if gene in ["ompC", "ompF"]:
        return "PORIN_PERMEABILITY"

    if gene in ["marR", "acrR", "soxS", "rob"]:
        return "EFFLUX_REGULATORY"

    if gene in ["acrA", "acrB", "tolC"]:
        return "EFFLUX_PUMP"

    if gene == "ampC":
        return "BETA_LACTAMASE_AMP_C"

    if gene == "ftsI":
        return "PBP_BETA_LACTAM_TARGET"

    return "OTHER"


# =========================
# Add parsed protein fields
# =========================

parsed = protein["HGVS_p"].apply(
    extract_ref_alt_aa
)

protein["AA_ref"] = parsed.apply(lambda x: x[0])
protein["AA_position_parsed"] = parsed.apply(lambda x: x[1])
protein["AA_alt"] = parsed.apply(lambda x: x[2])

protein["Protein_impact_rule"] = protein.apply(
    lambda row: classify_aa_change(
        row["Effect"],
        row["HGVS_p"]
    ),
    axis=1
)

protein["Clinical_gene_context"] = protein["Gene"].apply(
    clinical_gene_context
)

# =========================
# Create detailed feature names
# =========================

protein["Protein_change_feature"] = (
    "ProteinImpact_"
    + protein["Gene"].astype(str)
    + "_"
    + protein["Effect"].astype(str)
    + "_"
    + protein["HGVS_p"].astype(str)
)

protein["Protein_rule_feature"] = (
    "ProteinRule_"
    + protein["Gene"].astype(str)
    + "_"
    + protein["Protein_impact_rule"].astype(str)
)

protein["Protein_context_feature"] = (
    "ProteinContext_"
    + protein["Clinical_gene_context"].astype(str)
    + "_"
    + protein["Protein_impact_rule"].astype(str)
)

# Clean feature names
for col in [
    "Protein_change_feature",
    "Protein_rule_feature",
    "Protein_context_feature"
]:
    protein[col] = (
        protein[col]
        .str.replace("p.", "", regex=False)
        .str.replace(" ", "_", regex=False)
        .str.replace(":", "_", regex=False)
        .str.replace("/", "_", regex=False)
        .str.replace(";", "_", regex=False)
        .str.replace("|", "_", regex=False)
        .str.replace("(", "_", regex=False)
        .str.replace(")", "_", regex=False)
    )

# =========================
# Save detailed protein-impact hits
# =========================

protein.to_csv(
    "protein_impact_1000_detailed_hits.csv",
    index=False
)

# =========================
# Build assembly-level feature matrix
# =========================

assemblies = sorted(df["Assembly"].dropna().unique())

feature_rows = []

for assembly in assemblies:

    sub = protein[
        protein["Assembly"] == assembly
    ]

    row = {
        "Assembly": assembly,
        "ProteinImpact_total_hits": len(sub),
        "ProteinImpact_missense_count": int(
            (sub["Effect"] == "missense_variant").sum()
        ),
        "ProteinImpact_high_disruption_count": int(
            (sub["Protein_impact_rule"] == "HIGH_DISRUPTION").sum()
        ),
        "ProteinImpact_inframe_count": int(
            (sub["Protein_impact_rule"] == "MODERATE_INFRAME_CHANGE").sum()
        )
    }

    # Gene-level counts
    for gene in sorted(sub["Gene"].dropna().unique()):

        gene_sub = sub[
            sub["Gene"] == gene
        ]

        row[f"ProteinImpact_{gene}_has_protein_change"] = 1
        row[f"ProteinImpact_{gene}_protein_change_count"] = len(gene_sub)

        if (
            gene_sub["Protein_impact_rule"]
            == "HIGH_DISRUPTION"
        ).any():
            row[f"ProteinImpact_{gene}_has_high_disruption"] = 1

    # Rule-level features
    for feat in sub["Protein_rule_feature"].dropna().unique():
        row[feat] = 1

    # Context-level features
    for feat in sub["Protein_context_feature"].dropna().unique():
        row[feat] = 1

    # Exact protein-change features
    # Keep exact features but only useful later after filtering
    for feat in sub["Protein_change_feature"].dropna().unique():
        row[feat] = 1

    feature_rows.append(row)

feature_df = pd.DataFrame(feature_rows)
feature_df = feature_df.fillna(0)

# Convert feature columns to int when possible
for col in feature_df.columns:
    if col != "Assembly":
        feature_df[col] = pd.to_numeric(
            feature_df[col],
            errors="coerce"
        ).fillna(0).astype(int)

feature_df.to_csv(
    "protein_impact_1000_feature_matrix_raw.csv",
    index=False
)

print("\nSaved:")
print("- protein_impact_1000_detailed_hits.csv")
print("- protein_impact_1000_feature_matrix_raw.csv")

print("\nDetailed hits shape:", protein.shape)
print("Raw feature matrix shape:", feature_df.shape)

print("\nProtein impact rule counts:")
print(protein["Protein_impact_rule"].value_counts())

print("\nClinical context counts:")
print(protein["Clinical_gene_context"].value_counts())

print("\nTop exact protein changes:")
print(protein["Protein_change_feature"].value_counts().head(30))