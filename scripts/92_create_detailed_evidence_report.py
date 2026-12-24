import pandas as pd
from sklearn.model_selection import train_test_split
from pathlib import Path

# ==========================
# Load source files
# ==========================

master = pd.read_csv(
    "master_clinical_feature_matrix_mlst_mic_mob.csv",
    dtype=str,
    low_memory=False
)

amr = pd.read_csv(
    "amrfinder_1000_all_hits.csv",
    dtype=str,
    low_memory=False
)

plasm = pd.read_csv(
    "plasmidfinder_1000_all_hits.csv",
    dtype=str,
    low_memory=False
)

snp = pd.read_csv(
    "snpeff_impact_1000_all_hits.csv",
    dtype=str,
    low_memory=False
)

variants = pd.read_csv(
    "target_variant_1000_all_hits.csv",
    dtype=str,
    low_memory=False
)

pred = pd.read_csv(
    "calibrated_confidence_predictions.csv",
    dtype=str
)

safety = pd.read_csv(
    "final_clinical_safety_table.csv",
    dtype=str
)

print("Master:", master.shape)
print("Predictions:", pred.shape)
print("Safety:", safety.shape)

# ==========================
# Recreate same 20% test set
# ==========================

y = master["Ampicillin_label"]

train_df, test_df = train_test_split(
    master,
    test_size=0.2,
    random_state=42,
    stratify=y
)

test_df = test_df.reset_index(drop=True)
pred = pred.reset_index(drop=True)
safety = safety.reset_index(drop=True)

# Remove duplicate columns from safety/pred before concat
safety = safety.loc[:, ~safety.columns.duplicated()]
pred = pred.loc[:, ~pred.columns.duplicated()]

summary = pd.concat(
    [
        test_df.reset_index(drop=True),
        pred,
        safety
    ],
    axis=1
)

# Remove duplicate columns after concat
summary = summary.loc[:, ~summary.columns.duplicated()]

# ==========================
# Helper functions
# ==========================

def clean_list(values, limit=80):
    cleaned = []

    for v in values:
        if pd.notna(v) and str(v).strip() not in ["", "nan", "NaN"]:
            cleaned.append(str(v).strip())

    cleaned = sorted(set(cleaned))
    return "; ".join(cleaned[:limit])


def mutation_summary(df, limit=80):
    items = []

    for _, row in df.head(limit).iterrows():

        gene = str(row.get("Gene", ""))
        pos = str(row.get("Position", ""))
        ref = str(row.get("REF", ""))
        alt = str(row.get("ALT", ""))
        effect = str(row.get("Effect", ""))
        impact = str(row.get("Impact", ""))
        chrom = str(row.get("Chromosome", ""))

        items.append(
            f"{gene} | chromosome={chrom} | position={pos} | {ref}>{alt} | effect={effect} | impact={impact}"
        )

    return "; ".join(items)


def variant_summary(df, limit=80):
    items = []

    for _, row in df.head(limit).iterrows():

        region = str(row.get("Region_name", ""))
        contig = str(row.get("Contig", ""))
        pos = str(row.get("Position", ""))
        ref = str(row.get("REF", ""))
        alt = str(row.get("ALT", ""))
        qual = str(row.get("QUAL", ""))

        items.append(
            f"{region} | contig={contig} | position={pos} | {ref}>{alt} | QUAL={qual}"
        )

    return "; ".join(items)


def is_present(value):
    if pd.isna(value):
        return False

    s = str(value).strip()

    if s in ["1", "1.0", "True", "true", "TRUE"]:
        return True

    try:
        return float(s) > 0
    except:
        return False


def present_mob_features(row, limit=120):
    present = []

    for col in row.index:
        if col.startswith("MOB_") and col != "MOB_feature_count":
            if is_present(row[col]):
                present.append(col)

    present = sorted(set(present))
    return "; ".join(present[:limit])


def mob_transfer_risk_from_features(mob_text):
    if "MOB_predicted_mobility_conjugative" in mob_text:
        return "HIGH transfer risk - conjugative plasmid evidence detected"

    if "MOB_predicted_mobility_mobilizable" in mob_text:
        return "MODERATE transfer risk - mobilizable plasmid evidence detected"

    if "MOB_predicted_mobility_non-mobilizable" in mob_text:
        return "LOWER transfer risk - non-mobilizable plasmid evidence detected"

    return "Transfer risk not clearly determined from MOB-suite features"


def resistance_context(gene):
    gene = str(gene)

    if gene in ["ompC", "ompF"]:
        return "Porin/permeability context"

    if gene in ["marR", "acrR", "soxS", "rob", "acrA", "acrB", "tolC"]:
        return "Efflux/regulatory context"

    if gene in ["ampC"]:
        return "Beta-lactamase/chromosomal ampC context"

    if gene in ["ftsI"]:
        return "PBP/beta-lactam target context"

    return "Other/unknown AMR context"


def mutation_context_summary(df, limit=80):
    items = []

    for _, row in df.head(limit).iterrows():
        gene = str(row.get("Gene", ""))
        effect = str(row.get("Effect", ""))
        impact = str(row.get("Impact", ""))
        pos = str(row.get("Position", ""))
        ref = str(row.get("REF", ""))
        alt = str(row.get("ALT", ""))

        items.append(
            f"{gene} position {pos} {ref}>{alt} | {effect} | {impact} | {resistance_context(gene)}"
        )

    return "; ".join(items)

# ==========================
# Build detailed reports
# ==========================

reports = []

for idx, row in summary.iterrows():

    assembly = row.get("Assembly", "")

    amr_hits = amr[
        amr["Assembly"] == assembly
    ].copy()

    plasmid_hits = plasm[
        plasm["Assembly"] == assembly
    ].copy()

    snp_hits = snp[
        snp["Assembly"] == assembly
    ].copy()

    variant_hits = variants[
        variants["Assembly"] == assembly
    ].copy()

    genes = clean_list(
        amr_hits["Element symbol"].tolist()
        if "Element symbol" in amr_hits.columns else [],
        limit=100
    )

    plasmids = clean_list(
        plasmid_hits["Feature"].tolist()
        if "Feature" in plasmid_hits.columns else [],
        limit=100
    )

    mob_text = present_mob_features(
        row,
        limit=150
    )

    report = {
        "Isolate": row.get("Isolate", ""),
        "Assembly": assembly,

        "True_label": row.get("Ampicillin_label", ""),
        "ST": row.get("ST", ""),

        "MIC_mg_L": row.get("MIC_mg_L", ""),
        "MIC_category": row.get("MIC_category", ""),
        "MIC_borderline_flag": row.get("MIC_borderline_flag", ""),

        "Prediction": row.get("Calibrated_prediction", ""),
        "Calibrated_R_probability": row.get("Calibrated_R_probability", ""),
        "Calibrated_confidence": row.get("Calibrated_confidence", ""),
        "Clinical_confidence_warning": row.get("Clinical_confidence_warning", ""),
        "OOD_warning": row.get("OOD_warning", ""),
        "Final_hospital_recommendation": row.get("Final_hospital_recommendation", ""),

        "AMRFinder_gene_count": len(set(amr_hits["Element symbol"].dropna())) if "Element symbol" in amr_hits.columns else 0,
        "AMRFinder_exact_genes": genes,

        "AMRFinder_detailed_hits": clean_list(
            (
                amr_hits["Element symbol"].astype(str)
                + " | class="
                + amr_hits["Class"].astype(str)
                + " | subclass="
                + amr_hits["Subclass"].astype(str)
                + " | identity="
                + amr_hits["% Identity to reference"].astype(str)
                + " | coverage="
                + amr_hits["% Coverage of reference"].astype(str)
            ).tolist()
            if all(c in amr_hits.columns for c in ["Element symbol", "Class", "Subclass", "% Identity to reference", "% Coverage of reference"])
            else [],
            limit=100
        ),

        "PlasmidFinder_count": len(set(plasmid_hits["Feature"].dropna())) if "Feature" in plasmid_hits.columns else 0,
        "PlasmidFinder_exact_features": plasmids,

        "SnpEff_mutation_hit_count": len(snp_hits),
        "SnpEff_exact_mutations": mutation_summary(
            snp_hits,
            limit=100
        ),

        "SnpEff_context_interpretation": mutation_context_summary(
            snp_hits,
            limit=100
        ),

        "Target_variant_hit_count": len(variant_hits),
        "Target_variants_exact": variant_summary(
            variant_hits,
            limit=100
        ),

        "MOB_feature_count": row.get("MOB_feature_count", ""),
        "MOB_transfer_risk_interpretation": mob_transfer_risk_from_features(mob_text),
        "MOB_exact_features": mob_text
    }

    reports.append(report)

# ==========================
# Save
# ==========================

out = pd.DataFrame(reports)

out.to_csv(
    "detailed_clinical_evidence_report.csv",
    index=False
)

print("\nSaved: detailed_clinical_evidence_report.csv")
print("Rows:", len(out))
print("Columns:", out.shape[1])

print("\nMOB exact feature non-empty count:")
print((out["MOB_exact_features"].astype(str).str.len() > 0).sum())

print("\nTransfer risk counts:")
print(out["MOB_transfer_risk_interpretation"].value_counts())

print("\nPreview:")
print(out.head(3))