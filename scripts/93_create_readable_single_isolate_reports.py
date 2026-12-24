import pandas as pd
from pathlib import Path

# ==========================
# Load detailed report
# ==========================

df = pd.read_csv(
    "detailed_clinical_evidence_report.csv",
    dtype=str,
    low_memory=False
)

print("Reports:", df.shape)

# ==========================
# Output folder
# ==========================

outdir = Path(
    "clinical_isolate_reports"
)

outdir.mkdir(exist_ok=True)

# ==========================
# Create report per isolate
# ==========================

for _, row in df.iterrows():

    isolate = str(
        row["Isolate"]
    )

    assembly = str(
        row["Assembly"]
    )

    report = f"""
=========================================================
E. coli Ampicillin Resistance Clinical Evidence Report
=========================================================

ISOLATE
---------------------------------------------------------
Isolate: {isolate}
Assembly: {assembly}

PREDICTION
---------------------------------------------------------
Predicted phenotype:
{row.get('Prediction','')}

True phenotype:
{row.get('True_label','')}

Resistance probability:
{row.get('Calibrated_R_probability','')}

Confidence:
{row.get('Calibrated_confidence','')}

Confidence warning:
{row.get('Clinical_confidence_warning','')}

OOD warning:
{row.get('OOD_warning','')}

Final recommendation:
{row.get('Final_hospital_recommendation','')}

MIC
---------------------------------------------------------
MIC (mg/L):
{row.get('MIC_mg_L','')}

MIC category:
{row.get('MIC_category','')}

AMR GENES
---------------------------------------------------------
Detected AMR genes:
{row.get('AMRFinder_exact_genes','')}

Detailed AMRFinder hits:
{row.get('AMRFinder_detailed_hits','')}

PLASMIDS
---------------------------------------------------------
Detected plasmid features:
{row.get('PlasmidFinder_exact_features','')}

MUTATIONS
---------------------------------------------------------
SnpEff mutations:
{row.get('SnpEff_exact_mutations','')}

Biological interpretation:
{row.get('SnpEff_context_interpretation','')}

TARGETED VARIANTS
---------------------------------------------------------
{row.get('Target_variants_exact','')}

MOB-SUITE
---------------------------------------------------------
Transfer risk:
{row.get('MOB_transfer_risk_interpretation','')}

MOB feature count:
{row.get('MOB_feature_count','')}

Exact MOB features:
{row.get('MOB_exact_features','')}

=========================================================
Research use only.
Not a substitute for AST/MIC testing.
=========================================================
"""

    report_path = outdir / f"{isolate}.txt"

    with open(
        report_path,
        "w",
        encoding="utf-8"
    ) as f:
        f.write(report)

print()
print("Created reports:")
print(len(df))

print()
print("Folder:")
print(outdir)