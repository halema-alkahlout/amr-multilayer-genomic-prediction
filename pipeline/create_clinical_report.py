import json
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path(__file__).parent
INPUT = BASE / "output" / "prediction.json"
OUTPUT = BASE / "output" / "clinical_report.txt"

with open(INPUT, encoding="utf-8") as f:
    d = json.load(f)

e = d["evidence"]


def pct(x):
    return f"{x * 100:.1f}%"


def section(title):
    return (
        "\n"
        + "=" * 65
        + "\n"
        + title
        + "\n"
        + "-" * 65
        + "\n"
    )


lines = []

lines.append("=" * 65)
lines.append("E. coli AMPICILLIN RESISTANCE GENOMIC PREDICTION REPORT")
lines.append("=" * 65)

lines.append(section("INPUT"))
lines.append(f"FASTA: {d['input_fasta']}")
lines.append(f"Frozen model features: {d['feature_count']}")
lines.append(f"Active features: {d['nonzero_features']}")

lines.append(section("AMPICILLIN PREDICTION"))
lines.append(f"Predicted phenotype: {d['prediction']}")
lines.append(f"Resistance probability: {pct(d['resistance_probability'])}")
lines.append(f"Susceptibility probability: {pct(d['susceptibility_probability'])}")

lines.append(section("MODEL-IMPORTANT ACTIVE FEATURES"))
lines.append(
    "These are features with the highest mean XGBoost importance among "
    "features active in this isolate. Predictive importance does not by "
    "itself establish biological causality for ampicillin resistance."
)

for x in e["model_explanation"]["top_active_features_by_mean_xgboost_importance"]:
    lines.append(
        f"- {x['feature']} | importance={x['importance']:.6f}"
    )

lines.append(section("AMRFINDERPLUS"))
lines.append(
    f"Detected AMRFinder features: "
    f"{e['AMRFinder']['feature_count']}"
)

for feature in e["AMRFinder"]["detected_features"]:
    lines.append(f"- {feature}")

lines.append("\nDetailed AMRFinder evidence:")
for x in e["AMRFinder"]["evidence"]:
    lines.append(
        f"- {x['element_symbol']} | "
        f"class={x['class']} | "
        f"subclass={x['subclass']} | "
        f"identity={x['identity_percent']} | "
        f"coverage={x['coverage_percent']}"
    )

lines.append(section("PLASMIDFINDER"))
lines.append(
    f"Detected plasmid features: "
    f"{e['PlasmidFinder']['feature_count']}"
)

for feature in e["PlasmidFinder"]["detected_features"]:
    lines.append(f"- {feature}")

lines.append(section("TARGETED VARIANTS / SNPEFF"))

records = e["SnpEff"]["records"]

gene_counts = Counter(r.get("Gene", "") for r in records)
context_counts = Counter(
    r.get("Clinical_gene_context", "")
    for r in records
)

lines.append(f"Relevant SnpEff records: {len(records)}")
lines.append("\nRecords by gene:")

for gene, count in gene_counts.most_common():
    if gene:
        lines.append(f"- {gene}: {count}")

lines.append("\nRecords by biological context:")
for context, count in context_counts.most_common():
    if context:
        lines.append(f"- {context}: {count}")

lines.append("\nProtein-level changes detected:")
for r in records:
    hgvs = r.get("HGVS_p", "")
    if hgvs:
        lines.append(
            f"- {r.get('Gene','')} | "
            f"{r.get('Effect','')} | "
            f"{hgvs} | "
            f"context={r.get('Clinical_gene_context','')}"
        )

lines.append(section("PROTEIN V2"))

protein = {
    x["feature"]: x["value"]
    for x in e["Protein_V2"]["features"]
}

for feature, value in protein.items():
    lines.append(f"- {feature}: {value}")

lines.append(section("MOB-SUITE"))

for key, value in e["MOB_suite"]["summary"].items():
    lines.append(f"{key}: {value}")

lines.append(
    f"\nFrozen MOB features active: "
    f"{e['MOB_suite']['frozen_feature_count']}"
)

for feature in e["MOB_suite"]["exact_frozen_features"]:
    lines.append(f"- {feature}")

lines.append(section("INTEGRONFINDER"))

for key, value in e["IntegronFinder"]["summary"].items():
    lines.append(f"{key}: {value}")

for key, value in e["IntegronFinder"]["nonzero_features"].items():
    lines.append(f"- {key}: {value}")

lines.append(section("CLINICAL / SAFETY INTERPRETATION"))

lines.append(
    "The prediction is generated from the frozen calibrated XGBoost "
    "ampicillin model using genomic features extracted from the input "
    "FASTA sequence."
)

lines.append(
    "The probability is a model output and should not be interpreted "
    "as a clinically validated probability of treatment failure."
)

lines.append(
    "Model-important genomic features may represent predictive "
    "correlates rather than direct causal mechanisms of ampicillin "
    "resistance."
)

lines.append(
    "Phenotypic antimicrobial susceptibility testing (AST), with MIC "
    "determination where appropriate, remains necessary for clinical "
    "confirmation."
)

lines.append(section("FINAL RECOMMENDATION"))

lines.append(
    "Confirm the predicted ampicillin phenotype with phenotypic "
    "AST/MIC before clinical use."
)

lines.append("")
lines.append("Research use only.")
lines.append("Not a substitute for phenotypic AST/MIC testing.")
lines.append("")

with open(OUTPUT, "w", encoding="utf-8") as f:
    f.write("\n".join(lines))

print("Created:", OUTPUT)
