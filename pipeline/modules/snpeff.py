#!/usr/bin/env python3

import re
import subprocess
from pathlib import Path

import pandas as pd


JAVA = Path("/home/hp/miniconda3/envs/amr_bioinfo/bin/java")
SNPEFF_JAR = Path(
    "/home/hp/miniconda3/envs/amr_bioinfo/share/snpeff-5.0-3/snpEff.jar"
)
SNPEFF_DB = "Escherichia_coli_str_k_12_substr_mg1655"


TARGET_GENES = [
    "ompC",
    "ompF",
    "ampC",
    "ftsI",
    "marR",
    "acrR",
    "soxS",
    "rob",
    "acrA",
    "acrB",
    "tolC",
]

IMPORTANT_EFFECTS = [
    "missense_variant",
    "frameshift_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "disruptive_inframe_insertion",
    "disruptive_inframe_deletion",
    "upstream_gene_variant",
]

ALLOWED_UPSTREAM_GENES = [
    "ampC",
    "marR",
    "acrR",
    "soxS",
    "rob",
    "ompC",
    "ompF",
]

FROZEN_SNPEFF_FEATURES = [
    "Gene_acrA_has_missense_variant",
    "Gene_acrB_has_missense_variant",
    "Gene_acrR_has_missense_variant",
    "Gene_acrR_has_stop_gained",
    "Gene_acrR_has_upstream_gene_variant",
    "Gene_ampC_has_frameshift_variant",
    "Gene_ampC_has_missense_variant",
    "Gene_ampC_has_stop_gained",
    "Gene_ampC_has_upstream_gene_variant",
    "Gene_ftsI_has_missense_variant",
    "Gene_marR_has_missense_variant",
    "Gene_marR_has_upstream_gene_variant",
    "Gene_ompC_has_missense_variant",
    "Gene_ompC_has_stop_gained",
    "Gene_ompC_has_upstream_gene_variant",
    "Gene_ompF_has_missense_variant",
    "Gene_ompF_has_stop_gained",
    "Gene_ompF_has_upstream_gene_variant",
    "Gene_rob_has_missense_variant",
    "Gene_rob_has_upstream_gene_variant",
    "Gene_soxS_has_missense_variant",
    "Gene_soxS_has_stop_gained",
    "Gene_soxS_has_upstream_gene_variant",
    "Gene_tolC_has_missense_variant",
]


def validate_tools():
    if not JAVA.exists():
        raise FileNotFoundError(f"Java executable not found: {JAVA}")

    if not SNPEFF_JAR.exists():
        raise FileNotFoundError(f"SnpEff JAR not found: {SNPEFF_JAR}")

    result = subprocess.run(
        [str(JAVA), "-jar", str(SNPEFF_JAR), "-version"],
        capture_output=True,
        text=True,
        check=True,
    )

    version_text = (result.stdout + result.stderr).strip()

    if "5.0" not in version_text:
        raise RuntimeError(
            f"Unexpected SnpEff version. Expected 5.0.x, got:\n{version_text}"
        )

    return version_text


def fix_chromosome_name(input_vcf, output_vcf):
    input_vcf = Path(input_vcf)
    output_vcf = Path(output_vcf)

    with input_vcf.open() as infile, output_vcf.open("w") as outfile:
        for line in infile:
            if line.startswith("NC_000913.3"):
                line = line.replace("NC_000913.3", "Chromosome", 1)
            outfile.write(line)


def run_snpeff(input_vcf, output_vcf):
    cmd = [
        str(JAVA),
        "-jar",
        str(SNPEFF_JAR),
        SNPEFF_DB,
        str(input_vcf),
    ]

    with open(output_vcf, "w") as out:
        subprocess.run(
            cmd,
            stdout=out,
            stderr=subprocess.DEVNULL,
            check=True,
        )


def parse_snpeff_vcf(snpeff_vcf, assembly):
    records = []

    with open(snpeff_vcf) as f:
        for line in f:
            if line.startswith("#"):
                continue

            cols = line.rstrip("\n").split("\t")

            if len(cols) < 8:
                continue

            chrom = cols[0]
            pos = cols[1]
            ref = cols[3]
            alt = cols[4]
            info = cols[7]

            ann_match = re.search(r"ANN=([^;]+)", info)

            if not ann_match:
                continue

            ann_entries = ann_match.group(1).split(",")

            for ann in ann_entries:
                fields = ann.split("|")

                if len(fields) < 5:
                    continue

                effect = fields[1]
                impact = fields[2]
                gene = fields[3]
                hgvs_p = fields[10] if len(fields) > 10 else ""

                if gene not in TARGET_GENES:
                    continue

                if effect not in IMPORTANT_EFFECTS:
                    continue

                if (
                    effect == "upstream_gene_variant"
                    and gene not in ALLOWED_UPSTREAM_GENES
                ):
                    continue

                feature = f"Gene_{gene}_has_{effect}"

                if effect in [
                    "stop_gained",
                    "frameshift_variant",
                    "start_lost",
                    "stop_lost"
                ]:
                    protein_impact_rule = "HIGH_DISRUPTION"
                elif effect in [
                    "inframe_insertion",
                    "inframe_deletion",
                    "disruptive_inframe_insertion",
                    "disruptive_inframe_deletion"
                ]:
                    protein_impact_rule = "MODERATE_INFRAME_CHANGE"
                elif "Ter" in hgvs_p or "*" in hgvs_p:
                    protein_impact_rule = "HIGH_DISRUPTION"
                elif effect == "missense_variant":
                    protein_impact_rule = "MISSENSE_UNKNOWN_IMPACT"
                else:
                    protein_impact_rule = "UNKNOWN"

                if gene in ["ompC", "ompF"]:
                    clinical_gene_context = "PORIN_PERMEABILITY"
                elif gene in ["marR", "acrR", "soxS", "rob"]:
                    clinical_gene_context = "EFFLUX_REGULATORY"
                elif gene in ["acrA", "acrB", "tolC"]:
                    clinical_gene_context = "EFFLUX_PUMP"
                elif gene == "ampC":
                    clinical_gene_context = "BETA_LACTAMASE_AMP_C"
                elif gene == "ftsI":
                    clinical_gene_context = "PBP_BETA_LACTAM_TARGET"
                else:
                    clinical_gene_context = "OTHER"

                protein_change_feature = (
                    "ProteinImpact_"
                    + gene
                    + "_"
                    + effect
                    + "_"
                    + hgvs_p
                ).replace("p.", "").replace(" ", "_")

                records.append(
                    {
                        "Assembly": assembly,
                        "Chromosome": chrom,
                        "Position": pos,
                        "REF": ref,
                        "ALT": alt,
                        "Gene": gene,
                        "Effect": effect,
                        "Impact": impact,
                        "Feature": feature,
                        "HGVS_p": hgvs_p,
                        "Protein_impact_rule": protein_impact_rule,
                        "Clinical_gene_context": clinical_gene_context,
                        "Protein_change_feature": protein_change_feature,
                    }
                )

    return records


def build_feature_matrix(snpeff_vcf, assembly):
    records = parse_snpeff_vcf(snpeff_vcf, assembly)

    matrix = pd.DataFrame(
        0,
        index=[0],
        columns=FROZEN_SNPEFF_FEATURES,
        dtype=int,
    )

    for record in records:
        feature = record["Feature"]
        if feature in matrix.columns:
            matrix.at[0, feature] = 1

    matrix["SnpEff_impact_feature_count"] = int(
        matrix[FROZEN_SNPEFF_FEATURES].sum(axis=1).iloc[0]
    )

    return matrix, records


def run(input_vcf, assembly, work_dir):
    input_vcf = Path(input_vcf)
    work_dir = Path(work_dir)

    if not input_vcf.exists():
        raise FileNotFoundError(f"Input VCF not found: {input_vcf}")

    work_dir.mkdir(parents=True, exist_ok=True)

    fixed_vcf = work_dir / f"{assembly}.fixed.vcf"
    snpeff_vcf = work_dir / f"{assembly}.snpeff.vcf"

    fix_chromosome_name(input_vcf, fixed_vcf)

    run_snpeff(fixed_vcf, snpeff_vcf)

    matrix, records = build_feature_matrix(
        snpeff_vcf,
        assembly,
    )

    return {
        "matrix": matrix,
        "records": records,
        "fixed_vcf": fixed_vcf,
        "snpeff_vcf": snpeff_vcf,
        "version": validate_tools(),
    }


if __name__ == "__main__":
    import sys

    if len(sys.argv) != 4:
        raise SystemExit(
            "Usage: snpeff.py <input_vcf> <assembly> <work_dir>"
        )

    result = run(
        sys.argv[1],
        sys.argv[2],
        sys.argv[3],
    )

    print("SnpEff version:", result["version"])
    print("SnpEff records:", len(result["records"]))
    print("SnpEff features:", len(FROZEN_SNPEFF_FEATURES))
    print(
        "SnpEff nonzero features:",
        int(result["matrix"][FROZEN_SNPEFF_FEATURES].sum(axis=1).iloc[0]),
    )
    print(
        "SnpEff impact feature count:",
        int(result["matrix"]["SnpEff_impact_feature_count"].iloc[0]),
    )
    print("SNPEFF MODULE: OK")
