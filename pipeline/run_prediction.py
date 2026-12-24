from pathlib import Path
import sys
import joblib
import json
import subprocess
import pandas as pd
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))

from modules.feature_vector import FrozenFeatureVector
from modules.amrfinder import AMRFinderModule
from modules.mobsuite import run_mobsuite, parse_mobsuite_output, build_frozen_mob_vector
from modules.integronfinder import run_integronfinder, build_frozen_integron_vector
from modules.protein_v2 import build_single_isolate_vector
from modules.snpeff import run as run_snpeff
from modules.plasmidfinder import run_plasmidfinder


BASE = Path(__file__).parent
MODEL_DIR = BASE / "model"
WORK_DIR = BASE / "work" / "prediction"
WORK_DIR.mkdir(parents=True, exist_ok=True)

REFERENCE = BASE.parent / "reference_genome" / "GCF_000005845.2_ASM584v2_genomic.fna"

BWA = "/home/hp/miniconda3/envs/amr_bioinfo/bin/bwa"
SAMTOOLS = "/home/hp/miniconda3/envs/amr_bioinfo/bin/samtools"
BCFTOOLS = "/home/hp/miniconda3/envs/bcftools_env/bin/bcftools"


def make_evidence_report(
    amr,
    amr_hits,
    amr_features,
    plasmid_features,
    snpeff_result,
    mob_result,
    protein_vector,
    integron_result,
    feature_order,
    X,
):
    """Build JSON-safe biological evidence without changing model features."""

    # AMRFinder evidence
    amr_evidence = amr.evidence(amr_hits)

    # SnpEff records
    snpeff_records = []
    for record in snpeff_result.get("records", []):
        clean = {}
        for key, value in record.items():
            if pd.isna(value):
                clean[key] = ""
            elif isinstance(value, (np.integer, np.floating)):
                clean[key] = value.item()
            else:
                clean[key] = str(value)
        snpeff_records.append(clean)

    # MOB evidence: keep exact detected frozen features plus summary
    mob_exact_features = sorted([
        feature
        for feature in mob_result.get("features", {})
        if feature in feature_order[389:2548]
    ])

    # Protein V2 evidence: keep only nonzero frozen features
    protein_features = []
    for feature in feature_order[2548:2749]:
        value = protein_vector.iloc[0][feature]
        if value != 0:
            if isinstance(value, (np.integer, np.floating)):
                value = value.item()
            protein_features.append({
                "feature": feature,
                "value": value
            })

    # Integron evidence
    integron_features = {}
    for feature, value in integron_result.get("features", {}).items():
        if value != 0:
            if isinstance(value, (np.integer, np.floating)):
                value = value.item()
            integron_features[feature] = value

    # Top active model features by global mean XGBoost importance
    model = load_model()
    estimators = getattr(model, "calibrated_classifiers_", [])
    importance_arrays = []

    for calibrated in estimators:
        estimator = getattr(calibrated, "estimator", None)
        if estimator is None:
            estimator = getattr(calibrated, "base_estimator", None)
        if estimator is not None and hasattr(estimator, "feature_importances_"):
            importance_arrays.append(estimator.feature_importances_)

    top_active_features = []
    if importance_arrays:
        mean_importance = np.mean(importance_arrays, axis=0)

        active_indices = [
            i for i, feature in enumerate(feature_order)
            if X.iloc[0][feature] != 0
        ]

        active_indices.sort(
            key=lambda i: mean_importance[i],
            reverse=True
        )

        for i in active_indices[:20]:
            top_active_features.append({
                "feature": feature_order[i],
                "importance": float(mean_importance[i])
            })

    return {
        "AMRFinder": {
            "feature_count": len(amr_features),
            "detected_features": sorted(amr_features),
            "evidence": amr_evidence,
        },
        "PlasmidFinder": {
            "feature_count": len(plasmid_features),
            "detected_features": sorted(plasmid_features),
        },
        "SnpEff": {
            "record_count": len(snpeff_records),
            "records": snpeff_records,
        },
        "MOB_suite": {
            "summary": mob_result.get("summary", {}),
            "frozen_feature_count": len(mob_exact_features),
            "exact_frozen_features": mob_exact_features,
        },
        "Protein_V2": {
            "nonzero_feature_count": len(protein_features),
            "features": protein_features,
        },
        "IntegronFinder": {
            "summary": integron_result.get("summary", {}),
            "nonzero_features": integron_features,
        },
        "model_explanation": {
            "top_active_features_by_mean_xgboost_importance":
                top_active_features
        }
    }


def load_feature_order():
    return joblib.load(MODEL_DIR / "final_model_feature_order.pkl")


def load_model():
    return joblib.load(MODEL_DIR / "final_xgboost_calibrated_model.pkl")


def run_variant_calling(fasta, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)

    bam = work_dir / "aligned.sorted.bam"
    bai = Path(str(bam) + ".bai")
    vcf = work_dir / "variants.vcf"

    if not bam.exists():
        sam = work_dir / "aligned.sam"

        subprocess.run(
            [
                BWA,
                "mem",
                str(REFERENCE),
                str(fasta),
            ],
            stdout=open(sam, "w"),
            check=True,
        )

        subprocess.run(
            [
                SAMTOOLS,
                "sort",
                "-o",
                str(bam),
                str(sam),
            ],
            check=True,
        )

        sam.unlink()

    if not bai.exists():
        subprocess.run(
            [SAMTOOLS, "index", str(bam)],
            check=True,
        )

    if not vcf.exists():
        mpileup = subprocess.Popen(
            [BCFTOOLS, "mpileup", "-f", str(REFERENCE), str(bam)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )

        call = subprocess.Popen(
            [BCFTOOLS, "call", "-mv", "-Ov", "-o", str(vcf)],
            stdin=mpileup.stdout,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )

        call.communicate()
        mpileup.wait()

        if mpileup.returncode != 0 or call.returncode != 0:
            raise RuntimeError("bcftools variant calling failed.")

    return vcf


def main():
    if len(sys.argv) != 2:
        raise SystemExit(
            "Usage: python FINAL_PIPELINE/run_prediction.py <genome.fasta>"
        )

    fasta = Path(sys.argv[1]).resolve()

    if not fasta.exists():
        raise FileNotFoundError(f"FASTA not found: {fasta}")

    assembly = fasta.stem
    feature_order = load_feature_order()

    if len(feature_order) != 2767:
        raise RuntimeError("Frozen feature order is not 2767 features.")

    fv = FrozenFeatureVector(MODEL_DIR / "final_model_feature_order.pkl")

    print(f"Input FASTA: {fasta}")
    print("Frozen feature count:", len(feature_order))

    # ---------------------------------------------------------
    # AMRFinderPlus
    # ---------------------------------------------------------
    print("\n[1/6] AMRFinderPlus")
    amr = AMRFinderModule(fv)
    amr_result = amr.run(fasta, WORK_DIR / "amrfinder")
    amr_hits = amr.parse(amr_result)
    amr_vector, amr_features = amr.build_features(amr_hits)

    amr_vector = fv.set_features(
    amr_vector,
    {name: 1 for name in amr_features}
)

    # ---------------------------------------------------------
    # PlasmidFinder
    # ---------------------------------------------------------
    print("\n[2/6] PlasmidFinder")
    plasmid_features = run_plasmidfinder(
        fasta,
        WORK_DIR / "plasmidfinder"
    )

    print(f"PlasmidFinder features: {len(plasmid_features)}")

    amr_vector = fv.set_features(
        amr_vector,
        {feature: 1 for feature in plasmid_features}
    )

    # ---------------------------------------------------------
    # Target variants + SnpEff
    # ---------------------------------------------------------
    print("\n[3/6] Target variants + SnpEff")
    vcf = run_variant_calling(
        fasta,
        WORK_DIR / "variants"
    )

    snpeff_result = run_snpeff(
        vcf,
        assembly,
        WORK_DIR / "snpeff"
    )

    # ---------------------------------------------------------
    # MOB-suite
    # ---------------------------------------------------------
    print("\n[4/6] MOB-suite")
    mob_out = WORK_DIR / "mobsuite"
    run_mobsuite(fasta, mob_out)
    mob_result = parse_mobsuite_output(mob_out)
    mob_features = mob_result["features"]
    mob_summary = mob_result["summary"]

    mob_vector = build_frozen_mob_vector(
        mob_features,
        feature_order
    )

    mob_values = {
        feature_order[i]: mob_vector[i - 389]
        for i in range(389, 2548)
        if mob_vector[i - 389] != 0
    }
    fv.set_features(amr_vector, mob_values)

    # ---------------------------------------------------------
    # Protein V2
    # ---------------------------------------------------------
    print("\n[5/6] Protein V2")
    protein_hits = pd.DataFrame(
        snpeff_result["records"]
    )

    protein_vector = build_single_isolate_vector(
        protein_hits,
        assembly
    )

    protein_values = {
        feature_order[i]: protein_vector.iloc[0][feature_order[i]]
        for i in range(2548, 2749)
        if protein_vector.iloc[0][feature_order[i]] != 0
    }

    fv.set_features(amr_vector, protein_values)

    # ---------------------------------------------------------
    # IntegronFinder
    # ---------------------------------------------------------
    print("\n[6/6] IntegronFinder")
    integron_out = WORK_DIR / "integronfinder"
    integron_result = run_integronfinder(
        fasta,
        integron_out
    )

    integron_vector = build_frozen_integron_vector(
        integron_result["features"],
        feature_order
    )

    integron_values = {
        feature_order[i]: integron_vector[i - 2749]
        for i in range(2749, 2767)
        if integron_vector[i - 2749] != 0
    }

    fv.set_features(amr_vector, integron_values)

    # ---------------------------------------------------------
    # Final vector
    # ---------------------------------------------------------
    X = fv.validate(amr_vector)

    if X.shape != (1, 2767):
        raise RuntimeError(f"Unexpected final vector shape: {X.shape}")

    print("\nFinal feature vector:", X.shape)
    print("Nonzero features:", int((X.iloc[0] != 0).sum()))

    # ---------------------------------------------------------
    # Model prediction
    # ---------------------------------------------------------
    model = load_model()

    probability = float(model.predict_proba(X)[0, 1])
    prediction = int(probability >= 0.5)

    label = "RESISTANT" if prediction == 1 else "SUSCEPTIBLE"

    print("\n==============================")
    print("PREDICTION")
    print("==============================")
    print("Call:", label)
    print("Resistance probability:", round(probability, 6))
    print("Susceptibility probability:", round(1 - probability, 6))
    print("==============================")

    active_features = [
        feature
        for feature in feature_order
        if X.iloc[0][feature] != 0
    ]

    evidence = make_evidence_report(
        amr=amr,
        amr_hits=amr_hits,
        amr_features=amr_features,
        plasmid_features=plasmid_features,
        snpeff_result=snpeff_result,
        mob_result=mob_result,
        protein_vector=protein_vector,
        integron_result=integron_result,
        feature_order=feature_order,
        X=X,
    )

    output = {
        "input_fasta": str(fasta),
        "prediction": label,
        "resistance_probability": probability,
        "susceptibility_probability": 1 - probability,
        "feature_count": 2767,
        "nonzero_features": len(active_features),
        "active_features": active_features,
        "evidence": evidence,
        "recommendation": "Confirm with phenotypic AST/MIC before clinical use.",
    }

    output_path = BASE / "output" / "prediction.json"
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w") as f:
        json.dump(output, f, indent=2)

    print("\nSaved:", output_path)


if __name__ == "__main__":
    main()
