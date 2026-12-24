from pathlib import Path
import subprocess
import os
import pandas as pd


INTEGRON_FEATURE_START = 2749
INTEGRON_FEATURE_END = 2767
EXPECTED_FEATURE_COUNT = 18


FROZEN_INTEGRON_FEATURES = [
    "Integron_present",
    "Integron_type_CALIN_present",
    "Integron_type_complete_present",
    "Integron_type_In0_present",
    "Integron_annotation_attC_present",
    "Integron_annotation_intI_present",
    "Integron_annotation_protein_present",
    "Integron_model_attc_4_present",
    "Integron_model_intersection_tyr_intI_present",
    "Integron_total_elements",
    "Integron_unique_integrons",
    "Integron_unique_replicons",
    "Integron_attC_count",
    "Integron_intI_count",
    "Integron_protein_count",
    "Integron_CALIN_count",
    "Integron_complete_count",
    "Integron_In0_count",
]


def run_integronfinder(fasta_path, output_dir):
    """
    Run IntegronFinder using the exact historical production settings.
    """

    fasta_path = Path(fasta_path)
    output_dir = Path(output_dir)

    output_dir.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()

    integron_finder = "/home/hp/miniconda3/envs/integron_env/bin/integron_finder"

    cmd = [
        integron_finder,
        str(fasta_path),
        "--prodigal",
        "/home/hp/miniconda3/envs/integron_env/bin/prodigal",
        "--cmsearch",
        "/home/hp/miniconda3/envs/integron_env/bin/cmsearch",
        "--outdir",
        str(output_dir),
        "--local-max",
        "--cpu",
        "2",
    ]

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        env=env,
    )

    if result.returncode != 0:
        raise RuntimeError(
            "IntegronFinder failed.\n"
            f"STDOUT:\n{result.stdout}\n"
            f"STDERR:\n{result.stderr}"
        )

    return parse_integronfinder_output(output_dir)


def parse_integronfinder_output(output_dir):
    """
    Parse one IntegronFinder output directory and reproduce
    the exact historical 18-feature construction.
    """

    output_dir = Path(output_dir)

    integron_files = sorted(
        output_dir.rglob("*.integrons")
    )

    if not integron_files:
        return {
            "features": {
                feature: 0
                for feature in FROZEN_INTEGRON_FEATURES
            },
            "summary": {
                "Integron_rows": 0,
                "Integron_files": 0,
            },
        }

    frames = []

    for file in integron_files:
        try:
            df = pd.read_csv(
                file,
                sep="\t",
                dtype=str,
                comment="#",
            )

            if not df.empty:
                frames.append(df)

        except Exception as e:
            raise RuntimeError(
                f"Could not read IntegronFinder file {file}: {e}"
            )

    if frames:
        hits = pd.concat(
            frames,
            ignore_index=True,
        )
    else:
        hits = pd.DataFrame()

    features = {
        feature: 0
        for feature in FROZEN_INTEGRON_FEATURES
    }

    if hits.empty:
        return {
            "features": features,
            "summary": {
                "Integron_rows": 0,
                "Integron_files": len(integron_files),
            },
        }

    # =========================
    # Basic presence
    # =========================

    features["Integron_present"] = 1

    # =========================
    # Type-based presence
    # =========================

    if "type" in hits.columns:

        for t in ["CALIN", "complete", "In0"]:
            features[
                f"Integron_type_{t}_present"
            ] = int(
                (hits["type"] == t).any()
            )

    # =========================
    # Annotation-based presence
    # =========================

    if "annotation" in hits.columns:

        for ann in ["attC", "intI", "protein"]:
            features[
                f"Integron_annotation_{ann}_present"
            ] = int(
                (hits["annotation"] == ann).any()
            )

    # =========================
    # Model-based presence
    # =========================

    if "model" in hits.columns:

        for model in [
            "attc_4",
            "intersection_tyr_intI",
        ]:
            features[
                f"Integron_model_{model}_present"
            ] = int(
                (hits["model"] == model).any()
            )

    # =========================
    # Count features
    # =========================

    if "element" in hits.columns:
        features["Integron_total_elements"] = int(
            hits["element"].count()
        )

    if "ID_integron" in hits.columns:
        features["Integron_unique_integrons"] = int(
            hits["ID_integron"].nunique()
        )

    if "ID_replicon" in hits.columns:
        features["Integron_unique_replicons"] = int(
            hits["ID_replicon"].nunique()
        )

    if "annotation" in hits.columns:

        features["Integron_attC_count"] = int(
            (hits["annotation"] == "attC").sum()
        )

        features["Integron_intI_count"] = int(
            (hits["annotation"] == "intI").sum()
        )

        features["Integron_protein_count"] = int(
            (hits["annotation"] == "protein").sum()
        )

    if "type" in hits.columns:

        features["Integron_CALIN_count"] = int(
            (hits["type"] == "CALIN").sum()
        )

        features["Integron_complete_count"] = int(
            (hits["type"] == "complete").sum()
        )

        features["Integron_In0_count"] = int(
            (hits["type"] == "In0").sum()
        )

    summary = {
        "Integron_rows": int(hits.shape[0]),
        "Integron_files": len(integron_files),
    }

    return {
        "features": features,
        "summary": summary,
    }


def build_frozen_integron_vector(features, feature_order):
    """
    Map IntegronFinder features into the exact frozen
    18-feature model block.
    """

    expected = list(
        feature_order[
            INTEGRON_FEATURE_START:INTEGRON_FEATURE_END
        ]
    )

    if len(expected) != EXPECTED_FEATURE_COUNT:
        raise ValueError(
            f"Expected {EXPECTED_FEATURE_COUNT} frozen IntegronFinder "
            f"features, found {len(expected)}."
        )

    if expected != FROZEN_INTEGRON_FEATURES:
        raise ValueError(
            "Frozen IntegronFinder feature order does not match "
            "the expected historical feature order."
        )

    return [
        int(features.get(feature, 0))
        for feature in expected
    ]
