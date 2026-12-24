from pathlib import Path
import pandas as pd
import subprocess
import os


MOB_FEATURE_START = 389
MOB_FEATURE_END = 2548
EXPECTED_MOB_FEATURE_COUNT = 2159


def run_mobsuite(fasta_path, output_dir):
    """
    Run MOB-suite mob_recon on one genome and reproduce the
    historical MOB feature-generation logic.

    Returns:
        dict containing:
            features: dict of raw MOB feature names -> 1
            summary: metadata about the MOB run
            output_dir: output directory
    """

    fasta_path = Path(fasta_path)
    output_dir = Path(output_dir)

    output_dir.mkdir(parents=True, exist_ok=True)

    mob_recon = "/home/hp/miniconda3/envs/mobsuite_env/bin/mob_recon"

    env = os.environ.copy()
    env["PATH"] = (
        "/home/hp/miniconda3/envs/mobsuite_env/bin:"
        "/home/hp/miniconda3/envs/amr_bioinfo/bin:"
        + env.get("PATH", "")
    )

    cmd = [
        mob_recon,
        "-i",
        str(fasta_path),
        "-o",
        str(output_dir),
        "--force",
    ]

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        env=env,
    )

    if result.returncode != 0:
        raise RuntimeError(
            "MOB-suite failed.\n"
            f"STDOUT:\n{result.stdout}\n"
            f"STDERR:\n{result.stderr}"
        )

    return parse_mobsuite_output(output_dir)


def safe_read_table(file):
    try:
        return pd.read_csv(file, sep="\t", dtype=str)
    except Exception:
        return pd.DataFrame()


def _add_values(features, prefix, col, series):
    values = (
        series
        .dropna()
        .astype(str)
        .replace("-", pd.NA)
        .dropna()
        .unique()
    )

    for value in values:
        value = (
            str(value)
            .replace(" ", "_")
            .replace(";", "_")
        )

        feature_name = f"{prefix}{col}_{value}"
        features[feature_name] = 1


def parse_mobsuite_output(output_dir):
    """
    Reproduce the historical 88_parse_mobsuite_1000.py
    feature construction for one isolate.
    """

    output_dir = Path(output_dir)

    mobtyper_file = output_dir / "mobtyper_results.txt"
    contig_file = output_dir / "contig_report.txt"
    mge_file = output_dir / "mge.report.txt"

    plasmid_fastas = list(output_dir.glob("plasmid_*.fasta"))

    mob = safe_read_table(mobtyper_file)
    contig = safe_read_table(contig_file)
    mge = safe_read_table(mge_file)

    features = {}

    # =========================
    # mobtyper_results.txt
    # =========================

    if not mob.empty:

        exact_columns = [
            "primary_cluster_id",
            "secondary_cluster_id",
            "mash_nearest_neighbor",
            "rep_type",
            "relaxase_type",
            "mpf_type",
            "orit_type",
            "predicted_mobility",
            "mobility",
            "plasmid_type",
        ]

        for col in mob.columns:

            clean_col = col.strip()

            if clean_col.lower() in exact_columns:
                _add_values(
                    features,
                    "MOB_",
                    clean_col,
                    mob[col],
                )

        # Historical generic search
        for keyword in [
            "rep",
            "relaxase",
            "mpf",
            "orit",
            "mobility",
            "cluster",
        ]:

            matching_cols = [
                c for c in mob.columns
                if keyword.lower() in c.lower()
            ]

            for col in matching_cols:
                _add_values(
                    features,
                    "MOB_",
                    col,
                    mob[col],
                )

    # =========================
    # contig_report.txt
    # =========================

    if not contig.empty:

        for keyword in [
            "rep",
            "relaxase",
            "mpf",
            "orit",
            "mobility",
            "cluster",
        ]:

            matching_cols = [
                c for c in contig.columns
                if keyword.lower() in c.lower()
            ]

            for col in matching_cols:
                _add_values(
                    features,
                    "MOB_contig_",
                    col,
                    contig[col],
                )

    # =========================
    # mge.report.txt
    # =========================

    if not mge.empty:

        for col in mge.columns:

            if any(
                k in col.lower()
                for k in [
                    "type",
                    "family",
                    "subtype",
                    "element",
                ]
            ):
                _add_values(
                    features,
                    "MOB_MGE_",
                    col,
                    mge[col],
                )

    # =========================
    # Historical MOB_feature_count
    # =========================

    mob_feature_count = len(features)

    summary = {
        "MOB_plasmid_fasta_count": len(plasmid_fastas),
        "MOB_mobtyper_rows": mob.shape[0],
        "MOB_contig_rows": contig.shape[0],
        "MOB_mge_rows": mge.shape[0],
        "MOB_mge_feature_count": mge.shape[0],
        "MOB_raw_feature_count": mob_feature_count,
    }

    return {
        "features": features,
        "summary": summary,
        "output_dir": output_dir,
    }


def build_frozen_mob_vector(features, feature_order):
    """
    Convert raw MOB features into the exact frozen 2159-feature block.
    """

    expected_features = list(
        feature_order[MOB_FEATURE_START:MOB_FEATURE_END]
    )

    if len(expected_features) != EXPECTED_MOB_FEATURE_COUNT:
        raise ValueError(
            f"Expected {EXPECTED_MOB_FEATURE_COUNT} frozen MOB features, "
            f"found {len(expected_features)}"
        )

    vector = []

    # Only features belonging to the frozen production vocabulary
    # are projected into the model. New MOB-suite/database features
    # are intentionally ignored so the trained model remains frozen.
    for feature in expected_features:
        vector.append(
            1 if feature in features else 0
        )

    return vector
