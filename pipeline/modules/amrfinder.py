#!/usr/bin/env python3

import os
import subprocess
import tempfile
from pathlib import Path

import pandas as pd


AMRFINDER = "/home/hp/miniconda3/envs/amr_env/bin/amrfinder"


class AMRFinderModule:

    def __init__(self, feature_builder):
        self.feature_builder = feature_builder

        if not os.path.isfile(AMRFINDER):
            raise FileNotFoundError(
                f"AMRFinder executable not found: {AMRFINDER}"
            )

    def run(self, fasta, work_dir):

        fasta = Path(fasta).resolve()
        work_dir = Path(work_dir).resolve()
        work_dir.mkdir(parents=True, exist_ok=True)

        if not fasta.exists():
            raise FileNotFoundError(
                f"FASTA file not found: {fasta}"
            )

        output_file = work_dir / "amrfinder.tsv"

        command = [
            AMRFINDER,
            "-n",
            str(fasta),
            "-O",
            "Escherichia",
            "--database",
            "/home/hp/miniconda3/envs/amr_env/share/amrfinderplus/data/latest",
            "-o",
            str(output_file),
        ]

        result = subprocess.run(
            command,
            capture_output=True,
            text=True
        )

        if result.returncode != 0:
            raise RuntimeError(
                "AMRFinderPlus failed.\n\n"
                f"STDOUT:\n{result.stdout}\n\n"
                f"STDERR:\n{result.stderr}"
            )

        if not output_file.exists():
            raise RuntimeError(
                "AMRFinderPlus completed but did not create "
                "the expected output file."
            )

        return output_file

    def parse(self, output_file):

        try:
            df = pd.read_csv(
                output_file,
                sep="\t"
            )
        except Exception as e:
            raise RuntimeError(
                f"Could not parse AMRFinder output: {e}"
            )

        if "Element symbol" not in df.columns:
            raise RuntimeError(
                "AMRFinder output does not contain "
                "'Element symbol'."
            )

        return df

    def build_features(self, hits):

        vector = self.feature_builder.empty()

        detected_features = []

        for symbol in hits["Element symbol"].dropna():

            symbol = str(symbol).strip()

            if not symbol:
                continue

            feature_name = f"AMRFinder_{symbol}"

            if feature_name in self.feature_builder.features:

                vector.at[0, feature_name] = 1

                detected_features.append(
                    feature_name
                )

        vector = self.feature_builder.validate(vector)

        return vector, sorted(set(detected_features))

    def evidence(self, hits):

        evidence = []

        required_columns = [
            "Element symbol",
            "Class",
            "Subclass",
            "% Identity to reference",
            "% Coverage of reference"
        ]

        if not all(
            c in hits.columns
            for c in required_columns
        ):
            return evidence

        for _, row in hits.iterrows():

            evidence.append({
                "element_symbol": str(
                    row["Element symbol"]
                ),
                "class": str(
                    row["Class"]
                ),
                "subclass": str(
                    row["Subclass"]
                ),
                "identity_percent": str(
                    row["% Identity to reference"]
                ),
                "coverage_percent": str(
                    row["% Coverage of reference"]
                )
            })

        return evidence


if __name__ == "__main__":

    import sys

    sys.path.insert(
        0,
        str(Path(__file__).resolve().parent)
    )

    from feature_vector import FrozenFeatureVector

    if len(sys.argv) != 2:
        print(
            "Usage: python amrfinder.py <genome.fasta>"
        )
        sys.exit(1)

    fasta = sys.argv[1]

    feature_file = (
        Path(__file__).resolve().parents[1]
        / "model"
        / "final_model_feature_order.pkl"
    )

    work_dir = (
        Path(__file__).resolve().parents[1]
        / "work"
        / "amrfinder_test"
    )

    builder = FrozenFeatureVector(
        str(feature_file)
    )

    module = AMRFinderModule(builder)

    print("=" * 70)
    print("AMRFINDER PRODUCTION MODULE TEST")
    print("=" * 70)

    print("\nFASTA:")
    print(fasta)

    print("\nRunning AMRFinderPlus...")
    output = module.run(
        fasta,
        work_dir
    )

    print("\nOutput:")
    print(output)

    hits = module.parse(output)

    print("\nAMRFinder rows:", len(hits))

    vector, detected = module.build_features(
        hits
    )

    print(
        "\nFrozen AMRFinder features detected:",
        len(detected)
    )

    for feature in detected:
        print(" ", feature)

    print(
        "\nTotal vector columns:",
        vector.shape[1]
    )

    print(
        "Non-zero AMRFinder columns:",
        int((vector != 0).sum().sum())
    )

    print("\nAMRFINDER MODULE: OK")
