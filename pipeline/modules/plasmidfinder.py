from pathlib import Path
import subprocess
import json
import shutil


PROJECT_ROOT = Path(__file__).resolve().parents[2]

PLASMIDFINDER_BIN = Path(
    "/home/hp/miniconda3/envs/amr_bioinfo/bin/plasmidfinder.py"
)

PYTHON = "/home/hp/miniconda3/envs/amr_bioinfo/bin/python"
BLASTN = "/home/hp/miniconda3/envs/amr_bioinfo/bin/blastn"


def run_plasmidfinder(fasta_path, output_dir):
    fasta_path = Path(fasta_path).resolve()
    output_dir = Path(output_dir)

    if not fasta_path.exists():
        raise FileNotFoundError(f"FASTA not found: {fasta_path}")

    if output_dir.exists():
        shutil.rmtree(output_dir)

    output_dir.mkdir(parents=True, exist_ok=True)

    cmd = [
        PYTHON,
        str(PLASMIDFINDER_BIN),
        "-i",
        str(fasta_path),
        "-o",
        str(output_dir),
        "-mp",
        BLASTN,
    ]

    result = subprocess.run(
        cmd,
        cwd=str(PROJECT_ROOT),
        text=True,
        capture_output=True,
    )

    if result.returncode != 0:
        raise RuntimeError(
            "PlasmidFinder failed.\n"
            f"STDOUT:\n{result.stdout}\n"
            f"STDERR:\n{result.stderr}"
        )

    data_json = output_dir / "data.json"

    if not data_json.exists():
        raise RuntimeError(
            f"PlasmidFinder completed but data.json was not produced: "
            f"{data_json}"
        )

    with open(data_json) as f:
        data = json.load(f)

    try:
        results = data["plasmidfinder"]["results"]
    except Exception as e:
        raise RuntimeError(
            f"Could not locate plasmidfinder.results in data.json: {e}"
        )

    features = set()

    def walk(obj):
        if isinstance(obj, dict):
            if "plasmid" in obj and isinstance(obj["plasmid"], str):
                features.add(f"Plasmid_{obj['plasmid']}")

            for value in obj.values():
                if isinstance(value, (dict, list)):
                    walk(value)

        elif isinstance(obj, list):
            for item in obj:
                walk(item)

    walk(results)

    return sorted(features)


if __name__ == "__main__":
    import sys

    if len(sys.argv) != 2:
        raise SystemExit(
            "Usage: python FINAL_PIPELINE/modules/plasmidfinder.py <FASTA>"
        )

    fasta = Path(sys.argv[1])

    features = run_plasmidfinder(
        fasta,
        PROJECT_ROOT / "FINAL_PIPELINE" / "work" / "plasmidfinder_test"
    )

    print("=" * 70)
    print("PLASMIDFINDER PRODUCTION MODULE TEST")
    print("=" * 70)
    print(f"FASTA: {fasta}")
    print(f"Feature count: {len(features)}")
    print("Features:")

    for feature in features:
        print(f"  {feature}")
