from pathlib import Path
import subprocess
import shutil

# =========================
# IntegronFinder pilot
# First 10 genomes only
# =========================

genome_dir = Path(
    "genomes_100/ncbi_dataset/data"
)

output_root = Path(
    "integronfinder_test10_outputs"
)

# Clean old pilot output
if output_root.exists():
    shutil.rmtree(output_root)

output_root.mkdir(exist_ok=True)

# Collect FASTA files
fasta_files = sorted(
    genome_dir.rglob("*.fna")
)

pilot_files = fasta_files[:10]

print(f"Found {len(fasta_files)} FASTA files")
print(f"Running IntegronFinder pilot on {len(pilot_files)} genomes")

for i, fasta in enumerate(pilot_files, start=1):

    assembly = fasta.parent.name
    out_dir = output_root / assembly
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"\n[{i}/{len(pilot_files)}] Processing {assembly}")

    cmd = [
        "integron_finder",
        str(fasta),
        "--outdir",
        str(out_dir),
        "--local-max",
        "--cpu",
        "2"
    ]

    try:
        subprocess.run(
            cmd,
            check=True
        )

        print(f"SUCCESS: {assembly}")

    except subprocess.CalledProcessError as e:

        print(f"ERROR: {assembly}")
        print(e)

print("\nFinished IntegronFinder pilot.")
print("Results saved in:", output_root)