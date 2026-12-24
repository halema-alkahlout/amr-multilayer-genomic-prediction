from pathlib import Path
import subprocess
import shutil

# =========================
# MOB-suite pilot run
# =========================

genome_dir = Path(
    "genomes_balanced_1000/ncbi_dataset/data"
)

output_root = Path(
    "mobsuite_pilot_outputs"
)

# Remove old pilot output completely
if output_root.exists():
    shutil.rmtree(output_root)

output_root.mkdir(exist_ok=True)

# =========================
# Collect FASTA files
# =========================

fasta_files = sorted(
    genome_dir.rglob("*.fna")
)

pilot_files = fasta_files[:10]

print(f"Found {len(fasta_files)} FASTA files")
print(f"Running MOB-suite pilot on {len(pilot_files)} genomes")

# =========================
# Run MOB-suite
# =========================

for i, fasta in enumerate(pilot_files, start=1):

    assembly = fasta.parent.name

    print(f"\n[{i}/{len(pilot_files)}] Processing {assembly}")

    out_dir = output_root / assembly

    cmd = [
        "mob_recon",
        "-i", str(fasta),
        "-o", str(out_dir),
        "--force"
    ]

    try:

        subprocess.run(
            cmd,
            check=True
        )

        print(f"SUCCESS: {assembly}")

    except subprocess.CalledProcessError as e:

        print(f"ERROR running MOB-suite for {assembly}")
        print(e)

print("\nFinished MOB-suite pilot.")
print("Results saved in:", output_root)