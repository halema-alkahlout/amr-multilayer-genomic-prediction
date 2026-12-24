from pathlib import Path
import subprocess
import shutil

# =========================
# Full MOB-suite run
# 1000 genomes
# =========================

genome_dir = Path(
    "genomes_balanced_1000/ncbi_dataset/data"
)

output_root = Path(
    "mobsuite_1000_outputs"
)

output_root.mkdir(exist_ok=True)

# =========================
# Collect FASTA files
# =========================

fasta_files = sorted(
    genome_dir.rglob("*.fna")
)

print(f"Found {len(fasta_files)} FASTA files")

# =========================
# Run MOB-suite
# =========================

for i, fasta in enumerate(fasta_files, start=1):

    assembly = fasta.parent.name

    print(f"\n[{i}/{len(fasta_files)}] Processing {assembly}")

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

        print(f"ERROR: {assembly}")
        print(e)

print("\nFinished MOB-suite 1000-genome run.")
print("Results saved in:", output_root)