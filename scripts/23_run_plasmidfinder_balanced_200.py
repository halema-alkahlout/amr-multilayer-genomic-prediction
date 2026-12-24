import subprocess
from pathlib import Path

# =========================
# PlasmidFinder batch runner
# Balanced 200 genomes
# =========================

base_dir = Path("genomes_balanced_200/ncbi_dataset/data")
out_dir = Path("plasmidfinder_balanced_200_outputs")
out_dir.mkdir(exist_ok=True)

fasta_files = sorted(base_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

if len(fasta_files) == 0:
    print("No FASTA files found.")
    raise SystemExit

for i, fasta in enumerate(fasta_files, start=1):

    assembly = fasta.parent.name
    sample_out = out_dir / assembly
    sample_out.mkdir(exist_ok=True)

    print(f"\n[{i}/{len(fasta_files)}] Running PlasmidFinder for {assembly}")

    cmd = [
        "plasmidfinder.py",
        "-i", str(fasta),
        "-o", str(sample_out)
    ]

    subprocess.run(cmd, check=True)

print("\nFinished PlasmidFinder balanced 200 batch.")
print(f"Results saved in: {out_dir}")