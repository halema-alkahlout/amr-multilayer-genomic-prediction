import subprocess
from pathlib import Path

# =========================
# AMRFinderPlus batch runner
# 100-genome version
# =========================

# Folder containing genomes
base_dir = Path("genomes_100/ncbi_dataset/data")

# Output folder
out_dir = Path("amrfinder_100_outputs")
out_dir.mkdir(exist_ok=True)

# Find FASTA files
fasta_files = sorted(base_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

if len(fasta_files) == 0:
    print("No FASTA files found.")
    raise SystemExit

# Run AMRFinderPlus
for i, fasta in enumerate(fasta_files, start=1):

    assembly = fasta.parent.name
    output_file = out_dir / f"{assembly}_amrfinder.tsv"

    print(f"\n[{i}/{len(fasta_files)}] Running AMRFinderPlus for {assembly}")

    cmd = [
        "amrfinder",
        "-n", str(fasta),
        "-O", "Escherichia",
        "-o", str(output_file)
    ]

    subprocess.run(cmd, check=True)

print("\nFinished AMRFinderPlus 100-genome batch.")
print(f"Results saved in: {out_dir}")