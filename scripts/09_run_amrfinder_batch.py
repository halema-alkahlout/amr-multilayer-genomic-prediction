import subprocess
from pathlib import Path

# =========================
# AMRFinderPlus batch runner
# Organism-aware version for E. coli
# =========================

# Folder containing downloaded test genomes
base_dir = Path("test_genomes/ncbi_dataset/data")

# Output folder
out_dir = Path("amrfinder_test_outputs")
out_dir.mkdir(exist_ok=True)

# Find all FASTA genome files
fasta_files = sorted(base_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

if len(fasta_files) == 0:
    print("No FASTA files found. Check the test_genomes folder.")
    raise SystemExit

# Run AMRFinderPlus for each genome
for fasta in fasta_files:
    assembly = fasta.parent.name
    output_file = out_dir / f"{assembly}_amrfinder.tsv"

    print(f"\nRunning AMRFinderPlus for {assembly}")

    cmd = [
        "amrfinder",
        "-n", str(fasta),
        "-O", "Escherichia",
        "-o", str(output_file)
    ]

    subprocess.run(cmd, check=True)

print("\nFinished AMRFinderPlus batch test.")
print(f"Results saved in: {out_dir}")