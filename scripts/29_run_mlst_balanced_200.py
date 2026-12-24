import subprocess
from pathlib import Path

base_dir = Path("genomes_balanced_200/ncbi_dataset/data")
output_file = "mlst_balanced_200.tsv"

fasta_files = sorted(base_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

if len(fasta_files) == 0:
    raise SystemExit("No FASTA files found.")

cmd = ["mlst"] + [str(f) for f in fasta_files]

with open(output_file, "w") as out:
    subprocess.run(cmd, stdout=out, check=True)

print("Saved:", output_file)