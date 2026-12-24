from pathlib import Path
import subprocess

# =========================
# PlasmidFinder 1000-genome batch
# Uses default PlasmidFinder database
# =========================

genome_dir = Path("genomes_balanced_1000/ncbi_dataset/data")
output_dir = Path("plasmidfinder_1000_outputs")

output_dir.mkdir(exist_ok=True)

fasta_files = sorted(genome_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

if len(fasta_files) == 0:
    raise SystemExit("No FASTA files found.")

for i, fasta in enumerate(fasta_files, start=1):

    assembly = fasta.parent.name
    assembly_out = output_dir / assembly
    data_json = assembly_out / "data.json"

    if data_json.exists():
        print(f"[{i}/{len(fasta_files)}] Skipping {assembly} (already done)")
        continue

    print(f"\n[{i}/{len(fasta_files)}] Running PlasmidFinder for {assembly}")

    assembly_out.mkdir(exist_ok=True)

    cmd = [
        "plasmidfinder.py",
        "-i", str(fasta),
        "-o", str(assembly_out)
    ]

    try:
        subprocess.run(cmd, check=True)

    except subprocess.CalledProcessError:
        print(f"ERROR running PlasmidFinder for {assembly}")

print("\nFinished PlasmidFinder 1000-genome batch.")
print(f"Results saved in: {output_dir}")