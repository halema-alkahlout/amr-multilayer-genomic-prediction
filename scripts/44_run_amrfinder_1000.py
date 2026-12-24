from pathlib import Path
import subprocess

genome_dir = Path("genomes_balanced_1000/ncbi_dataset/data")
output_dir = Path("amrfinder_1000_outputs")

output_dir.mkdir(exist_ok=True)

fasta_files = sorted(genome_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

if len(fasta_files) == 0:
    raise SystemExit("No FASTA files found.")

for i, fasta in enumerate(fasta_files, start=1):

    assembly = fasta.parent.name

    output_file = output_dir / f"{assembly}_amrfinder.tsv"

    if output_file.exists():
        print(f"[{i}/{len(fasta_files)}] Skipping {assembly} (already done)")
        continue

    print(f"\n[{i}/{len(fasta_files)}] Running AMRFinderPlus for {assembly}")

    cmd = [
        "amrfinder",
        "-n", str(fasta),
        "-O", "Escherichia",
        "-o", str(output_file)
    ]

    try:
        subprocess.run(cmd, check=True)

    except subprocess.CalledProcessError:
        print(f"ERROR running AMRFinderPlus for {assembly}")

print("\nFinished AMRFinderPlus 1000-genome batch.")
print(f"Results saved in: {output_dir}")