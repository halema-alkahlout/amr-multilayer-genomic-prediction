from pathlib import Path
import subprocess

genome_dir = Path("genomes_balanced_1000/ncbi_dataset/data")
output_file = "mlst_balanced_1000.tsv"

fasta_files = sorted(genome_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

with open(output_file, "w") as out:

    for i, fasta in enumerate(fasta_files, start=1):

        print(f"[{i}/{len(fasta_files)}] MLST: {fasta.parent.name}")

        try:
            result = subprocess.run(
                ["mlst", str(fasta)],
                capture_output=True,
                text=True,
                check=True
            )

            out.write(result.stdout)

        except subprocess.CalledProcessError as e:
            print(f"ERROR: {fasta.parent.name}")
            out.write(f"{fasta}\tERROR\n")

print("\nSaved:", output_file)