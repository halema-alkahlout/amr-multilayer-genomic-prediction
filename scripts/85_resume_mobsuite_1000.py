from pathlib import Path
import subprocess

# =========================
# Resume-safe MOB-suite run
# Skips completed genomes
# =========================

genome_dir = Path("genomes_balanced_1000/ncbi_dataset/data")
output_root = Path("mobsuite_1000_outputs")
output_root.mkdir(exist_ok=True)

fasta_files = sorted(genome_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

completed = 0
skipped = 0
failed = 0

for i, fasta in enumerate(fasta_files, start=1):

    assembly = fasta.parent.name
    out_dir = output_root / assembly

    # MOB-suite completion marker
    contig_report = out_dir / "contig_report.txt"
    mobtyper_report = out_dir / "mobtyper_report.txt"

    if contig_report.exists() or mobtyper_report.exists():
        print(f"[{i}/{len(fasta_files)}] Skipping {assembly} - already completed")
        skipped += 1
        continue

    print(f"\n[{i}/{len(fasta_files)}] Running MOB-suite for {assembly}")

    cmd = [
        "mob_recon",
        "-i", str(fasta),
        "-o", str(out_dir),
        "--force"
    ]

    try:
        subprocess.run(cmd, check=True)
        print(f"SUCCESS: {assembly}")
        completed += 1

    except subprocess.CalledProcessError as e:
        print(f"ERROR: {assembly}")
        print(e)
        failed += 1
        continue

print("\nFinished resume-safe MOB-suite run.")
print("Skipped already completed:", skipped)
print("Newly completed:", completed)
print("Failed:", failed)
print("Results saved in:", output_root)