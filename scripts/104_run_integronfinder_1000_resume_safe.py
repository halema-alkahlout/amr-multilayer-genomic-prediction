from pathlib import Path
import subprocess

# =========================
# Resume-safe IntegronFinder 1000 run
# =========================

genome_dir = Path(
    "genomes_balanced_1000/ncbi_dataset/data"
)

output_root = Path(
    "integronfinder_1000_outputs"
)

output_root.mkdir(exist_ok=True)

fasta_files = sorted(
    genome_dir.rglob("*.fna")
)

print("Genome folder:", genome_dir)
print("FASTA files found:", len(fasta_files))

if len(fasta_files) != 1000:
    raise SystemExit(
        f"ERROR: Expected 1000 FASTA files, found {len(fasta_files)}. Fix genome_dir before running."
    )

completed = 0
skipped = 0
failed = 0

for i, fasta in enumerate(fasta_files, start=1):

    assembly = fasta.parent.name
    out_dir = output_root / assembly

    existing_integrons = list(
        out_dir.rglob("*.integrons")
    )

    existing_summary = list(
        out_dir.rglob("*.summary")
    )

    if existing_integrons and existing_summary:
        print(f"[{i}/{len(fasta_files)}] SKIP already completed: {assembly}")
        skipped += 1
        continue

    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"\n[{i}/{len(fasta_files)}] Running IntegronFinder: {assembly}")

    cmd = [
        "integron_finder",
        str(fasta),
        "--outdir",
        str(out_dir),
        "--local-max",
        "--cpu",
        "2"
    ]

    try:
        subprocess.run(
            cmd,
            check=True
        )

        print(f"SUCCESS: {assembly}")
        completed += 1

    except subprocess.CalledProcessError as e:
        print(f"FAILED: {assembly}")
        print(e)
        failed += 1

print("\nFinished resume-safe IntegronFinder run.")
print("Skipped already completed:", skipped)
print("Newly completed:", completed)
print("Failed:", failed)
print("Results saved in:", output_root)  