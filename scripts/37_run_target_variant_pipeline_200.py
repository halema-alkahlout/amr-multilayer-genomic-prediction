import subprocess
from pathlib import Path
import pandas as pd

# =========================
# Paths
# =========================

reference = "reference_genome/GCF_000005845.2_ASM584v2_genomic.fna"
regions_file = "target_regions.csv"

genome_dir = Path("genomes_balanced_200/ncbi_dataset/data")
out_dir = Path("target_variant_200_outputs")
out_dir.mkdir(exist_ok=True)

bam_dir = out_dir / "bam"
vcf_dir = out_dir / "vcf"
variant_dir = out_dir / "target_variants"

bam_dir.mkdir(exist_ok=True)
vcf_dir.mkdir(exist_ok=True)
variant_dir.mkdir(exist_ok=True)

regions = pd.read_csv(regions_file)

fasta_files = sorted(genome_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

if len(fasta_files) == 0:
    raise SystemExit("No FASTA files found.")

# =========================
# Process each genome
# =========================

for i, fasta in enumerate(fasta_files, start=1):

    assembly = fasta.parent.name

    bam_file = bam_dir / f"{assembly}.sorted.bam"
    vcf_file = vcf_dir / f"{assembly}.vcf"
    target_file = variant_dir / f"{assembly}_target_variants.csv"

    print(f"\n[{i}/{len(fasta_files)}] Processing {assembly}")

    # -------------------------
    # 1. Alignment + BAM sorting
    # -------------------------
    if not bam_file.exists():
        align_cmd = (
            f"bwa mem {reference} {fasta} "
            f"| samtools sort -o {bam_file}"
        )

        subprocess.run(
            align_cmd,
            shell=True,
            check=True
        )

        subprocess.run(
            ["samtools", "index", str(bam_file)],
            check=True
        )
    else:
        print("BAM exists, skipping alignment.")

    # -------------------------
    # 2. Variant calling
    # -------------------------
    if not vcf_file.exists():
        call_cmd = (
            f"bcftools mpileup -f {reference} {bam_file} "
            f"| bcftools call -mv -Ov -o {vcf_file}"
        )

        subprocess.run(
            call_cmd,
            shell=True,
            check=True
        )
    else:
        print("VCF exists, skipping variant calling.")

    # -------------------------
    # 3. Parse VCF
    # -------------------------
    variants = []

    with open(vcf_file) as f:
        for line in f:
            if line.startswith("#"):
                continue

            parts = line.strip().split("\t")

            if len(parts) < 6:
                continue

            contig = parts[0]
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4]
            qual = parts[5]

            variants.append({
                "Assembly": assembly,
                "Contig": contig,
                "Position": pos,
                "REF": ref,
                "ALT": alt,
                "QUAL": qual
            })

    variants = pd.DataFrame(variants)

    if variants.empty:
        pd.DataFrame(
            columns=[
                "Assembly",
                "Region_name",
                "Contig",
                "Position",
                "REF",
                "ALT",
                "QUAL"
            ]
        ).to_csv(target_file, index=False)
        continue

    # -------------------------
    # 4. Filter to target regions
    # -------------------------
    matched = []

    for _, region in regions.iterrows():

        subset = variants[
            (variants["Contig"] == region["Contig"]) &
            (variants["Position"] >= region["Start"]) &
            (variants["Position"] <= region["End"])
        ].copy()

        if subset.empty:
            continue

        subset["Region_name"] = region["Region_name"]
        matched.append(subset)

    if len(matched) == 0:
        pd.DataFrame(
            columns=[
                "Assembly",
                "Region_name",
                "Contig",
                "Position",
                "REF",
                "ALT",
                "QUAL"
            ]
        ).to_csv(target_file, index=False)
    else:
        matched = pd.concat(matched, ignore_index=True)
        matched.to_csv(target_file, index=False)

print("\nFinished targeted variant pipeline for balanced 200.")
print(f"Results saved in: {out_dir}")