import subprocess
from pathlib import Path
import pandas as pd

# =========================
# Targeted SNP/indel pipeline
# 1000-genome version
# Resume-safe
# =========================

reference = "reference_genome/GCF_000005845.2_ASM584v2_genomic.fna"
regions_file = "target_regions.csv"

genome_dir = Path("genomes_balanced_1000/ncbi_dataset/data")

out_dir = Path("target_variant_1000_outputs")
bam_dir = out_dir / "bam"
vcf_dir = out_dir / "vcf"
target_dir = out_dir / "target_variants"
log_dir = out_dir / "logs"

for d in [out_dir, bam_dir, vcf_dir, target_dir, log_dir]:
    d.mkdir(exist_ok=True)

regions = pd.read_csv(regions_file)

fasta_files = sorted(genome_dir.rglob("*.fna"))

print(f"Found {len(fasta_files)} FASTA files")

if len(fasta_files) == 0:
    raise SystemExit("No FASTA files found.")

for i, fasta in enumerate(fasta_files, start=1):

    assembly = fasta.parent.name

    bam_file = bam_dir / f"{assembly}.sorted.bam"
    bai_file = bam_dir / f"{assembly}.sorted.bam.bai"
    vcf_file = vcf_dir / f"{assembly}.vcf"
    target_file = target_dir / f"{assembly}_target_variants.csv"
    error_log = log_dir / f"{assembly}.error.log"

    if target_file.exists():
        print(f"[{i}/{len(fasta_files)}] Skipping {assembly} - already completed")
        continue

    print(f"\n[{i}/{len(fasta_files)}] Processing {assembly}")

    try:
        # =========================
        # 1. Alignment + sorted BAM
        # =========================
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

        else:
            print("BAM exists, skipping alignment.")

        # =========================
        # 2. BAM index
        # =========================
        if not bai_file.exists():

            subprocess.run(
                ["samtools", "index", str(bam_file)],
                check=True
            )

        # =========================
        # 3. Variant calling
        # =========================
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

        # =========================
        # 4. Parse VCF
        # =========================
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

        # If no variants, save empty target file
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

        # =========================
        # 5. Filter to target regions
        # =========================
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

    except Exception as e:

        print(f"ERROR processing {assembly}: {e}")

        with open(error_log, "w") as log:
            log.write(str(e))

        continue

print("\nFinished targeted variant pipeline for 1000 genomes.")
print(f"Results saved in: {out_dir}")