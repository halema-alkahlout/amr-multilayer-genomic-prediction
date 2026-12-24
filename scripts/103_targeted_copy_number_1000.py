from pathlib import Path
import subprocess
import pandas as pd
import statistics

# =========================
# Inputs
# =========================

bam_dir = Path("target_variant_1000_outputs/bam")
regions = pd.read_csv("target_regions.csv")

out_rows = []

# Keep gene regions only, not promoters
regions = regions[
    ~regions["Region_name"].astype(str).str.contains("promoter", case=False, na=False)
].copy()

target_regions = [
    "ampC", "ompC", "ompF", "marR", "acrR",
    "soxS", "rob", "ftsI", "acrA", "acrB", "tolC"
]

regions = regions[
    regions["Region_name"].isin(target_regions)
].copy()

print("Target regions:")
print(regions)

bam_files = sorted(bam_dir.glob("*.sorted.bam"))

print("\nBAM files found:", len(bam_files))

# =========================
# Helper
# =========================

def mean_depth_for_region(bam, contig, start, end):
    """
    Uses samtools depth to calculate mean depth over region.
    """
    region_string = f"{contig}:{int(start)}-{int(end)}"

    cmd = [
        "samtools",
        "depth",
        "-r",
        region_string,
        str(bam)
    ]

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True
    )

    depths = []

    for line in result.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) >= 3:
            try:
                depths.append(float(parts[2]))
            except:
                pass

    if len(depths) == 0:
        return 0.0

    return statistics.mean(depths)


def genome_mean_depth(bam):
    """
    Estimate genome-wide mean depth using samtools depth.
    """
    cmd = [
        "samtools",
        "depth",
        str(bam)
    ]

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True
    )

    depths = []

    for line in result.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) >= 3:
            try:
                depths.append(float(parts[2]))
            except:
                pass

    if len(depths) == 0:
        return 0.0

    return statistics.mean(depths)

# =========================
# Run copy-number estimation
# =========================

for i, bam in enumerate(bam_files, start=1):

    assembly = bam.name.replace(".sorted.bam", "")

    print(f"\n[{i}/{len(bam_files)}] {assembly}")

    genome_depth = genome_mean_depth(bam)

    row = {
        "Assembly": assembly,
        "CN_genome_mean_depth": genome_depth
    }

    for _, reg in regions.iterrows():

        gene = reg["Region_name"]
        contig = reg["Contig"]
        start = reg["Start"]
        end = reg["End"]

        gene_depth = mean_depth_for_region(
            bam,
            contig,
            start,
            end
        )

        if genome_depth > 0:
            relative_cn = gene_depth / genome_depth
        else:
            relative_cn = 0

        row[f"CN_{gene}_mean_depth"] = gene_depth
        row[f"CN_{gene}_relative_copy_proxy"] = relative_cn

        # Clinical flags
        row[f"CN_{gene}_possible_deletion"] = int(relative_cn < 0.3)
        row[f"CN_{gene}_possible_amplification"] = int(relative_cn > 1.8)

    out_rows.append(row)

# =========================
# Save
# =========================

out = pd.DataFrame(out_rows)

out.to_csv(
    "targeted_copy_number_1000.csv",
    index=False
)

print("\nSaved: targeted_copy_number_1000.csv")
print("Shape:", out.shape)

print("\nRelative copy-number summary:")
cn_cols = [
    c for c in out.columns
    if c.endswith("_relative_copy_proxy")
]

print(out[cn_cols].describe())