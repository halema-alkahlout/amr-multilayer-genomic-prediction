import pandas as pd

# =========================
# Load target regions
# =========================

regions = pd.read_csv("target_regions.csv")

# =========================
# Load VCF
# =========================

vcf_file = "variant_test/GCA_000770275.1.filtered.vcf"

variants = []

with open(vcf_file) as f:
    for line in f:

        if line.startswith("#"):
            continue

        parts = line.strip().split("\t")

        contig = parts[0]
        pos = int(parts[1])
        ref = parts[3]
        alt = parts[4]
        qual = parts[5]

        variants.append({
            "Contig": contig,
            "Position": pos,
            "REF": ref,
            "ALT": alt,
            "QUAL": qual
        })

variants = pd.DataFrame(variants)

print("Total variants:", len(variants))

# =========================
# Match variants to regions
# =========================

matched = []

for _, region in regions.iterrows():

    subset = variants[
        (variants["Contig"] == region["Contig"]) &
        (variants["Position"] >= region["Start"]) &
        (variants["Position"] <= region["End"])
    ].copy()

    subset["Region_name"] = region["Region_name"]

    matched.append(subset)

matched = pd.concat(matched, ignore_index=True)

print("\nTarget-region variants:", len(matched))

print("\nVariants per region:")
print(matched["Region_name"].value_counts())

print("\nFirst variants:")
print(matched.head(20))

matched.to_csv(
    "target_region_variants_test.csv",
    index=False
)

print("\nSaved: target_region_variants_test.csv")