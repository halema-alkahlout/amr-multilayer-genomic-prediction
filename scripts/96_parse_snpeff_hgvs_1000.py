from pathlib import Path
import pandas as pd

# =========================
# Parse rich SnpEff ANN fields
# =========================

vcf_dir = Path(
    "snpeff_impact_1000_outputs/snpeff_vcf"
)

vcf_files = sorted(
    vcf_dir.glob("*.snpeff.vcf")
)

print(f"Found {len(vcf_files)} SnpEff VCF files")

rows = []

# SnpEff ANN format usually:
# Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID |
# Feature_Type | Feature_ID | Transcript_BioType | Rank |
# HGVS.c | HGVS.p | cDNA.pos/cDNA.length | CDS.pos/CDS.length |
# AA.pos/AA.length | Distance | ERRORS/WARNINGS/INFO

ann_fields = [
    "Allele",
    "Annotation",
    "Annotation_Impact",
    "Gene_Name",
    "Gene_ID",
    "Feature_Type",
    "Feature_ID",
    "Transcript_BioType",
    "Rank",
    "HGVS_c",
    "HGVS_p",
    "cDNA_pos_length",
    "CDS_pos_length",
    "AA_pos_length",
    "Distance",
    "Errors_Warnings_Info"
]

target_genes = {
    "ampC",
    "ompC",
    "ompF",
    "marR",
    "acrR",
    "soxS",
    "rob",
    "ftsI",
    "acrA",
    "acrB",
    "tolC"
}

important_effects = {
    "missense_variant",
    "stop_gained",
    "frameshift_variant",
    "start_lost",
    "stop_lost",
    "inframe_insertion",
    "inframe_deletion",
    "upstream_gene_variant"
}

def parse_ann_field(info):
    for item in str(info).split(";"):
        if item.startswith("ANN="):
            return item.replace("ANN=", "").split(",")
    return []

def clean_aa_change(hgvs_p):
    if pd.isna(hgvs_p):
        return ""

    hgvs_p = str(hgvs_p)

    if hgvs_p in ["", ".", "nan", "None"]:
        return ""

    return hgvs_p.replace("p.", "")

def extract_aa_position(aa_pos_length):
    if pd.isna(aa_pos_length):
        return ""

    value = str(aa_pos_length)

    if "/" in value:
        return value.split("/")[0]

    return value

# =========================
# Parse each VCF
# =========================

for i, vcf in enumerate(vcf_files, start=1):

    assembly = vcf.name.replace(".snpeff.vcf", "")

    if i % 50 == 0 or i == 1:
        print(f"[{i}/{len(vcf_files)}] Parsing {assembly}")

    with open(vcf, "r", encoding="utf-8", errors="ignore") as f:

        for line in f:

            if line.startswith("#"):
                continue

            parts = line.rstrip("\n").split("\t")

            if len(parts) < 8:
                continue

            chrom = parts[0]
            pos = parts[1]
            ref = parts[3]
            alt = parts[4]
            qual = parts[5]
            info = parts[7]

            annotations = parse_ann_field(info)

            for ann in annotations:

                fields = ann.split("|")

                # pad to expected length
                if len(fields) < len(ann_fields):
                    fields = fields + [""] * (len(ann_fields) - len(fields))

                ann_dict = dict(zip(ann_fields, fields))

                gene = ann_dict.get("Gene_Name", "")
                effect = ann_dict.get("Annotation", "")
                impact = ann_dict.get("Annotation_Impact", "")

                # Keep clinically relevant genes/effects only
                if gene not in target_genes:
                    continue

                if effect not in important_effects:
                    continue

                hgvs_p = ann_dict.get("HGVS_p", "")
                hgvs_c = ann_dict.get("HGVS_c", "")
                aa_change = clean_aa_change(hgvs_p)
                aa_position = extract_aa_position(
                    ann_dict.get("AA_pos_length", "")
                )

                rows.append({
                    "Assembly": assembly,
                    "Chromosome": chrom,
                    "Position": pos,
                    "REF": ref,
                    "ALT": alt,
                    "QUAL": qual,

                    "Gene": gene,
                    "Effect": effect,
                    "Impact": impact,

                    "HGVS_c": hgvs_c,
                    "HGVS_p": hgvs_p,
                    "AA_change": aa_change,
                    "AA_position": aa_position,

                    "Feature_ID": ann_dict.get("Feature_ID", ""),
                    "Transcript_BioType": ann_dict.get("Transcript_BioType", ""),
                    "Rank": ann_dict.get("Rank", ""),
                    "Distance": ann_dict.get("Distance", ""),
                    "Errors_Warnings_Info": ann_dict.get("Errors_Warnings_Info", "")
                })

# =========================
# Save detailed table
# =========================

out = pd.DataFrame(rows)

out.to_csv(
    "snpeff_hgvs_1000_detailed_hits.csv",
    index=False
)

print("\nSaved: snpeff_hgvs_1000_detailed_hits.csv")
print("Shape:", out.shape)

if not out.empty:

    print("\nEffect counts:")
    print(out["Effect"].value_counts())

    print("\nGene counts:")
    print(out["Gene"].value_counts())

    print("\nTop HGVS protein changes:")
    print(out["HGVS_p"].value_counts().head(30))

    print("\nPreview:")
    print(out.head(10))
else:
    print("No matching SnpEff HGVS annotations found.")