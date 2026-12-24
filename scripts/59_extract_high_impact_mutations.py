import re
import pandas as pd

input_vcf = "variant_test/GCA_000770275.1.snpeff_fixed.vcf"

records = []

important_effects = [
    "missense_variant",
    "frameshift_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "disruptive_inframe_insertion",
    "disruptive_inframe_deletion",
    "upstream_gene_variant"
]

with open(input_vcf) as f:

    for line in f:

        if line.startswith("#"):
            continue

        cols = line.strip().split("\t")

        chrom = cols[0]
        pos = cols[1]
        ref = cols[3]
        alt = cols[4]
        info = cols[7]

        ann_match = re.search(r"ANN=([^;]+)", info)

        if not ann_match:
            continue

        ann_entries = ann_match.group(1).split(",")

        for ann in ann_entries:

            fields = ann.split("|")

            if len(fields) < 5:
                continue

            effect = fields[1]
            impact = fields[2]
            gene = fields[3]

            if effect not in important_effects:
                continue

            records.append({
                "Chromosome": chrom,
                "Position": pos,
                "REF": ref,
                "ALT": alt,
                "Gene": gene,
                "Effect": effect,
                "Impact": impact
            })

df = pd.DataFrame(records)

print("\nHigh-value mutation effects:\n")
print(df.head(50))

print("\nEffect counts:")
print(df["Effect"].value_counts())

df.to_csv(
    "high_impact_mutation_annotations.csv",
    index=False
)

print("\nSaved: high_impact_mutation_annotations.csv")