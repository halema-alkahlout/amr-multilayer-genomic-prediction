import pandas as pd
import re

gff_file = "reference_genome/GCF_000005845.2_ASM584v2_genomic.gff"

target_genes = [
    "ampC",
    "ompF",
    "ompC",
    "marR",
    "acrR",
    "soxS",
    "rob",
    "ftsI"
]

records = []

with open(gff_file) as f:
    for line in f:
        if line.startswith("#"):
            continue

        parts = line.strip().split("\t")

        if len(parts) != 9:
            continue

        contig, source, feature_type, start, end, score, strand, phase, attributes = parts

        if feature_type not in ["gene", "CDS"]:
            continue

        for gene in target_genes:
            pattern = rf"(gene={gene}\b|Name={gene}\b|locus_tag={gene}\b)"

            if re.search(pattern, attributes, re.IGNORECASE):
                records.append({
                    "Gene": gene,
                    "Contig": contig,
                    "Start": int(start),
                    "End": int(end),
                    "Strand": strand,
                    "Feature_type": feature_type,
                    "Attributes": attributes
                })

coords = pd.DataFrame(records)

coords = coords.drop_duplicates(
    subset=["Gene", "Contig", "Start", "End", "Feature_type"]
)

coords.to_csv("target_gene_coordinates.csv", index=False)

print("Target coordinates found:")
print(coords[["Gene", "Contig", "Start", "End", "Strand", "Feature_type"]])

print("\nSaved: target_gene_coordinates.csv")