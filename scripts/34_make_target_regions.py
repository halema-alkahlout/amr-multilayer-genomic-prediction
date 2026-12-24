import pandas as pd

coords = pd.read_csv("target_gene_coordinates.csv")

# keep only gene rows
coords = coords[coords["Feature_type"] == "gene"].copy()

regions = []

for _, row in coords.iterrows():

    gene = row["Gene"]
    contig = row["Contig"]
    start = int(row["Start"])
    end = int(row["End"])
    strand = row["Strand"]

    # promoter handling
    if strand == "+":
        promoter_start = max(1, start - 300)
        promoter_end = start - 1
    else:
        promoter_start = end + 1
        promoter_end = end + 300

    # gene region
    regions.append({
        "Region_name": gene,
        "Contig": contig,
        "Start": start,
        "End": end
    })

    # promoter region
    regions.append({
        "Region_name": gene + "_promoter",
        "Contig": contig,
        "Start": promoter_start,
        "End": promoter_end
    })

regions_df = pd.DataFrame(regions)

regions_df.to_csv("target_regions.csv", index=False)

print(regions_df)

print("\nSaved: target_regions.csv")