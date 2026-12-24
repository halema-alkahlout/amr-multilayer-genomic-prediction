import pandas as pd
from pathlib import Path

input_file = "mlst_balanced_200.tsv"
output_file = "mlst_balanced_200_parsed.csv"

# mlst output has no header
cols = [
    "File",
    "Scheme",
    "ST",
    "Gene1",
    "Gene2",
    "Gene3",
    "Gene4",
    "Gene5",
    "Gene6",
    "Gene7"
]

df = pd.read_csv(input_file, sep="\t", header=None, names=cols, dtype=str)

# Extract assembly from file path
df["Assembly"] = df["File"].apply(lambda x: Path(str(x)).parent.name)

# Keep clean columns
out = df[
    [
        "Assembly",
        "Scheme",
        "ST",
        "Gene1",
        "Gene2",
        "Gene3",
        "Gene4",
        "Gene5",
        "Gene6",
        "Gene7"
    ]
].copy()

out.to_csv(output_file, index=False)

print("Input shape:", df.shape)
print("Parsed shape:", out.shape)

print("\nTop schemes:")
print(out["Scheme"].value_counts().head(20))

print("\nTop sequence types:")
print(out["ST"].value_counts().head(30))

print("\nUnknown ST count:")
print((out["ST"].astype(str).str.contains("-", na=False)).sum())

print("\nSaved:", output_file)