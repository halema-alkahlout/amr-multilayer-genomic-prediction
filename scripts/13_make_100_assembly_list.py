import pandas as pd

df = pd.read_csv("ecoli_ampicillin_qc.csv", dtype=str)

assemblies = (
    df["Assembly"]
    .dropna()
    .drop_duplicates()
    .head(100)
)

assemblies.to_csv("assemblies_100.txt", index=False, header=False)

print("Saved assemblies_100.txt")
print("Number of assemblies:", len(assemblies))