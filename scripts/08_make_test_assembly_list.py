import pandas as pd

df = pd.read_csv("ecoli_ampicillin_qc.csv", dtype=str)

assemblies = (
    df["Assembly"]
    .dropna()
    .drop_duplicates()
    .head(10)
)

assemblies.to_csv(
    "test_assemblies.txt",
    index=False,
    header=False
)

print("Saved test_assemblies.txt")
print("\nTest assemblies:")
print(assemblies.to_string(index=False))