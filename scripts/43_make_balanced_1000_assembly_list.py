import pandas as pd

df = pd.read_csv("ecoli_ampicillin_qc.csv", dtype=str)
df = df.dropna(subset=["Assembly", "Ampicillin_label"])

resistant = df[df["Ampicillin_label"] == "R"].drop_duplicates("Assembly").head(500)
susceptible = df[df["Ampicillin_label"] == "S"].drop_duplicates("Assembly").head(500)

balanced = pd.concat([resistant, susceptible], ignore_index=True)

balanced[["Assembly"]].to_csv(
    "assemblies_balanced_1000.txt",
    index=False,
    header=False
)

balanced[["Isolate", "Assembly", "Ampicillin_label"]].to_csv(
    "balanced_1000_metadata.csv",
    index=False
)

print("Saved assemblies_balanced_1000.txt")
print("Saved balanced_1000_metadata.csv")
print("\nLabel counts:")
print(balanced["Ampicillin_label"].value_counts())
print("\nTotal assemblies:", balanced["Assembly"].nunique())