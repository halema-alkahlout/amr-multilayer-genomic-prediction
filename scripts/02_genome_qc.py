import pandas as pd

input_file = "ecoli_ampicillin_clean.csv"
output_file = "ecoli_ampicillin_qc.csv"

df = pd.read_csv(input_file, dtype=str)

print("Input shape:", df.shape)

# Convert QC columns to numbers
df["Length"] = pd.to_numeric(df["Length"], errors="coerce")
df["Contigs"] = pd.to_numeric(df["Contigs"], errors="coerce")

# Basic genome QC for E. coli
# E. coli genome is usually around 4.5–5.8 Mb
df["QC_pass"] = (
    (df["Length"] >= 4_500_000) &
    (df["Length"] <= 5_800_000) &
    (df["Contigs"] <= 500) &
    (df["Assembly"].notna()) &
    (df["Assembly"].astype(str).str.strip() != "")
)

print("QC counts:")
print(df["QC_pass"].value_counts())

clean_df = df[df["QC_pass"] == True].copy()

print("Rows after genome QC:", clean_df.shape[0])
print("Label counts after QC:")
print(clean_df["Ampicillin_label"].value_counts())

clean_df.to_csv(output_file, index=False)

print(f"\nSaved QC-clean file as: {output_file}")