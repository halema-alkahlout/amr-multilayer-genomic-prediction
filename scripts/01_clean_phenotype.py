import pandas as pd
import re

# =========================
# 1. Load raw dataset
# =========================
input_file = "ecoli_ampicillin_master_raw.tsv"

df = pd.read_csv(input_file, sep="\t", dtype=str)

print("Raw shape:", df.shape)
print("Columns:")
print(df.columns.tolist())


# =========================
# 2. Clean column names
# =========================
df.columns = df.columns.str.strip()


# =========================
# 3. Keep useful columns only
# =========================
wanted_columns = [
    "Scientific name",
    "Isolate",
    "BioSample",
    "Assembly",
    "AST phenotypes",
    "AMR genotypes",
    "AMR genotypes core",
    "Collection date",
    "Location",
    "Isolation source",
    "Host",
    "Strain",
    "WGS accession",
    "Contigs",
    "Length",
    "Host disease",
    "Source type",
    "Virulence genotypes"
]

existing_columns = [col for col in wanted_columns if col in df.columns]
df = df[existing_columns].copy()

print("Kept columns:", existing_columns)


# =========================
# 4. Extract ampicillin label
# =========================
def extract_ampicillin_label(ast_text):
    if pd.isna(ast_text):
        return None

    text = str(ast_text).lower()

    # Common NCBI formats may look like:
    # ampicillin=R
    # ampicillin:R
    # ampicillin R
    # ampicillin resistant
    # ampicillin susceptible

    if re.search(r"ampicillin[^a-zA-Z0-9]*(r|resistant)\b", text):
        return "R"

    if re.search(r"ampicillin[^a-zA-Z0-9]*(s|susceptible)\b", text):
        return "S"

    return None


df["Ampicillin_label"] = df["AST phenotypes"].apply(extract_ampicillin_label)


# =========================
# 5. Remove bad rows
# =========================
before = len(df)

df = df[df["Ampicillin_label"].isin(["R", "S"])].copy()

if "Assembly" in df.columns:
    df = df[df["Assembly"].notna()]
    df = df[df["Assembly"].astype(str).str.strip() != ""]

df = df.drop_duplicates(subset=["Isolate"], keep="first")

after = len(df)

print("Rows before cleaning:", before)
print("Rows after cleaning:", after)
print("Label counts:")
print(df["Ampicillin_label"].value_counts())


# =========================
# 6. Save clean file
# =========================
output_file = "ecoli_ampicillin_clean.csv"
df.to_csv(output_file, index=False)

print(f"\nSaved clean file as: {output_file}")