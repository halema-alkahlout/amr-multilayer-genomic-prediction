import pandas as pd

# =========================
# Load balanced dataset
# =========================

df = pd.read_csv(
    "balanced_200_multilayer_feature_table.csv"
)

print("Dataset shape:", df.shape)

# =========================
# Split R vs S
# =========================

R = df[df["Ampicillin_label"] == "R"]
S = df[df["Ampicillin_label"] == "S"]

print("\nR isolates:", R.shape[0])
print("S isolates:", S.shape[0])

# =========================
# Feature columns
# =========================

non_feature_cols = [
    "Isolate",
    "Assembly",
    "Ampicillin_label",
    "AMRFinder_feature_count",
    "Plasmid_feature_count"
]

feature_cols = [
    c for c in df.columns
    if c not in non_feature_cols
]

print("\nFeature columns:", len(feature_cols))

# =========================
# Compare prevalence
# =========================

results = []

for feature in feature_cols:

    r_freq = R[feature].mean()
    s_freq = S[feature].mean()

    diff = r_freq - s_freq

    results.append({
        "Feature": feature,
        "R_frequency": round(r_freq, 4),
        "S_frequency": round(s_freq, 4),
        "Difference": round(diff, 4)
    })

results = pd.DataFrame(results)

# =========================
# Sort strongest resistant features
# =========================

top_R = results.sort_values(
    "Difference",
    ascending=False
)

# =========================
# Sort strongest susceptible features
# =========================

top_S = results.sort_values(
    "Difference",
    ascending=True
)

print("\nTop resistance-associated features:")
print(top_R.head(30))

print("\nTop susceptible-associated features:")
print(top_S.head(30))

# =========================
# Save
# =========================

top_R.to_csv(
    "R_vs_S_feature_comparison.csv",
    index=False
)

print("\nSaved: R_vs_S_feature_comparison.csv")