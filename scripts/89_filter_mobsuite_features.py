import pandas as pd

# =========================
# Load MOB feature matrix
# =========================

mob = pd.read_csv(
    "mobsuite_1000_feature_matrix.csv"
)

print("Original shape:", mob.shape)

# =========================
# Feature columns
# =========================

feature_cols = [
    c for c in mob.columns
    if c not in [
        "Assembly",
        "MOB_feature_count"
    ]
]

# =========================
# Feature frequencies
# =========================

freq_rows = []

for col in feature_cols:

    count = mob[col].sum()

    freq_rows.append({
        "Feature": col,
        "Count": int(count),
        "Percent": (
            count / len(mob)
        ) * 100
    })

freq = pd.DataFrame(freq_rows)

# =========================
# Filter rules
# =========================
#
# Keep:
# present in >= 5 genomes
# present in <= 95% genomes
#
# =========================

keep_features = freq[
    (freq["Count"] >= 5)
    &
    (freq["Percent"] <= 95)
]["Feature"].tolist()

filtered = mob[
    ["Assembly"]
    + keep_features
]

filtered["MOB_feature_count"] = (
    filtered[keep_features]
    .sum(axis=1)
)

# =========================
# Save
# =========================

freq.to_csv(
    "mobsuite_feature_frequencies.csv",
    index=False
)

filtered.to_csv(
    "mobsuite_1000_feature_matrix_filtered.csv",
    index=False
)

print("\nOriginal features:")
print(len(feature_cols))

print("\nKept features:")
print(len(keep_features))

print("\nRemoved:")
print(
    len(feature_cols)
    - len(keep_features)
)

print("\nFiltered shape:")
print(filtered.shape)

print("\nTop feature frequencies:")
print(
    freq.sort_values(
        "Count",
        ascending=False
    ).head(20)
)

print("\nSaved:")
print("- mobsuite_feature_frequencies.csv")
print("- mobsuite_1000_feature_matrix_filtered.csv")