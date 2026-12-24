import pandas as pd

# =========================
# Load dataset
# =========================

df = pd.read_csv(
    "balanced_200_full_multilayer_with_variants.csv"
)

print("Dataset shape:", df.shape)

# =========================
# Variant columns only
# =========================

variant_cols = [
    c for c in df.columns
    if c.startswith("Variant_")
]

print("Total variant features:", len(variant_cols))

# =========================
# Split R vs S
# =========================

R = df[df["Ampicillin_label"] == "R"]
S = df[df["Ampicillin_label"] == "S"]

# =========================
# Evaluate variants
# =========================

results = []

for col in variant_cols:

    r_freq = R[col].mean()
    s_freq = S[col].mean()

    overall_freq = df[col].mean()

    diff = abs(r_freq - s_freq)

    results.append({
        "Feature": col,
        "R_frequency": r_freq,
        "S_frequency": s_freq,
        "Overall_frequency": overall_freq,
        "Difference": diff
    })

results = pd.DataFrame(results)

# =========================
# Filtering rules
# =========================

filtered = results[
    (results["Overall_frequency"] >= 0.02) &   # not too rare
    (results["Overall_frequency"] <= 0.98) &   # not universal
    (results["Difference"] >= 0.10)            # useful R/S separation
].copy()

filtered = filtered.sort_values(
    "Difference",
    ascending=False
)

print("\nFiltered informative variants:")
print(filtered.head(50))

print("\nKept variants:", len(filtered))

# =========================
# Keep only informative variants
# =========================

keep_cols = filtered["Feature"].tolist()

non_variant_cols = [
    c for c in df.columns
    if not c.startswith("Variant_")
]

final_cols = non_variant_cols + keep_cols

final_df = df[final_cols].copy()

# =========================
# Save
# =========================

filtered.to_csv(
    "informative_target_variants.csv",
    index=False
)

final_df.to_csv(
    "balanced_200_filtered_variant_dataset.csv",
    index=False
)

print("\nSaved:")
print("- informative_target_variants.csv")
print("- balanced_200_filtered_variant_dataset.csv")

print("\nFinal dataset shape:")
print(final_df.shape)