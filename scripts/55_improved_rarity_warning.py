import pandas as pd

confidence = pd.read_csv("prediction_confidence_results.csv")
rarity = pd.read_csv("rare_genome_detection_results.csv")

df = confidence.copy()

df["Max_similarity_to_training"] = rarity["Max_similarity_to_training"]

def final_warning(row):
    conf = row["Confidence_score"]
    sim = row["Max_similarity_to_training"]

    if conf < 0.70 and sim < 0.70:
        return "HIGH RISK: low confidence + rare genome pattern"

    elif conf < 0.70:
        return "LOW CONFIDENCE: recommend AST/MIC confirmation"

    elif sim < 0.50:
        return "RARE GENOME PATTERN: prediction should be reviewed"

    elif conf < 0.85:
        return "MEDIUM CONFIDENCE: interpret with caution"

    else:
        return "RELIABLE PREDICTION"

df["Final_AI_warning"] = df.apply(final_warning, axis=1)

print("\nFinal warning counts:")
print(df["Final_AI_warning"].value_counts())

print("\nHighest-risk predictions:")
print(
    df[df["Final_AI_warning"].str.contains("HIGH RISK")]
    .head(20)
)

df.to_csv("final_confidence_rarity_warnings.csv", index=False)

print("\nSaved: final_confidence_rarity_warnings.csv")