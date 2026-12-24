import pandas as pd

df = pd.read_csv("prediction_explanations.csv")

def warning_label(row):
    confidence = row["Confidence"]

    if confidence < 0.70:
        return "LOW CONFIDENCE - recommend confirmatory AST / manual review"
    elif confidence < 0.85:
        return "MEDIUM CONFIDENCE - interpret with caution"
    else:
        return "HIGH CONFIDENCE"

df["Clinical_warning"] = df.apply(warning_label, axis=1)

print(df.head(30))

print("\nWarning counts:")
print(df["Clinical_warning"].value_counts())

df.to_csv("prediction_explanations_with_warnings.csv", index=False)

print("\nSaved: prediction_explanations_with_warnings.csv")