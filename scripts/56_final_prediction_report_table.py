import pandas as pd

warnings = pd.read_csv("final_confidence_rarity_warnings.csv")
explanations = pd.read_csv("prediction_explanations.csv")

final = warnings.copy()

final["Top_biological_features"] = explanations["Top_features"]

final = final[
    [
        "True_label",
        "Predicted_label",
        "Confidence_score",
        "Confidence_level",
        "Max_similarity_to_training",
        "Final_AI_warning",
        "Top_biological_features",
        "Correct"
    ]
]

final.to_csv("final_ai_prediction_report_table.csv", index=False)

print("Saved: final_ai_prediction_report_table.csv")

print("\nPreview:")
print(final.head(20))