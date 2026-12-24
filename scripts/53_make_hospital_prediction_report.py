import pandas as pd

df = pd.read_csv("prediction_explanations_with_warnings.csv")

reports = []

for i, row in df.iterrows():

    report = f"""
==============================
E. coli Ampicillin Resistance AI Report
Sample ID: Test_{i+1}

Prediction: {row['Predicted_label']}
True label: {row['True_label']}
Confidence score: {row['Confidence']:.3f}

Clinical warning:
{row['Clinical_warning']}

Top biological explanation features:
{row['Top_features']}

Interpretation:
This prediction is based on genome-derived AMR and plasmid features extracted from the FASTA sequence. Low-confidence results should be confirmed with phenotypic AST/MIC testing.
==============================
"""

    reports.append(report)

with open("hospital_style_prediction_reports.txt", "w") as f:
    f.write("\n".join(reports))

print("Saved: hospital_style_prediction_reports.txt")
print("\nExample report:")
print(reports[0])