import pandas as pd
import numpy as np

from sklearn.model_selection import StratifiedKFold, cross_validate
from sklearn.feature_selection import VarianceThreshold
from sklearn.pipeline import Pipeline

from xgboost import XGBClassifier


# ============================================================
# 1. LOAD FINAL MASTER MATRIX
# ============================================================

DATA_FILE = (
    "/mnt/c/Users/HP/Desktop/AMPICILIN/"
    "master_final_feature_matrix_1000_all_layers.csv"
)

df = pd.read_csv(
    DATA_FILE,
    low_memory=False
)

print("Dataset shape:", df.shape)

print("\nTarget counts:")
print(
    df["Ampicillin_label"].value_counts()
)


# ============================================================
# 2. DEFINE TARGET
# ============================================================

y = df["Ampicillin_label"].map({
    "R": 1,
    "S": 0
})

if y.isna().any():
    raise ValueError(
        "Unexpected Ampicillin_label values found."
    )


# ============================================================
# 3. DEFINE CLEAN FEATURE GROUPS
# ============================================================

amr_features = [
    c for c in df.columns
    if c.startswith("AMRFinder_")
]

plasmid_features = [
    c for c in df.columns
    if c.startswith("Plasmid_")
]

gene_snpeff_features = [
    c for c in df.columns
    if c.startswith("Gene_")
]

mob_features = [
    c for c in df.columns
    if c.startswith("MOB_")
]

protein_features = [
    c for c in df.columns
    if c.startswith("ProteinV2_")
]

integron_features = [
    c for c in df.columns
    if c.startswith("Integron_")
]


print("\nFeature-group counts:")
print("AMRFinder:", len(amr_features))
print("Plasmid:", len(plasmid_features))
print("Gene/SnpEff:", len(gene_snpeff_features))
print("MOB-suite:", len(mob_features))
print("ProteinV2:", len(protein_features))
print("Integron:", len(integron_features))


# ============================================================
# 4. CHECK THAT NO MIC / METADATA FEATURES ENTER MODEL
# ============================================================

all_clean_features = (
    amr_features
    + plasmid_features
    + gene_snpeff_features
    + mob_features
    + protein_features
    + integron_features
)

bad_terms = [
    "mic",
    "ampicillin_label",
    "isolate",
    "assembly",
    "scheme",
    "mlst_qc",
]

bad_features = [
    c for c in all_clean_features
    if any(term in c.lower() for term in bad_terms)
]

print("\nPotential forbidden features found:")
print(bad_features)

if len(bad_features) > 0:
    raise ValueError(
        "Forbidden / metadata / MIC feature detected."
    )


# ============================================================
# 5. DEFINE CUMULATIVE ABLATION FEATURE SETS
# ============================================================

feature_sets = {
    "AMRFinder_only":
        amr_features,

    "AMRFinder_plus_Plasmid":
        amr_features
        + plasmid_features,

    "AMRFinder_Plasmid_GeneSnpEff":
        amr_features
        + plasmid_features
        + gene_snpeff_features,

    "AMRFinder_Plasmid_GeneSnpEff_MOB":
        amr_features
        + plasmid_features
        + gene_snpeff_features
        + mob_features,

    "AMRFinder_Plasmid_GeneSnpEff_MOB_ProteinV2":
        amr_features
        + plasmid_features
        + gene_snpeff_features
        + mob_features
        + protein_features,

    "ALL_CLEAN_LAYERS":
        amr_features
        + plasmid_features
        + gene_snpeff_features
        + mob_features
        + protein_features
        + integron_features
}


# ============================================================
# 6. SAME XGBOOST MODEL FOR EVERY FEATURE SET
# ============================================================

def make_xgb():

    return XGBClassifier(
        n_estimators=300,
        learning_rate=0.05,
        max_depth=4,
        subsample=0.8,
        colsample_bytree=0.8,
        objective="binary:logistic",
        eval_metric="logloss",
        random_state=42,
        n_jobs=-1
    )


# ============================================================
# 7. SAME 5-FOLD STRATIFIED CV FOR EVERY FEATURE SET
# ============================================================

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

scoring = {
    "accuracy": "accuracy",
    "precision_R": "precision",
    "recall_R": "recall",
    "f1_R": "f1",
    "roc_auc": "roc_auc"
}


# ============================================================
# 8. RUN CONTROLLED ABLATION
# ============================================================

results = []


print("\n" + "=" * 90)
print("CLEAN XGBOOST LAYER ABLATION")
print("=" * 90)


for set_name, features in feature_sets.items():

    print("\n" + "-" * 90)
    print("Feature set:", set_name)
    print("Raw feature count:", len(features))


    X = df[features].copy()


    # Convert everything to numeric safely
    X = X.apply(
        pd.to_numeric,
        errors="coerce"
    ).fillna(0)


    # Same preprocessing + same model
    pipeline = Pipeline([
        (
            "variance_threshold",
            VarianceThreshold(
                threshold=0
            )
        ),
        (
            "xgboost",
            make_xgb()
        )
    ])


    scores = cross_validate(
        pipeline,
        X,
        y,
        cv=cv,
        scoring=scoring,
        n_jobs=1,
        return_train_score=False
    )


    row = {
        "Feature_set":
            set_name,

        "Raw_feature_count":
            len(features),

        "CV_accuracy_mean":
            scores[
                "test_accuracy"
            ].mean(),

        "CV_accuracy_std":
            scores[
                "test_accuracy"
            ].std(),

        "CV_precision_R_mean":
            scores[
                "test_precision_R"
            ].mean(),

        "CV_recall_R_mean":
            scores[
                "test_recall_R"
            ].mean(),

        "CV_f1_R_mean":
            scores[
                "test_f1_R"
            ].mean(),

        "CV_roc_auc_mean":
            scores[
                "test_roc_auc"
            ].mean(),

        "Fold_accuracies":
            list(
                scores[
                    "test_accuracy"
                ]
            )
    }


    results.append(row)


    print(
        "Mean accuracy:",
        round(
            row[
                "CV_accuracy_mean"
            ],
            4
        )
    )

    print(
        "Accuracy SD:",
        round(
            row[
                "CV_accuracy_std"
            ],
            4
        )
    )

    print(
        "Mean precision R:",
        round(
            row[
                "CV_precision_R_mean"
            ],
            4
        )
    )

    print(
        "Mean recall R:",
        round(
            row[
                "CV_recall_R_mean"
            ],
            4
        )
    )

    print(
        "Mean F1 R:",
        round(
            row[
                "CV_f1_R_mean"
            ],
            4
        )
    )

    print(
        "Mean ROC-AUC:",
        round(
            row[
                "CV_roc_auc_mean"
            ],
            4
        )
    )

    print(
        "Fold accuracies:",
        [
            round(x, 4)
            for x in row[
                "Fold_accuracies"
            ]
        ]
    )


# ============================================================
# 9. SAVE RESULTS
# ============================================================

results_df = pd.DataFrame(
    results
)

OUTPUT_FILE = (
    "clean_xgboost_layer_ablation_results.csv"
)

results_df.to_csv(
    OUTPUT_FILE,
    index=False
)


# ============================================================
# 10. PRINT FINAL COMPARISON TABLE
# ============================================================

print("\n" + "=" * 90)
print("FINAL COMPARISON")
print("=" * 90)

display_cols = [
    "Feature_set",
    "Raw_feature_count",
    "CV_accuracy_mean",
    "CV_accuracy_std",
    "CV_precision_R_mean",
    "CV_recall_R_mean",
    "CV_f1_R_mean",
    "CV_roc_auc_mean"
]

print(
    results_df[
        display_cols
    ].to_string(
        index=False
    )
)


# ============================================================
# 11. IDENTIFY BEST FEATURE SET
# ============================================================

best_accuracy_row = results_df.loc[
    results_df[
        "CV_accuracy_mean"
    ].idxmax()
]

best_auc_row = results_df.loc[
    results_df[
        "CV_roc_auc_mean"
    ].idxmax()
]


print("\nBest by accuracy:")
print(
    best_accuracy_row[
        "Feature_set"
    ],
    round(
        best_accuracy_row[
            "CV_accuracy_mean"
        ],
        4
    )
)

print("\nBest by ROC-AUC:")
print(
    best_auc_row[
        "Feature_set"
    ],
    round(
        best_auc_row[
            "CV_roc_auc_mean"
        ],
        4
    )
)


print("\nFinished successfully.")
print("Saved:")
print(
    "- clean_xgboost_layer_ablation_results.csv"
)