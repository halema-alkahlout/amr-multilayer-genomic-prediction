import pandas as pd
import numpy as np

from xgboost import XGBClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    average_precision_score,
    matthews_corrcoef
)

# ============================================================
# FULL / UNBALANCED DATASETS
# ============================================================

datasets = {
    "Ampicillin": (
        "ampicillin_full_ml_dataset.csv",
        "Ampicillin_label"
    ),
    "Ciprofloxacin": (
        "ciprofloxacin_full_ml_dataset.csv",
        "Ciprofloxacin_label"
    ),
    "Ceftriaxone": (
        "ceftriaxone_full_ml_dataset.csv",
        "Ceftriaxone_label"
    ),
    "TMP_SMX": (
        "tmp_smx_full_ml_dataset.csv",
        "TMP_SMX_label"
    )
}

# ============================================================
# FORBIDDEN COLUMNS
# Prevent phenotype/MIC leakage
# ============================================================

def is_forbidden(c):

    lc = c.lower()

    exact_metadata = {
        "isolate",
        "assembly",
        "scheme",
        "st",
        "mlst_qc_warning"
    }

    if lc in exact_metadata:
        return True

    forbidden_words = [
        "label",
        "mic",
        "phenotype",
        "suscept",
        "resistan",
        "antibiotic"
    ]

    return any(word in lc for word in forbidden_words)


# ============================================================
# 5-FOLD STRATIFIED CV
# ============================================================

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

all_results = []

# ============================================================
# EACH ANTIBIOTIC
# ============================================================

for antibiotic, (filename, label_col) in datasets.items():

    print("\n" + "=" * 90)
    print("ANTIBIOTIC:", antibiotic)
    print("=" * 90)

    df = pd.read_csv(filename, low_memory=False)

    df = df[df[label_col].isin(["R", "S"])].copy()

    y = df[label_col].map({
        "S": 0,
        "R": 1
    }).astype(int)

    print("Samples:", len(df))
    print("R:", int((y == 1).sum()))
    print("S:", int((y == 0).sum()))

    # --------------------------------------------------------
    # Genomic columns only
    # --------------------------------------------------------

    genomic_cols = [
        c for c in df.columns
        if not is_forbidden(c)
    ]

    amr = [
        c for c in genomic_cols
        if c.startswith("AMRFinder_")
    ]

    plasmid = [
        c for c in genomic_cols
        if c.startswith("Plasmid_")
    ]

    gene_snpeff = [
        c for c in genomic_cols
        if c.startswith("Gene_")
        or c.startswith("SnpEff_")
    ]

    mob = [
        c for c in genomic_cols
        if c.startswith("MOB_")
    ]

    protein = [
        c for c in genomic_cols
        if c.startswith("ProteinV2_")
    ]

    integron = [
        c for c in genomic_cols
        if c.startswith("Integron_")
    ]

    print("\nFeature groups:")
    print("AMRFinder:", len(amr))
    print("Plasmid:", len(plasmid))
    print("Gene/SnpEff:", len(gene_snpeff))
    print("MOB-suite:", len(mob))
    print("ProteinV2:", len(protein))
    print("Integron:", len(integron))

    # --------------------------------------------------------
    # Each layer independently compared against AMRFinder
    # --------------------------------------------------------

    feature_sets = {

        "AMRFinder_only":
            amr,

        "AMRFinder_plus_Plasmid":
            amr + plasmid,

        "AMRFinder_plus_GeneSnpEff":
            amr + gene_snpeff,

        "AMRFinder_plus_MOB":
            amr + mob,

        "AMRFinder_plus_ProteinV2":
            amr + protein,

        "AMRFinder_plus_Integron":
            amr + integron,

        "ALL_MECHANISM_LAYERS":
            amr
            + plasmid
            + gene_snpeff
            + mob
            + protein
            + integron
    }

    # --------------------------------------------------------
    # Train/evaluate each feature set
    # --------------------------------------------------------

    for set_name, cols in feature_sets.items():

        cols = list(dict.fromkeys(cols))

        X = df[cols].copy()

        X = X.apply(
            pd.to_numeric,
            errors="coerce"
        ).fillna(0)

        # Remove constant features
        variable_cols = [
            c for c in X.columns
            if X[c].nunique() > 1
        ]

        X = X[variable_cols]

        print("\n---")
        print("Feature set:", set_name)
        print("Raw feature count:", len(cols))
        print("Variable feature count:", X.shape[1])

        fold_results = []

        for fold, (train_idx, test_idx) in enumerate(
            cv.split(X, y),
            start=1
        ):

            X_train = X.iloc[train_idx]
            X_test = X.iloc[test_idx]

            y_train = y.iloc[train_idx]
            y_test = y.iloc[test_idx]

            # -----------------------------------------------
            # Calculate class weight ONLY from training fold
            # -----------------------------------------------

            n_negative = int((y_train == 0).sum())
            n_positive = int((y_train == 1).sum())

            scale_pos_weight = (
                n_negative / n_positive
                if n_positive > 0
                else 1.0
            )

            model = XGBClassifier(
                n_estimators=500,
                max_depth=6,
                learning_rate=0.05,
                subsample=0.8,
                colsample_bytree=0.8,
                objective="binary:logistic",
                eval_metric="logloss",
                scale_pos_weight=scale_pos_weight,
                random_state=42,
                n_jobs=-1
            )

            model.fit(
                X_train,
                y_train
            )

            pred = model.predict(X_test)
            proba = model.predict_proba(X_test)[:, 1]

            fold_results.append({

                "Accuracy":
                    accuracy_score(y_test, pred),

                "Balanced_accuracy":
                    balanced_accuracy_score(
                        y_test,
                        pred
                    ),

                "Precision_R":
                    precision_score(
                        y_test,
                        pred,
                        zero_division=0
                    ),

                "Recall_R":
                    recall_score(
                        y_test,
                        pred,
                        zero_division=0
                    ),

                "F1_R":
                    f1_score(
                        y_test,
                        pred,
                        zero_division=0
                    ),

                "ROC_AUC":
                    roc_auc_score(
                        y_test,
                        proba
                    ),

                "PR_AUC":
                    average_precision_score(
                        y_test,
                        proba
                    ),

                "MCC":
                    matthews_corrcoef(
                        y_test,
                        pred
                    )
            })

        metrics = pd.DataFrame(fold_results)

        result = {
            "Antibiotic": antibiotic,
            "Feature_set": set_name,
            "Samples": len(df),
            "R": int((y == 1).sum()),
            "S": int((y == 0).sum()),
            "Raw_feature_count": len(cols),
            "Variable_feature_count": X.shape[1]
        }

        metric_names = [
            "Accuracy",
            "Balanced_accuracy",
            "Precision_R",
            "Recall_R",
            "F1_R",
            "ROC_AUC",
            "PR_AUC",
            "MCC"
        ]

        for metric in metric_names:

            result[f"{metric}_mean"] = (
                metrics[metric].mean()
            )

            result[f"{metric}_std"] = (
                metrics[metric].std()
            )

        all_results.append(result)

        print("Accuracy:",
              round(result["Accuracy_mean"], 4))

        print("Balanced accuracy:",
              round(result["Balanced_accuracy_mean"], 4))

        print("Precision R:",
              round(result["Precision_R_mean"], 4))

        print("Recall R:",
              round(result["Recall_R_mean"], 4))

        print("F1 R:",
              round(result["F1_R_mean"], 4))

        print("ROC-AUC:",
              round(result["ROC_AUC_mean"], 4))

        print("PR-AUC:",
              round(result["PR_AUC_mean"], 4))

        print("MCC:",
              round(result["MCC_mean"], 4))


# ============================================================
# SAVE
# ============================================================

results = pd.DataFrame(all_results)

output = "multi_antibiotic_mechanism_ablation_FULL.csv"

results.to_csv(
    output,
    index=False
)

print("\n" + "=" * 90)
print("FINAL RESULTS")
print("=" * 90)

display_cols = [
    "Antibiotic",
    "Feature_set",
    "Samples",
    "R",
    "S",
    "Accuracy_mean",
    "Balanced_accuracy_mean",
    "Recall_R_mean",
    "F1_R_mean",
    "ROC_AUC_mean",
    "PR_AUC_mean",
    "MCC_mean"
]

print(
    results[display_cols]
    .round(4)
    .to_string(index=False)
)

print("\nSaved:", output)
print("\nFINISHED SUCCESSFULLY")
