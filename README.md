# Modular multi-layer genomic prediction of antimicrobial resistance in *Escherichia coli*

Code, trained model and prediction pipeline for the study:

> Alkahlout H., Eker C. *Antibiotic-dependent value of modular genomic feature layers for machine-learning prediction of antimicrobial resistance in Escherichia coli.*

The framework organises whole-genome sequence information into six biologically distinct feature layers, tests each layer's incremental predictive contribution against an established-determinant baseline, and extends the same architecture to ceftriaxone, ciprofloxacin and trimethoprim-sulfamethoxazole.

## Repository structure

```
scripts/     Numbered analysis pipeline, 01 to 108, run in order
pipeline/    Deployed prediction pipeline (FASTA in, prediction out)
model/       Trained isotonic-calibrated XGBoost model and feature order
```

### scripts/

The numbered series reproduces the full analysis, from phenotype cleaning through
feature engineering, model comparison, layer ablation, cross-antibiotic evaluation
and lineage-aware validation.

Selected entry points:

| Script | Purpose |
|---|---|
| `01_clean_phenotype.py` | Phenotype cleaning, R/S only |
| `02_genome_qc.py` | Assembly length and contig-count filtering |
| `45_parse_amrfinder_1000.py` | AMRFinderPlus feature construction |
| `88_parse_mobsuite_1000.py` | MOB-suite mobile-genetic feature construction |
| `100_create_protein_impact_v2_filtered_features.py` | Protein V2 representation |
| `105_create_final_all_layers_matrix.py` | Unified feature matrix |
| `77_lineage_aware_validation_1000.py` | MLST lineage-aware validation |
| `80_calibrated_confidence_model.py` | Random forest calibration comparison |

### pipeline/

```
run_prediction.py          Assembled FASTA to prediction
create_clinical_report.py  Formats the clinical-style report
modules/                   One module per feature layer
```

### model/

```
final_xgboost_calibrated_model.pkl   Isotonic-calibrated XGBoost model
final_model_feature_order.pkl        Frozen 2,767-predictor feature order
final_model_metadata.json            Model metadata
```

## Software versions

Prediction pipeline: Python 3.14.5, pandas 3.0.3, NumPy 2.4.6, scikit-learn 1.9.1,
XGBoost 3.4.2, joblib 1.6.0.

Bioinformatics tools: AMRFinderPlus 4.2.7 (database 2026-03-24.1), PlasmidFinder 2.1.6,
MOB-suite 3.1.9, IntegronFinder 2.0.6, SnpEff 5.0e, mlst 2.33.1, BWA-MEM 0.7.18,
samtools 1.18, bcftools 1.23.1.

All analyses were run under WSL Ubuntu 24.04 LTS.

## Data

Whole-genome assemblies and antimicrobial susceptibility phenotypes are publicly
available from NCBI Pathogen Detection (https://www.ncbi.nlm.nih.gov/pathogens/).
Isolate identifiers and GenBank assembly accessions are listed in Supplementary
Table 1 of the paper.

## Intended use

This is a research prototype. It has not been clinically validated. Predictions are
intended to be confirmed by phenotypic antimicrobial susceptibility testing and
should not be used to guide treatment.
