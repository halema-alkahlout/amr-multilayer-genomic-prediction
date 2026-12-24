# Results

Ablation outputs that back the tables in the manuscript.

| File | Backs | Produced by |
|---|---|---|
| `clean_xgboost_layer_ablation_results.csv` | Table 2, cumulative layer ablation | `scripts/xgboost_layer_ablation_clean.py` |
| `multi_antibiotic_mechanism_ablation_FULL.csv` | Supplementary Table S2, full cohorts | `scripts/multi_antibiotic_mechanism_ablation_full.py` |
| `multi_antibiotic_mechanism_ablation_BALANCED.csv` | Supplementary Table S2, class-balanced cohorts | `scripts/multi_antibiotic_mechanism_ablation_balanced.py` |

## Predictor counts

The cumulative ablation and the mechanism ablation are separate pipelines that
construct their feature sets independently, so their predictor counts are not
interchangeable.

- Cumulative pipeline (Table 2): `ALL_CLEAN_LAYERS` = 2,766 predictors.
- Mechanism pipeline (Table S2): `ALL_MECHANISM_LAYERS` = 2,767 raw predictors,
  of which 2,760 vary within the cohort.

Check which pipeline a number comes from before comparing it with another.
