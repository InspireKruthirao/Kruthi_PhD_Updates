# Supacow (cow) vs Urban Soil: smORF function prediction rules

Same rules and grouped 5-fold split (by >= 50% identity sequence cluster) in both runs.
Cow: `Supacow/Gene_Catalog/transformer_run/combinations_results.csv`; Urban Soil: `Urban_Soil/Pixi_Env/transformer_run_seqgroup/combinations_results.csv`.

## Key rules

| ID | Method | Cow acc. (%) | Soil acc. (%) | Cow - soil | Cow cov. (%) | Soil cov. (%) |
|---|---|---|---|---|---|---|
| C027 | Original method (weighted vote, all categories) | 43.5 | 38.9 | +4.6 | 89.6 | 98.0 |
| C028 | Original method (weighted vote, excluding S and R) | 48.5 | 42.5 | +6.0 | 73.8 | 74.8 |
| C559 | Stacked ML + neighbour vote | 56.1 | 53.3 | +2.8 | 98.3 | 100.0 |
| C595 | ESM-2 protein embedding, neural network | 63.0 | 78.4 | -15.4 | 100.0 | 100.0 |
| C631 | Neighbourhood transformer, pre-trained | 58.9 | 61.1 | -2.2 | 100.0 | 100.0 |
| C643 | Neighbourhood transformer, from scratch | 58.3 | 60.7 | -2.4 | 100.0 | 100.0 |
| C619 | Stacked + ESM-2 (best at full coverage) | 73.0 | 79.5 | -6.5 | 100.0 | 100.0 |

## Best 5 rules at full coverage (cow)

| ID | Group | Cow acc. (%) | Soil acc. (%) |
|---|---|---|---|
| C619 | AV. Stacked + ESM-2, grouped 5-fold | 73.0 | 79.5 |
| C607 | AV. Stacked + ESM-2, grouped 5-fold | 65.5 | 73.0 |
| C595 | AU. Protein language model (ESM-2) | 63.0 | 78.4 |
| C583 | AU. Protein language model (ESM-2) | 59.0 | 77.0 |
| C631 | AW. Neighbourhood transformer | 58.9 | 61.1 |

## Best 5 rules at full coverage (Urban Soil)

| ID | Group | Cow acc. (%) | Soil acc. (%) |
|---|---|---|---|
| C619 | AV. Stacked + ESM-2, grouped 5-fold | 73.0 | 79.5 |
| C595 | AU. Protein language model (ESM-2) | 63.0 | 78.4 |
| C583 | AU. Protein language model (ESM-2) | 59.0 | 77.0 |
| C571 | AU. Protein language model (ESM-2) | 48.9 | 74.1 |
| C607 | AV. Stacked + ESM-2, grouped 5-fold | 65.5 | 73.0 |

Over 88 rules scored in both: cow is higher in 10, mean difference -3.0 points.
