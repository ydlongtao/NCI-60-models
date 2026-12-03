# Validation of the NCI-60 melanoma screening model

[简体中文](验证报告.md) · [English project overview](../README.en.md)

**The frozen model enriched for active compounds, with one additional hit over Morgan similarity at the prespecified 5% screening budget.** Extra Trees recovered 233 actives among its first 236 structures. Random selection would yield 109.2 on average, a difference of 123.8 hits. The lower bound of the 95% interval for the enrichment factor exceeded 1, meeting the prespecified criterion for enrichment over random selection.

## Test design and results

The cohort was reconstructed from public NCI/DTP data because the authors’ descriptor matrix was unavailable. The training set comprised 18,847 structures (8,719 active). The locked test set comprised 4,711 structures (2,179 active) across 2,419 scaffold groups, all held out from training. The production screening command received only compound IDs and SMILES. Experimental labels were joined after ranking.

| Method | Budget | Hits / selected | Random expectation | Enrichment factor (95% interval) |
|---|---:|---:|---:|---:|
| Extra Trees | Top 5% | 233 / 236 | 109.2 | 2.13 (1.82–2.63) |
| Extra Trees | Top 10% | 463 / 472 | 218.3 | 2.12 (1.79–2.61) |
| Morgan similarity | Top 5% | 232 / 236 | 109.2 | 2.13 (1.80–2.56) |
| Morgan similarity | Top 10% | 454 / 472 | 218.3 | 2.08 (1.80–2.43) |

Average precision was 0.898 (95% interval 0.86–0.93) for Extra Trees and 0.816 (0.73–0.88) for Morgan similarity. Intervals were estimated by resampling test scaffolds 1,000 times with the model fixed. The one-hit difference at 5% is a point estimate on this cohort. The absolute test hit rate applies to standardized single compounds with complete panel coverage and unambiguous labels. New libraries require experimental validation.

![Frozen model and Morgan baseline on the locked test set](fig1/frozen-performance.en.png)

Panels A and B use continuous scores for the same held-out compounds. Panel C counts unique structures selected at each budget. Gray bars show the expected number of hits under random selection. [Vector figure](fig1/frozen-performance.en.pdf) · [Blind ranking](ranking.csv) · [Ranking with experimental labels](ranking_revealed.csv) · [Metrics and intervals](metrics.json)

## Figure 1B–F

![Six classifiers on two cohorts, DNN learning curves, and descriptor permutation importance](fig1/Fig1B-F.png)

- **B. Locked internal test.** Each ROC curve uses continuous scores for 4,711 compounds. The frozen Extra Trees predictions were checked against the original ranking.
- **C. Temporal validation.** The 2020–2022 NCI/DTP cohort uses the same panel and label rules. Earlier panel NSC identifiers and standardized structures in the development cohort were excluded. Scaffolds may overlap. Only 55 of 1,542 compounds were inactive, so a few inactive compounds can materially affect the curve. This same-source temporal cohort differs from the reference paper’s independent NExT SAR cohort.
- **D–E. DNN training.** A scaffold-held-out subset of the training data controlled early stopping for the fully connected 153→32→8→1 network. Blue and orange show training and validation. D shows binary cross-entropy plus the L2 penalty. E shows ROC AUC. Validation loss reached its minimum at epoch 161 (green line). Training stopped at epoch 186, and the best weights were used in B and C.
- **F. Descriptor importance.** Extra Trees was refit in each of five scaffold-grouped folds within the training set. Each descriptor was permuted once per held-out fold. The ten descriptors with the largest mean decrease in ROC AUC are shown. Blue points represent folds, pink bars show means, and gray error bars show the standard deviation across folds.

The panel arrangement and palette follow the reference article. All results were calculated from this project’s data. The production screen uses the frozen Extra Trees model. [Figure 1B–F PDF](fig1/Fig1B-F.pdf) · [Per-model ROC AUCs](fig1/auc.csv)
