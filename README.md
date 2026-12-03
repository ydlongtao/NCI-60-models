# NCI-60 melanoma compound screening

English · [简体中文](README.zh-CN.md)

This project ranks compounds by their predicted ability to inhibit growth across eight melanoma cell lines. It includes a frozen Extra Trees model trained on public NCI/DTP measurements, a Morgan fingerprint similarity baseline, and the experimental labels used to evaluate both rankings.

> [!IMPORTANT]
> **At a 5% screening budget, Extra Trees and traditional Morgan similarity performed almost identically.** Among 236 prioritized compounds, Extra Trees recovered 233 known actives and Morgan similarity recovered 232. Both achieved about 2.13-fold enrichment over random selection. Extra Trees scored higher across the full ranking, but this study has yet to demonstrate a consistent practical advantage over the traditional method on new libraries.

## Locked-test performance

The training set contained 18,847 unique structures. The locked test set contained 4,711 structures, including 2,179 actives (46.3%), and shared no scaffold with training. The Morgan baseline ranks each compound by its highest Tanimoto similarity to an active training compound.

| Metric | Extra Trees | Morgan similarity | Random expectation |
|---|---:|---:|---:|
| Hits in the top 5% (236 compounds) | 233 | 232 | 109.2 |
| Hits in the top 10% (472 compounds) | 463 | 454 | 218.3 |
| Average precision across the full ranking | 0.898 | 0.816 | — |

![Locked-test ROC, precision–recall curves, and hits at fixed screening budgets](results/fig1/frozen-performance.en.png)

Extra Trees achieved a ROC AUC of 0.904 on the locked test set and 0.728 on a later NCI cohort. The hit rate in a new library will depend on its chemical composition and active prevalence and requires experimental confirmation. [Validation report](results/validation.en.md) · [Compound-level rankings and labels](results/ranking_revealed.csv) · [Figure 1B–F](results/fig1/Fig1B-F.pdf)

## Screen a library

Use Linux and Python 3.12. The example below scores the public test library. To screen your own collection, supply a UTF-8 CSV with the columns `compound_id` and `smiles`.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum -c models/SHA256SUMS
./run screen data/blind.csv example-ranking.csv
```

The output ranks unique standardized structures and retains every input row. It includes the uncalibrated activity score, nearest training compound, similarity, scaffold, duplicate mappings, and reasons for failed predictions.

## Reproduce the analysis

Activity is defined by median GI₅₀ across the eight cell lines. A compound is active at ≤10 µM and inactive at ≥32 µM. Only compounds with complete panel coverage and an unambiguous class after accounting for assay limits enter the cohort. Extra Trees uses 153 two-dimensional RDKit descriptors. The baseline uses 2,048-bit Morgan fingerprints with radius 2.

```bash
# Retrieve the same NCI data snapshot used in this project.
tail -n +2 raw/SOURCES.tsv | while read -r file url; do
  curl -fL --retry 3 "$url" -o "raw/$file" || exit 1
done
sha256sum -c raw/SHA256SUMS
./run train
./run validate
```

The US National Cancer Institute Developmental Therapeutics Program provides the source data. NSC identifiers link measurements to compounds. The repository includes cohort assignments, checksums, and the frozen model. [NCI/DTP downloads](https://dctd.cancer.gov/data-tools-biospecimens/data/bulk-data-downloads) · [Cohort and label construction](src/prepare.py) · [Figure and comparative-model code](figsrc)

## Reference article and license

Xiao Li et al., *AI-Driven Discovery of Nodakenin as a Novel Molecular Glue Targeting the TRIM28-NR4A1-LCN2 Axis to Induce Ferroptosis in Melanoma*, Advanced Science (2026), e78734. © 2026 The Authors. Published by Wiley-VCH GmbH. The attached article is reproduced unchanged under CC BY 4.0. This project independently implements the screening approach using public data. [Article PDF](papers/ADVS-9999-e78734.pdf) · [DOI](https://doi.org/10.1002/advs.78734) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
