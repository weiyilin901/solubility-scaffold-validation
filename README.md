# Predicting aqueous solubility on unseen molecular scaffolds

[中文复现与上传指南](docs/guide_zh.md) · [Guided notebook](walkthrough.ipynb) · [Study design](docs/workflow.png) · [Results table](reference/metrics.csv)

**Do 85 structural fragment counts help a solubility model transfer to a separate assay?** On 1,581 external molecules across 956 unseen scaffolds, adding fragment counts reduced RMSE by **11.5%**. The 95% paired scaffold bootstrap interval for the difference was **[−0.203, −0.105]** log units.

![Predicted versus measured external logS and bootstrap differences](reference/external.png)

Each point represents a molecule from the same pH 7.4 assay. Dashed diagonals indicate exact prediction. The histogram shows 5,000 paired resamples of the 956 scaffold groups. Negative differences favor the larger representation.

| Model | Scaffold CV RMSE | External RMSE | External MAE | External R² | External Spearman ρ |
|---|---:|---:|---:|---:|---:|
| Training mean | 2.256 | 1.477 | 1.210 | −1.458 | — |
| HGB, 17 descriptors | 1.082 | 1.324 | 1.060 | −0.975 | 0.231 |
| HGB, 17 descriptors + 85 counts | 1.003 | 1.171 | 0.956 | −0.546 | 0.250 |

**Interpretation.** Both models beat the training-mean baseline on the external set. Both have negative external R² relative to the observed test mean, and ranking remains weak. For the 87 measurements below logS −6, adding counts increased MAE by 0.157. This comparison estimates the joint contribution of the fragment set in one independent assay. It cannot identify the causal effect of an individual functional group.

## Reproduce the study

Use Python 3.12. From the directory containing this README, create a virtual environment and run the study on CPU.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python run.py
python verify.py
```

On Windows PowerShell, activate with `.\.venv\Scripts\Activate.ps1` or invoke `.\.venv\Scripts\python.exe` directly. The first run fetches two input tables into `data/`. To reuse local snapshots, put `aqsoldb.csv` and `chembl.csv` there and run `python run.py --offline`. The tests use tiny fixtures and require no dataset downloads.

The [reference directory](reference/) contains frozen folds, summary tables and plots. New runs write to `results/`. Verification checks cohort sizes, overlap, aggregate scores and bootstrap intervals at three decimals. A changed assay snapshot or environment may yield different results. Compare `results/run.json` with the [reference manifest](reference/run.json) before interpreting a mismatch.

## Experimental design

1. **Development.** Filter 9,982 AqSolDB records to 6,534 parseable single-component cyclic structures. Compare a mean predictor, standardized ridge regression and histogram-based gradient boosting (HGB) with random and scaffold-grouped fivefold cross-validation. Pool held-out predictions across folds.
2. **Feature ablation.** Hold model settings and molecules fixed. Compute 17 descriptors from the original structures, then append 85 RDKit `fr_` counts. HGB uses 150 iterations, learning rate 0.1, at most 31 leaves and no early stopping.
3. **External evaluation.** Keep original ChEMBL concentrations strictly between 0.10 and 1,500 µM and convert using logS = log₁₀(value in µM) − 6. Remove duplicate structures, then exclude matches to AqSolDB by standardized parent connectivity and Murcko scaffold. Fit both models on all development molecules.
4. **Uncertainty.** Draw whole test scaffolds with replacement. Include every molecule in each selected group with its multiplicity and calculate RMSE(102) − RMSE(17). Use the 2.5th and 97.5th percentiles. This interval conditions on the two fitted models.

Internal grouping uses scaffolds of the original molecules. External screening uses ChargeParent followed by the first InChIKey block and the parent scaffold. Three training structures lose their ring during standardization. The pipeline checks all 6,295 available parent keys, including those three, and 1,698 nonempty parent scaffolds. The additional keys excluded no external molecules in the reference run.

### Reading the outputs

| File | What to inspect |
|---|---|
| `metrics.csv` | Random, scaffold and external scores. Bias is predicted minus observed logS. |
| `split_audit.csv` | Training and held-out counts plus shared scaffolds per fold. |
| `internal.csv`, `external.csv` | Out-of-fold and external predictions, with molecule IDs and scaffolds. |
| `bootstrap.csv`, `comparison.json` | Paired draws, effect estimates and percentile intervals. |
| `error_by_logS.csv` | Signed and absolute error by external solubility interval. |
| `run.json` | Dataset hashes, filtering counts, model settings, feature names and package versions. |

The initial benchmark uses published AqSolDB values for the base descriptors (`hgb8`, `hgb17`, `hgb102`). Its 102-feature scaffold RMSE is 1.006. The matched cross-source comparison recomputes descriptors with RDKit (`rdkit17`, `rdkit102`), yielding 1.003. The two model labels refer to the same learning algorithm.

![AqSolDB distribution and residuals for the initial eight-feature model](reference/diagnostics.png)

Default folds are keyed by AqSolDB ID to preserve assignments across platforms. Run `python run.py --offline --new-folds --out results/rebuilt` to generate them with KFold and GroupKFold. Ties in group sizes can change the exact composition of the folds. The external evaluation is independent of these assignments.

## Data and attribution

- [AqSolDB versioned CSV](https://github.com/mcsorkun/AqSolDB/blob/98cdd10a372058743e4f3fb950a1c9974ec9603a/results/data_curated.csv) · Sorkun, Khetan & Er, [Scientific Data (2019)](https://doi.org/10.1038/s41597-019-0151-1).
- [AstraZeneca assay CHEMBL3301364](https://www.ebi.ac.uk/chembl/explore/assay/CHEMBL3301364) · Wenzel & Tomkinson, [ChEMBL deposition](https://doi.org/10.6019/CHEMBL3301361). The reference run uses the original activity fields from the 17 December 2026 project snapshot, with 1,763 records. The downloader reads the live assay and caches it locally.
- [RDKit](https://www.rdkit.org/) for molecular structures and descriptors, [scikit-learn](https://scikit-learn.org/) for regression and evaluation.

Raw data remain with their respective providers. Check the applicable source terms before redistributing any data. The repository includes aggregate results and split assignments. Fitted models and local input tables are excluded.
