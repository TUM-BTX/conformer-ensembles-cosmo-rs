# Surrogate models

Surrogate models that predict the difference in COSMO-RS error between the full conformer ensemble (CE) and the
lowest-energy conformer (LEC) from 2D descriptors (paper Section 5.2, SI Section E).

```bash
python surrogate.py predictions.csv --jobs 8
```

`predictions.csv` is the table of predicted values from the Zenodo record
(https://doi.org/10.5281/zenodo.24829454). The results are printed and written to `surrogate_results.json`.

## What the code does

- **Systems**: those with at least one compound with two or more COSMOconf conformers
  (`cosmoconf_conformers.csv`); otherwise CE and LEC are the same.
- **Target**: delta = MAE(LEC) - MAE(CE) of the COSMOconf predictions (LLE: errors in log10 K), used as the
  signed delta z-scored within each property and as the magnitude log(1 + |delta| / SD).
- **Descriptors** (`descriptors.py`): 217 RDKit descriptors and 15 topological descriptors of the solute and
  the solvent, computed from the SMILES.
- **Models**: random forest, extra trees and gradient boosting, scored by the R2 of a 5-fold cross-validation
  grouped by solute. The script also gives the learning curve of the random forest and the Gamma-test upper
  bound of R2.

Newer RDKit versions give slightly different values for a few descriptors. With the data from Zenodo, the R2
values agree with Table 4 of the paper to within 0.02.

## Requirements

Python 3.11 with RDKit, NumPy, SciPy and scikit-learn (we used 1.8.0).
