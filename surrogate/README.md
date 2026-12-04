# Surrogate models for the CE effect

Can cheap 2D descriptors tell in advance whether the full conformer ensemble (CE) gives a different COSMO-RS error
than the lowest-energy conformer (LEC)? This folder holds the surrogate models of Section 5.2 and SI Section E
of the paper.

For every system with at least one flexible compound (two or more COSMOconf conformers), the target is

    delta = MAE(LEC) - MAE(CE)

taken from the COSMOconf predictions (for LLE, the errors in log10 K). We use it in two forms: the signed
delta, z-scored within each property, and its magnitude, log(1 + |delta| / SD). Random forest, extra trees and
gradient boosting models learn the targets from the descriptors of the solute and the solvent. Their R2 is
cross-validated in five folds grouped by solute, so a solute never appears in both training and test data. The
script also computes a learning curve for the random forest and a Gamma test. The Gamma test estimates how much of
the target's variance no model can explain from these descriptors.

## Files

- `descriptors.py`: the 217 standard RDKit descriptors and 15 topological descriptors of a molecule, computed
  from its SMILES. The topological ones describe how far apart the polar atoms are and how many rotatable bonds
  lie between them.
- `surrogate.py`: builds the data set, trains the models and runs the Gamma test.
- `cosmoconf_conformers.csv`: the number of COSMOconf conformers of each compound, used to skip systems where
  CE and LEC are the same.

## Running it

Download `predictions.csv` from the Zenodo record (https://doi.org/10.5281/zenodo.24829454), then

```bash
python surrogate.py predictions.csv --jobs 8
```

It needs Python 3.11 with RDKit, NumPy, SciPy and scikit-learn (we used scikit-learn 1.8.0). The results are
printed and written to `surrogate_results.json`.

Newer RDKit versions give slightly different values for a few descriptors. With the data
from Zenodo, the R2 of the magnitude agrees with Table 4 of the paper to within 0.01 and that of the signed target
to within 0.02. The Gamma-test bounds are 0.65 (magnitude) and 0.32 (signed), compared with 0.65 and 0.33.
