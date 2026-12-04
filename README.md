# conformer-ensembles-cosmo-rs

Code and settings for the paper

> **The effect of conformer ensembles and their generation method on COSMO-RS
> predictions of phase equilibria**

In the paper we compare three ways of generating conformer ensembles (CEs) for COSMO-RS:
COSMOconf, CRENSO and GNNImplicitSolvent. We then test how the choice affects predicted solvation
free energies, partition coefficients and liquid-liquid equilibria. This repository holds the code
we used to generate the ensembles, refine them, run COSMOtherm on them and analyse their
intramolecular hydrogen bonds. The curated data sets and the predicted values are on Zenodo
(link below).

## The workflow

The folders follow the order of the calculations. Each one has its own README with the details
and the program versions we used.

1. [`molecule_sets/`](molecule_sets/): the molecules of each part of the study, with names,
   SMILES, CAS numbers and synonyms, and the literature references of the LLE data.
2. Conformer generation, one folder per method:
   - [`crenso/`](crenso/): CREST conformer search followed by four CENSO refinement steps.
   - [`gnnis/`](gnnis/): minimization of RDKit conformers with GNNImplicitSolvent in 12
     solvents.
   - COSMOconf has no folder here. We ran it with its standard job template
     `BP-TZVPD-FINE-COSMO+GAS_18`.
3. [`sigma_clustering/`](sigma_clustering/): removes CRENSO and GNNImplicitSolvent conformers
   whose sigma profiles are nearly the same as another conformer's (r2SCAN-3c single points with
   ORCA).
4. [`refinement/`](refinement/): BP86 COSMO and gas-phase calculations of the remaining
   conformers with COSMOconf, so that all three methods end up at the same level of theory.
5. [`cosmotherm/`](cosmotherm/): COSMOtherm calculations of the benchmark systems with the
   full CE or with the lowest-energy conformer only.
6. [`ihb_coverage/`](ihb_coverage/): which intramolecular hydrogen bonds a molecule can form,
   and how many of them each ensemble contains.
7. [`surrogate/`](surrogate/): surrogate models that predict the effect of the full CE against the
   lowest-energy conformer from 2D descriptors, with the learning curve and the Gamma test.

## Quick start with CRENSO

```bash
conda env create -f environment.yml
conda activate crenso

python crenso/crenso.py --smiles "CC(O)CO" --crest-solvent hexane --censo-solvents h2o
```

The environment covers the Python side of CRENSO. CREST, xTB and ORCA are installed separately;
[`crenso/README.md`](crenso/README.md) explains how. The other folders list their own
requirements.

## Licensed software

COSMOtherm, COSMOconf and TURBOMOLE need a licence, so the COSMO files and the COSMOtherm inputs
and outputs are not shared. With those programs, the scripts in `refinement/` and `cosmotherm/`
reproduce them. ORCA is free for academic use after registration.

## Data

The curated data sets (one JSON file per system) and the table of predicted values are on Zenodo:
https://doi.org/10.5281/zenodo.24829454

## Citation

If you use this code, please cite the paper; see [`CITATION.cff`](CITATION.cff).

## License

See [`LICENSE`](LICENSE).
