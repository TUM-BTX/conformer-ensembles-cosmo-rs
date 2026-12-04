# DFT refinement with COSMOconf

Refines the sigma-clustered CRENSO and GNNImplicitSolvent ensembles with the BP86 COSMO and
gas-phase steps of COSMOconf (paper Section 3.3, SI Sections B.2 and B.5). After this step all
three methods give COSMO files and gas-phase energies at the same levels.

The steps are those of the job template `BP-TZVPD-FINE-COSMO+GAS_18` of COSMOconf 25.0.0
without its conformer generation (template steps 10-40) and without the reduction to at most
150 conformers (step 70). The COSMOconf ensembles themselves were computed with the full
template.

## Steps per molecule

```bash
# GNNImplicitSolvent only: remove geometric duplicates (COSMOconf cluster_geocheck -d 0.5 -a 20)
python cosmoconf_refinement.py gnnis_ensemble.xyz work/ --name NAME --geocheck --cosmoconf $COSMOCONF
#   -> work/geocheck_kept.xyz, the input of the sigma clustering

# sigma clustering (../sigma_clustering) gives kept.xyz; then the COSMOconf job
python cosmoconf_refinement.py kept.xyz work/ --name NAME
cd work && perl $COSMOCONF/cosmoconf_job_wrap.pl job.xml
```

Ensembles with a single conformer skip the geometry check and the clustering.

## What the job does

BP86/def-TZVP COSMO optimisation, geometry clustering, BP86/def2-TZVPD FINE COSMO single
points and COSMOconf's conformer selection (0.2 kcal/mol, `confselect18.def`). The selected
conformers are then optimised in the gas phase (BP86/def-TZVP), with BP86/def2-TZVPD single
points at the gas-phase geometries. The results are in `COSMO_TZVP/`, `COSMO_TZVPD_FINE/`,
`energy_TZVP/` and `energy_TZVPD_FINE/`.

## Notes

- **Single atoms** (noble gases) are optimised in Cartesian coordinates (`BP-TZVP-COSMO-CART`,
  `BP-TZVP-GAS-CART`), because TURBOMOLE cannot build internal coordinates for one atom.
  COSMOconf ships these methods but does not accept them in a job until they are registered:
  call `register_cart_methods()` on a copy of `cosmoconf_job_wrap.pl` and run that copy.
- **Long names.** COSMOconf and TURBOMOLE fail on long file paths. We shortened molecule names
  longer than 80 characters (formula, number and a hash) before passing them as `--name`.

## Requirements

Python 3 (standard library only), COSMOconf 25.0.0 and TURBOMOLE 7.4 (both licensed; we ran
TURBOMOLE 7.4 SMP with 6 cores per molecule).
