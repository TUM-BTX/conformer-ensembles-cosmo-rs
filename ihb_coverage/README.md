# Intramolecular hydrogen-bond coverage

The intra-HB coverage of a conformer ensemble is the fraction of the intra-HB sites of a molecule
that are formed in at least one conformer of the ensemble (paper Section 5.2.1, SI Section H).
The same reference set of sites is used for the CEs of COSMOconf, CRENSO and GNNImplicitSolvent.

```bash
# 1. reference set R: the sites that can form at low energy (GFN2-xTB, gas phase)
python reference_set.py "OC(=O)c1ccccc1O" salicylic_acid_R.json --xtb /path/to/xtb

# 2. coverage of an ensemble (multi-structure xyz, or a folder with COSMO_TZVPD_FINE/*.cosmo)
python ihb_sites.py "OC(=O)c1ccccc1O" salicylic_acid_R.json crenso_ensemble.xyz
python ihb_sites.py "OC(=O)c1ccccc1O" salicylic_acid_R.json crenso_ensemble.xyz --kept 0,2,5   # also after the sigma clustering
```

## Method

- **Candidate sites**: a donor with H and an acceptor, 3 to 10 bonds apart. Donors and acceptors
  come from the RDKit feature definitions, plus aliphatic amine and nitrile N and C-bound Cl, Br
  and I as acceptors.
- **Formed intra-HB**: D...A <= 3.5 A, H...A <= 2.5 A and D-H...A >= 100 degrees. For Cl, Br and
  I acceptors, the distance limits are the sums of the van der Waals radii with the offsets that
  give 2.5 A and 3.5 A for O.
- **Labels**: the atoms are labelled with the symmetry classes of the SMILES, so symmetry-
  equivalent sites count once and every ensemble of a molecule uses the same site names. The
  bonds of an ensemble are perceived from its first conformer.
- **Reference set R** (`reference_set.py`): each candidate site is pulled closed in MMFF94 and
  then optimised with GFN2-xTB, first with a constraint and then freely. The site belongs to R
  if the intra-HB survives the free optimisation within 10 kcal/mol of the lowest energy found.
  The steps and settings are listed at the top of the file.
- **Coverage**: |F & R| / |R|, with F the sites formed in at least one conformer. The conformers
  are used as they are, without optimisation. Molecules with an empty R have no coverage.

The ensembles of the paper are the CRENSO and GNNImplicitSolvent inputs of the sigma clustering
(before), the conformers it keeps (after) and the final COSMO files of all three methods.

## Requirements

Python 3 with RDKit (we used 2025.03.3 for R and 2025.03.6 for the coverage) and NumPy, and
xtb 6.7.1 for the reference sets.
