# Sigma clustering

Removes conformers with nearly identical sigma profiles from the CRENSO and
GNNImplicitSolvent ensembles before the DFT refinement (paper Section 3.3, SI Section B.5).

Two steps per ensemble:

```bash
# 1. ORCA r2SCAN-3c CPCM single point for every conformer (gives the COSMO surfaces)
python orca_single_points.py ensemble.xyz surfaces/ --orca /path/to/orca

# 2. sigma profiles, pairwise similarity and greedy clustering at 0.97
python sigma_clustering.py ensemble.xyz surfaces/ kept.xyz --order xyz    # CRENSO
python sigma_clustering.py ensemble.xyz surfaces/ kept.xyz --order orca   # GNNImplicitSolvent
```

`kept.xyz` holds the kept conformers in energy order and `kept.json` lists, for every
conformer, the kept conformer it was assigned to.

## What the code does

- **Surface.** ORCA writes the surface segments in atomic units; they are converted to
  Angstrom before use.
- **Sigma profile.** The segment charge densities are averaged with the usual COSMO-RS
  radius of 0.5 A, and the segment areas are distributed on a grid from -0.030 to
  +0.029 e/A^2 in steps of 0.001 e/A^2.
- **Similarity** of the profiles p and q of two conformers:
  S = 1 - sum|p - q| / (sum p + sum q). S is 1 for identical profiles.
- **Greedy clustering.** Conformers are taken from low to high energy. A conformer is
  removed if S >= 0.97 with a conformer kept before, so the lowest-energy conformer is
  always kept. The energy is the CENSO free energy for CRENSO and the r2SCAN-3c
  single-point energy for GNNImplicitSolvent.

## Requirements

Python 3 with NumPy, and ORCA (we used 6.1.0) for step 1.
