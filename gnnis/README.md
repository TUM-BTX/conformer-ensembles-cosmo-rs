# GNNImplicitSolvent conformer ensembles

This script builds the GNNImplicitSolvent (GNNis) conformer ensemble of a molecule, as described
in Section 3.2.3 of the paper and in SI Section B.4. It starts from 100 RDKit conformers and
minimizes them with GNNis in each of 12 solvents. In every solvent, conformers more than 5 kBT
above the lowest one are dropped, and the rest are clustered (heavy-atom RMSD 0.75 A, 2 kJ/mol),
keeping the lowest conformer of each cluster. The conformers kept in all 12 solvents together are
the ensemble that goes into the sigma clustering (../sigma_clustering).

```bash
python generate_gnnis.py "OCC(O)C" 12propanediol_gnnis.xyz
```

You get one xyz file with all kept conformers; each comment line says which solvent the
conformer comes from and its GNNis energy in kJ/mol. For a molecule with tautomers, run the
script once per tautomer.

## GPU or CPU

The script runs on a GPU if PyTorch finds one, and on the CPU otherwise. We ran the paper
calculations on a GPU. To pick a GPU, or to force the CPU, set `CUDA_VISIBLE_DEVICES`:

```bash
CUDA_VISIBLE_DEVICES=0 python generate_gnnis.py ...   # first GPU
CUDA_VISIBLE_DEVICES= python generate_gnnis.py ...    # CPU only
```

On the CPU a small molecule takes about a minute.

## Requirements

GNNImplicitSolvent 0.1.0 (https://github.com/rinikerlab/GNNImplicitSolvent) with its
dependencies (OpenMM, OpenFF toolkit, AmberTools, mdtraj, PyTorch) and RDKit. If the import fails
with "Cannot find AMBER GAFF", set `AMBERHOME` to the prefix of the conda environment.
