"""GNNImplicitSolvent (GNNis) conformer ensemble of one molecule (paper Section 3.2.3, SI Section B.4).

For each of the 12 solvents:
  1. 100 RDKit starting conformers (random seed 42, ETKDG without the experimental torsion preferences); if the
     SMILES has unassigned stereocentres, one stereoisomer is picked at random (seed 42) from up to 10
  2. minimization with GNNImplicitSolvent in the solvent (OpenFF 2.0.0, AM1-BCC charges)
  3. conformers more than 5 kBT (300 K) above the lowest one are discarded
  4. clustering as in Katzberger et al. 2024 (get_cluster_asignments_ordered): going up in energy, a conformer
     starts a new cluster unless one already kept is within 0.75 A heavy-atom RMSD and 2 kJ/mol; the lowest
     conformer of each cluster is kept
The kept conformers of all solvents together form the GNNis ensemble, the input of the sigma clustering.
Tautomers are separate molecules: run the script once per tautomer SMILES.

Usage:
    python generate_gnnis.py SMILES OUTPUT.xyz [--cache DIR]

OUTPUT.xyz holds all kept conformers; the comment line of each gives the solvent and the GNNis energy in kJ/mol.
"""

import argparse
import random
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
from Simulation.helper_functions import get_cluster_asignments_ordered, minimize_mol, mol_to_traj

# the 12 solvents of the greedy set cover (SI B.4), as named in GNNImplicitSolvent
SOLVENTS = ["tip3p", "HMPA", "hexafluroacetone", "glycerin", "cyclohexane", "MTBE",
            "DMPU", "Toluol", "Sulfolane", "14dioxane", "Methanol", "Octanol"]
N_CONFS, SEED = 100, 42
WINDOW = 5 * 0.008314462618 * 300      # 5 kBT at 300 K, kJ/mol
RMSD_NM, ENERGY_KJMOL = 0.075, 2.0     # clustering thresholds (mdtraj works in nm)


def starting_conformers(smiles):
    """Molecule with explicit H and N_CONFS conformers; unassigned stereocentres get a random assignment."""
    opts = StereoEnumerationOptions(tryEmbedding=False, onlyUnassigned=True, unique=True, maxIsomers=10)
    mol = random.Random(SEED).choice(list(EnumerateStereoisomers(Chem.MolFromSmiles(smiles), options=opts)))
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    mol = Chem.AddHs(mol)
    if not AllChem.EmbedMultipleConfs(mol, numConfs=N_CONFS, randomSeed=SEED,
                                      useExpTorsionAnglePrefs=False, numThreads=8):
        raise ValueError(f"no starting conformers for {smiles}")
    return mol


def conformers_in_solvent(mol, solvent, cache):
    """Kept conformers (RDKit molecule) and their energies (kJ/mol) for one solvent."""
    # the cache file stores the force field parameters and charges of the molecule, so all solvents share it
    minimized, _, energies = minimize_mol(mol, solvent, return_traj=True, cache=cache, constraints=None)
    energies = np.asarray(energies, dtype=float)
    low = np.flatnonzero(energies - energies.min() < WINDOW)
    selected = Chem.Mol(minimized)
    selected.RemoveAllConformers()
    for i in low:
        selected.AddConformer(minimized.GetConformer(int(i)), assignId=True)
    _, kept_energies, kept = get_cluster_asignments_ordered(
        mol_to_traj(selected), energies[low], RMSD_NM, ENERGY_KJMOL, mol=selected)
    return kept, [float(e) for e in kept_energies]


def write_xyz(path, blocks):
    with open(path, "w") as f:
        for mol, solvent, energies in blocks:
            for conf, e in zip(mol.GetConformers(), energies):
                f.write(f"{mol.GetNumAtoms()}\nsolvent={solvent} energy_kJmol={e:.6f}\n")
                for atom, p in zip(mol.GetAtoms(), conf.GetPositions()):
                    f.write(f"{atom.GetSymbol()} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles")
    ap.add_argument("output")
    ap.add_argument("--cache", help="force field cache file (default: OUTPUT.cache)")
    a = ap.parse_args()
    cache = a.cache or str(Path(a.output).with_suffix(".cache"))
    mol = starting_conformers(a.smiles)
    blocks = []
    for solvent in SOLVENTS:
        # a molecule without OpenFF parameters fails here in the first solvent and is skipped (SI Section G.2)
        kept, energies = conformers_in_solvent(mol, solvent, cache)
        blocks.append((kept, solvent, energies))
        print(f"{solvent:18s} {len(energies):4d} conformers")
    write_xyz(a.output, blocks)
    print(f"{sum(len(e) for _, _, e in blocks)} conformers in total -> {a.output}")


if __name__ == "__main__":
    main()
