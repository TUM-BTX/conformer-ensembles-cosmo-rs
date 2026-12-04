"""2D descriptors of a molecule from its SMILES: the 217 standard RDKit descriptors and 15 topological
descriptors that describe how far apart the polar atoms are and how many rotatable bonds lie between them.

    python descriptors.py molecules.txt descriptors.csv      (one SMILES per line)
"""
import csv
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors

RDLogger.DisableLog("rdApp.*")

ROTATABLE = Chem.MolFromSmarts("[!$(*#*)&!D1]-!@[!$(*#*)&!D1]")   # single, non-ring, non-terminal
POLAR, DONOR, ACCEPTOR = {7, 8, 9}, {7, 8}, {7, 8, 9}               # N, O, F
TOPO_NAMES = ["n_polar_atoms", "mean_polar_pair_dist", "max_polar_pair_dist", "mean_rotbonds_between_polar",
              "max_rotbonds_between_polar", "n_flexible_polar_pairs", "frac_rotbonds_polar_relevant",
              "n_intramol_hb_candidates", "flex_polar_product", "gasteiger_charge_span",
              "dist_between_charge_extremes", "charge_sep_index", "frac_polar_acyclic",
              "mean_rotbonds_between_charged", "rotbonds_between_charge_extremes"]


def rdkit_descriptors(mol):
    """All descriptors of RDKit's Descriptors module; non-finite values become None."""
    return {f"rdkit_{k}": (v if v is not None and np.isfinite(v) else None)
            for k, v in Descriptors.CalcMolDescriptors(mol).items()}


def topo_descriptors(mol):
    rot = {frozenset(m) for m in mol.GetSubstructMatches(ROTATABLE)}
    D = Chem.GetDistanceMatrix(mol)
    n = mol.GetNumAtoms()

    def rot_on_path(i, j):
        """Rotatable bonds on the shortest path from atom i to atom j, and those bonds."""
        p = Chem.GetShortestPath(mol, i, j)
        edges = [frozenset(p[k:k + 2]) for k in range(len(p) - 1)]
        on = [e for e in edges if e in rot]
        return len(on), on

    polar = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() in POLAR]
    donors = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() in DONOR and a.GetTotalNumHs() > 0]
    acceptors = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() in ACCEPTOR]

    # separation of the polar atoms, and the rotatable bonds between them
    dists, rots, relevant = [], [], set()
    for a, i in enumerate(polar):
        for j in polar[a + 1:]:
            nrot, on = rot_on_path(i, j)
            dists.append(D[i, j])
            rots.append(nrot)
            relevant.update(on)
    mean_rot = float(np.mean(rots)) if rots else 0.0

    # donor-acceptor pairs 2 to 5 bonds apart with a rotatable bond in between: an intramolecular H-bond
    # that can open and close between conformers
    hb = sum(1 for d in donors for a in acceptors
             if d != a and 2 <= D[d, a] <= 5 and rot_on_path(d, a)[0] >= 1)

    # Gasteiger charges: spread of the charge and the rotatable bonds between the charged regions
    try:
        AllChem.ComputeGasteigerCharges(mol)
        q = np.array([float(a.GetProp("_GasteigerCharge")) for a in mol.GetAtoms()])
        q[~np.isfinite(q)] = 0.0
    except Exception:
        q = np.zeros(n)
    span = dist_ext = sep = rot_ext = 0.0
    if n >= 2 and np.ptp(q) > 0:
        hi, lo = int(np.argmax(q)), int(np.argmin(q))
        iu = np.triu_indices(n, k=1)
        span, dist_ext = float(np.ptp(q)), float(D[hi, lo])
        sep = float(np.sum(q[iu[0]] * q[iu[1]] * D[iu]))
        rot_ext = float(rot_on_path(hi, lo)[0])
    charged = [i for i in range(n) if abs(q[i]) > 1e-3]
    num = den = 0.0
    for a, i in enumerate(charged):
        for j in charged[a + 1:]:
            w = abs(q[i] * q[j])
            num += w * rot_on_path(i, j)[0]
            den += w

    values = [len(polar), float(np.mean(dists)) if dists else 0.0, float(np.max(dists)) if dists else 0.0,
              mean_rot, float(np.max(rots)) if rots else 0.0, sum(r >= 2 for r in rots),
              len(relevant) / len(rot) if rot else 0.0, hb, mean_rot * len(polar), span, dist_ext, sep,
              sum(not mol.GetAtomWithIdx(i).IsInRing() for i in polar) / len(polar) if polar else 0.0,
              num / den if den > 0 else 0.0, rot_ext]
    return {f"topo_{k}": v for k, v in zip(TOPO_NAMES, values)}


def descriptors(smiles):
    mol = Chem.MolFromSmiles(smiles)
    return {**rdkit_descriptors(mol), **topo_descriptors(mol)}


if __name__ == "__main__":
    smiles = [s.strip() for s in open(sys.argv[1]) if s.strip()]
    rows = [{"smiles": s, **descriptors(s)} for s in smiles]
    with open(sys.argv[2], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
