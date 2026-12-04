"""Intramolecular hydrogen-bond (intra-HB) sites of a molecule and their coverage by a conformer ensemble.

Definitions as in SI Section H of the paper:
  - donors and acceptors from the molecular graph: the RDKit feature definitions (BaseFeatures.fdef), plus
    aliphatic amine and nitrile N, and Cl, Br, I bound to carbon as acceptors
  - candidate site: a donor (with H) and an acceptor separated by 3 to 10 bonds; a pair of two atoms that can
    both donate and accept counts once
  - an intra-HB is formed if D...A <= 3.5 A, H...A <= 2.5 A and the D-H...A angle >= 100 degrees; for Cl, Br,
    I acceptors the distance limits are scaled with the van der Waals radii (see cutoffs())
  - sites are labelled with the symmetry classes of the SMILES of the molecule, so that symmetry-equivalent
    sites count once and the labels are the same for every ensemble of the molecule
  - coverage = |F & R| / |R|, F = sites formed in at least one conformer, R = reference set (reference_set.py)

Usage:
    python ihb_sites.py SMILES REFERENCE.json ENSEMBLE [--kept 0,3,5]

ENSEMBLE is a multi-structure xyz file or a folder of COSMO files (COSMO_TZVPD_FINE/*.cosmo below it, or
*.cosmo in it). --kept gives the conformers (0-based, file order) that remain after the sigma clustering;
their coverage is computed in the same molecule as the full ensemble, so that both use the same labels.
"""

import argparse
import json
import os
from pathlib import Path

import numpy as np
from rdkit import Chem, RDConfig
from rdkit.Chem import ChemicalFeatures, rdDetermineBonds, rdMolTransforms

D_A_MAX = 3.5           # Angstrom, N, O, F acceptors
H_A_MAX = 2.5
ANGLE_MIN = 100.0       # degrees
TOPO_MIN, TOPO_MAX = 3, 10
BOHR = 0.52917721

FEATURES = ChemicalFeatures.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
EXTRA_ACCEPTORS = [
    # sp3 amine N (not amide, imine, nitro, protonated or aniline-type) and nitrile N; BaseFeatures omits both
    Chem.MolFromSmarts("[NX3;!$(NC=O);!$(N=*);!$([N+]);!$(N-a);!$(N~[!#6;!#1])]"),
    Chem.MolFromSmarts("[NX1]#[CX2]"),
    # Cl, Br, I on a carbon that carries no further halogen (as RDKit's rule for F)
    Chem.MolFromSmarts("[Cl,Br,I;$([Cl,Br,I]-[#6]);!$([Cl,Br,I]C[F,Cl,Br,I])]"),
]
PT = Chem.GetPeriodicTable()


def cutoffs(z_donor, z_acceptor):
    """(H...A, D...A) limits. Heavier halogens form longer H-bonds, so their limits are the sums of the van der
    Waals radii with the offsets that give exactly 2.5 A (H...O) and 3.5 A (O...O)."""
    if z_acceptor in (7, 8, 9):
        return H_A_MAX, D_A_MAX
    return (PT.GetRvdw(1) + PT.GetRvdw(z_acceptor) + H_A_MAX - PT.GetRvdw(1) - PT.GetRvdw(8),
            PT.GetRvdw(z_donor) + PT.GetRvdw(z_acceptor) + D_A_MAX - 2 * PT.GetRvdw(8))


# ---------------------------------------------------------------------------------------------------------------------
# Candidate sites and labels
# ---------------------------------------------------------------------------------------------------------------------

def feature_atoms(mol, family):
    n = FEATURES.GetNumMolFeatures(mol, includeOnly=family)
    ids = (FEATURES.GetMolFeature(mol, i, includeOnly=family).GetAtomIds() for i in range(n))
    return {a[0] for a in ids if len(a) == 1}


def candidate_pairs(mol):
    """Donor-acceptor pairs that could close an intra-HB ring, each with its hydrogens, ring size and limits."""
    if not any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
        mol = Chem.AddHs(mol, addCoords=True)
    acceptors = feature_atoms(mol, "Acceptor")
    for patt in EXTRA_ACCEPTORS:
        acceptors |= {m[0] for m in mol.GetSubstructMatches(patt)}
    topo = Chem.GetDistanceMatrix(mol)
    pairs, seen = [], set()
    for d in sorted(feature_atoms(mol, "Donor")):
        hs = tuple(n.GetIdx() for n in mol.GetAtomWithIdx(d).GetNeighbors() if n.GetAtomicNum() == 1)
        if not hs:
            continue
        for a in sorted(acceptors):
            n_bonds = int(topo[d, a])
            if a == d or mol.GetBondBetweenAtoms(d, a) or not TOPO_MIN <= n_bonds <= TOPO_MAX:
                continue
            if frozenset((d, a)) in seen:        # D and A both donor and acceptor: one site
                continue
            seen.add(frozenset((d, a)))
            h_a, d_a = cutoffs(mol.GetAtomWithIdx(d).GetAtomicNum(), mol.GetAtomWithIdx(a).GetAtomicNum())
            pairs.append({"donor": d, "acceptor": a, "hydrogens": hs, "ring_size": n_bonds + 1,
                          "h_a_max": h_a, "d_a_max": d_a})
    return pairs


def atom_labels(mol, smiles):
    """Symmetry class of every atom, from the SMILES of the molecule if it matches (bond orders ignored, as
    bond perception from 3D can assign them differently), otherwise from the molecule itself."""
    labels = {i: ("s", int(c)) for i, c in enumerate(Chem.CanonicalRankAtoms(mol, breakTies=False))}
    tmpl = Chem.MolFromSmiles(smiles) if smiles else None
    if tmpl is not None:
        params = Chem.AdjustQueryParameters.NoAdjustments()
        params.makeBondsGeneric = True
        match = mol.GetSubstructMatch(Chem.AdjustQueryProperties(tmpl, params))
        if match and len(match) == tmpl.GetNumAtoms():
            ranks = Chem.CanonicalRankAtoms(tmpl, breakTies=False)
            for t, m in enumerate(match):
                labels[m] = ("t", int(ranks[t]))
    return labels


def site_name(pair, labels):
    """Site = (donor class, acceptor class, ring size), written as text, e.g. "(('t', 3), ('t', 7), 6)"."""
    return repr((labels[pair["donor"]], labels[pair["acceptor"]], pair["ring_size"]))


def formed(conf, pair):
    """True if the pair forms an intra-HB in this conformer (with any of the donor's hydrogens)."""
    d, a = pair["donor"], pair["acceptor"]
    if conf.GetAtomPosition(d).Distance(conf.GetAtomPosition(a)) > pair["d_a_max"]:
        return False
    return any(conf.GetAtomPosition(h).Distance(conf.GetAtomPosition(a)) <= pair["h_a_max"]
               and rdMolTransforms.GetAngleDeg(conf, d, h, a) >= ANGLE_MIN for h in pair["hydrogens"])


# ---------------------------------------------------------------------------------------------------------------------
# Conformer ensembles
# ---------------------------------------------------------------------------------------------------------------------

def read_xyz(path):
    """[(elements, coordinates)] of a multi-structure xyz file."""
    lines, frames, i = Path(path).read_text().splitlines(), [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i])
        rows = [ln.split() for ln in lines[i + 2:i + 2 + n]]
        frames.append(([r[0] for r in rows], np.array([[float(x) for x in r[1:4]] for r in rows])))
        i += n + 2
    return frames


def read_cosmo(path):
    """(elements, coordinates in Angstrom) from the $coord_rad block of a COSMO file."""
    elems, coords, block = [], [], False
    for line in Path(path).read_text().splitlines():
        s = line.strip()
        if s.startswith("$coord_rad"):
            block = True
        elif block and s.startswith("$"):
            break
        elif block and not s.startswith("#") and len(line.split()) >= 5:
            t = line.split()
            coords.append([float(x) * BOHR for x in t[1:4]])
            elems.append(t[4].capitalize())
    return elems, np.array(coords)


def read_ensemble(path):
    path = Path(path)
    if path.is_dir():
        files = sorted(path.glob("COSMO_TZVPD_FINE/*.cosmo")) or sorted(path.glob("*.cosmo"))
        return [read_cosmo(f) for f in files]
    return read_xyz(path)


def build_molecule(frames, charge):
    """One RDKit molecule with all conformers. The bonds are perceived from the first conformer (all conformers
    share the atom order); if that fails with charged fragments (e.g. some nitro groups), without them."""
    def raw(elems, xyz):
        block = f"{len(elems)}\n\n" + "\n".join(f"{e} {x:.10f} {y:.10f} {z:.10f}" for e, (x, y, z) in zip(elems, xyz))
        return Chem.MolFromXYZBlock(block + "\n")

    mol = raw(*frames[0])
    try:
        rdDetermineBonds.DetermineBonds(mol, charge=charge)
    except (ValueError, RuntimeError):
        try:
            rdDetermineBonds.DetermineBonds(mol, charge=charge, allowChargedFragments=False)
        except (ValueError, RuntimeError):
            return None
    try:
        Chem.SanitizeMol(mol)
    except Exception:          # noqa: BLE001  (unusual valences from the bond perception)
        return None
    for elems, xyz in frames[1:]:
        mol.AddConformer(raw(elems, xyz).GetConformer(), assignId=True)
    return mol


def formed_sites(frames, smiles, kept=None):
    """Sites formed in at least one conformer: (all, among the `kept` frame indices); None if the molecule
    cannot be built. Frames with other elements than the first frame are skipped."""
    use = [i for i, (e, _) in enumerate(frames) if list(e) == list(frames[0][0])]
    ref = Chem.MolFromSmiles(smiles)
    mol = build_molecule([frames[i] for i in use], Chem.GetFormalCharge(ref) if ref else 0)
    if mol is None:
        return None
    pairs, labels = candidate_pairs(mol), atom_labels(mol, smiles)
    found, found_kept = set(), set()
    for j, conf in enumerate(mol.GetConformers()):
        for p in pairs:
            if formed(conf, p):
                found.add(site_name(p, labels))
                if kept is not None and use[j] in kept:
                    found_kept.add(site_name(p, labels))
    return sorted(found), (sorted(found_kept) if kept is not None else None)


def coverage(found, reference):
    return len(set(found) & set(reference)) / len(reference)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles")
    ap.add_argument("reference", help="output of reference_set.py")
    ap.add_argument("ensemble")
    ap.add_argument("--kept", help="comma-separated frame indices kept by the sigma clustering")
    a = ap.parse_args()
    reference = json.loads(Path(a.reference).read_text())["reference_set"]
    if not reference:
        raise SystemExit("the reference set is empty: no realizable intra-HB site, coverage undefined")
    kept = {int(k) for k in a.kept.split(",")} if a.kept else None
    result = formed_sites(read_ensemble(a.ensemble), a.smiles, kept)
    if result is None:
        raise SystemExit("bond perception failed for this ensemble")
    found, found_kept = result
    out = {"reference_set": reference, "formed": found, "coverage": coverage(found, reference)}
    if kept is not None:
        out |= {"formed_kept": found_kept, "coverage_kept": coverage(found_kept, reference)}
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
