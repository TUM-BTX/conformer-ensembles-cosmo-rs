"""Reference set R of a molecule: the intra-HB sites that can form at low energy (SI Section H of the paper).

For every candidate site (ihb_sites.candidate_pairs) a structure with the intra-HB is searched:
  1. conformers from two ETKDGv3 searches (150 each), optimised with MMFF94; the 15 lowest are optimised with
     GFN2-xTB and the lowest energy is the reference E_ref
  2. for each site and donor hydrogen, the 40 lowest MMFF94 conformers are pulled closed with a restraint on
     H...A (1.5-2.0 A, 120 kcal/mol/A^2, 400 steps) and relaxed without it (1000 steps); the structure with the
     shortest D...A is kept
  3. if D...A <= max(4.0 A, the site's D...A limit), that structure is optimised with GFN2-xTB with H...A
     constrained to 1.85 A, then without the constraint (from the MMFF94 structure if the constrained run fails)
  4. the site is accepted if the intra-HB is still there; its penalty is dE = E - E_glob, E_glob = lowest of
     E_ref and all accepted structures. Symmetry-equivalent sites keep their lowest penalty.
R = sites with dE <= 10 kcal/mol. All xTB runs are in the gas phase (--opt crude, formal charge of the molecule).

Usage:
    python reference_set.py SMILES OUTPUT.json [--xtb /path/to/xtb]

We used xtb 6.7.1 and RDKit 2025.03.3 with 4 threads per molecule; a molecule takes minutes to hours.
"""

import argparse
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from ihb_sites import atom_labels, candidate_pairs, formed, site_name

HARTREE = 627.5094740631          # kcal/mol
N_CONF, SEEDS = 150, (0xABCD, 0x1234)
N_REF, N_STARTS = 15, 40
REACH = 4.0                       # Angstrom
MAX_PENALTY = 10.0                # kcal/mol


def xtb_opt(xtb, elems, xyz, charge, constrain=None):
    """GFN2-xTB gas-phase optimisation: (energy in hartree, coordinates) or (None, None) if it fails.
    constrain = (atom i, atom j, distance) fixes that distance (force constant 0.5)."""
    d = tempfile.mkdtemp(prefix="xtb_")
    try:
        Path(d, "mol.xyz").write_text(f"{len(elems)}\n\n" + "".join(
            f"{e} {x:.6f} {y:.6f} {z:.6f}\n" for e, (x, y, z) in zip(elems, xyz)))
        cmd = [xtb, "mol.xyz", "--opt", "crude", "--chrg", str(charge), "--gfn", "2"]
        if constrain:
            i, j, dist = constrain
            Path(d, "c.inp").write_text(f"$constrain\n  force constant=0.5\n  distance: {i + 1}, {j + 1}, {dist:.2f}\n$end\n")
            cmd += ["--input", "c.inp"]
        env = dict(os.environ, OMP_NUM_THREADS="4", MKL_NUM_THREADS="4")
        subprocess.run(cmd, cwd=d, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=240)
        out = Path(d, "xtbopt.xyz")
        if not out.exists():
            return None, None
        lines = out.read_text().splitlines()
        words = lines[1].split()                        # " energy: -12.345 gnorm: ..."
        energy = float(words[words.index("energy:") + 1]) if "energy:" in words else None
        n = int(lines[0])
        return energy, np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2:2 + n]])
    except (subprocess.TimeoutExpired, OSError, ValueError, IndexError):
        return None, None
    finally:
        shutil.rmtree(d, ignore_errors=True)


def with_coords(mol, xyz):
    m = Chem.Mol(mol)
    conf = m.GetConformer()
    for i, (x, y, z) in enumerate(xyz):
        conf.SetAtomPosition(i, (float(x), float(y), float(z)))
    return m


def reference_set(smiles, xtb):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    elems, charge = [a.GetSymbol() for a in mol.GetAtoms()], Chem.GetFormalCharge(mol)

    # 1. conformers and the GFN2-xTB reference energy
    params = AllChem.ETKDGv3()
    params.numThreads = 0
    cids = []
    for k, seed in enumerate(SEEDS):
        params.randomSeed, params.clearConfs = seed, k == 0
        cids += list(AllChem.EmbedMultipleConfs(mol, numConfs=N_CONF, params=params))
    if not cids:                                        # rare: start from random coordinates
        params.useRandomCoords, params.clearConfs = True, True
        cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=N_CONF, params=params))
    props = AllChem.MMFFGetMoleculeProperties(mol)
    if not cids or props is None:
        return None
    mmff = [e for _, e in AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=2000)]
    order = sorted(range(len(cids)), key=lambda i: mmff[i])
    e_ref = min((e for e, _ in (xtb_opt(xtb, elems, mol.GetConformer(cids[i]).GetPositions(), charge)
                                for i in order[:N_REF]) if e is not None), default=None)
    if e_ref is None:
        return None

    labels = atom_labels(mol, smiles)
    sites = []
    for p in candidate_pairs(mol):
        d, a = p["donor"], p["acceptor"]
        # 2. MMFF94 pull and release from the lowest conformers; keep the shortest D...A
        best = (np.inf, None, None)
        for i in order[:N_STARTS]:
            for h in p["hydrogens"]:
                work = Chem.Mol(mol)
                try:
                    ff = AllChem.MMFFGetMoleculeForceField(work, props, confId=cids[i])
                    ff.MMFFAddDistanceConstraint(h, a, False, 1.5, 2.0, 120.0)
                    ff.Minimize(maxIts=400)
                    AllChem.MMFFGetMoleculeForceField(work, props, confId=cids[i]).Minimize(maxIts=1000)
                except Exception:       # noqa: BLE001  (force field setup can fail for odd structures)
                    continue
                conf = work.GetConformer(cids[i])
                da = conf.GetAtomPosition(d).Distance(conf.GetAtomPosition(a))
                if da < best[0]:
                    best = (da, conf.GetPositions(), h)
        # 3. constrained and free GFN2-xTB optimisation; 4. is the intra-HB still there?
        energy = None
        if best[1] is not None and best[0] <= max(REACH, p["d_a_max"]):
            _, xyz_c = xtb_opt(xtb, elems, best[1], charge, constrain=(best[2], a, 1.85))
            e, xyz = xtb_opt(xtb, elems, xyz_c if xyz_c is not None else best[1], charge)
            if e is not None and formed(with_coords(mol, xyz).GetConformer(), p):
                energy = e
        sites.append((site_name(p, labels), energy))

    e_glob = min([e_ref] + [e for _, e in sites if e is not None])
    penalties = {}
    for s, e in sites:                                  # symmetry-equivalent sites: lowest penalty
        pen = (e - e_glob) * HARTREE if e is not None else None
        if pen is not None and (penalties.get(s) is None or pen < penalties[s]):
            penalties[s] = pen
        else:
            penalties.setdefault(s, None)
    return {"smiles": smiles, "site_penalties": penalties, "e_ref_hartree": e_ref, "e_glob_hartree": e_glob,
            "reference_set": sorted(s for s, v in penalties.items() if v is not None and v <= MAX_PENALTY)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("smiles")
    ap.add_argument("output")
    ap.add_argument("--xtb", default=shutil.which("xtb"))
    a = ap.parse_args()
    result = reference_set(a.smiles, a.xtb)
    if result is None:
        raise SystemExit("no conformers or no xTB reference energy for this molecule")
    Path(a.output).write_text(json.dumps(result, indent=1))
    print(f"{len(result['site_penalties'])} candidate sites, {len(result['reference_set'])} in R")


if __name__ == "__main__":
    main()
