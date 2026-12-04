"""ORCA r2SCAN-3c CPCM single points that give the COSMO surfaces for the sigma clustering.

One calculation per conformer, in a conductor (CPCM without a solvent, i.e. epsilon = infinity)
and with the COSMO-RS atomic radii, so that the surfaces resemble the ones COSMO-RS uses.

Usage:
    python orca_single_points.py ensemble.xyz surfaces/ [--orca /path/to/orca] [--nprocs 4]

Writes surfaces/CONFk/CONFk.inp for every structure k of ensemble.xyz and runs ORCA in that
folder (skip the run with --inputs-only). ORCA leaves CONFk.cpcm (the surface) and CONFk.out
(with the energy), which is what sigma_clustering.py reads. We used ORCA 6.1.0.
"""

import argparse
import os
import shutil
import subprocess
from pathlib import Path

from sigma_clustering import read_xyz

# COSMO-RS radii (Angstrom) by atomic number
RADII = {1: 1.3, 2: 1.601, 5: 2.048, 6: 2.0, 7: 1.83, 8: 1.72, 9: 1.72, 10: 1.771, 13: 2.152,
         14: 2.2, 15: 2.106, 16: 2.16, 17: 2.05, 18: 2.184, 22: 2.261, 26: 2.195, 27: 2.153,
         31: 2.172, 32: 2.7, 33: 2.148, 34: 2.2, 35: 2.16, 36: 2.354, 49: 2.245, 50: 2.55,
         51: 2.402, 53: 2.32, 54: 2.524, 80: 1.978, 82: 2.36, 86: 2.573}


def orca_input(atoms, nprocs=4, maxcore=4000, charge=0, multiplicity=1):
    """Text of the ORCA input for one structure (atom lines 'El x y z' in Angstrom)."""
    lines = ["! r2SCAN-3c TightSCF CPCM", "", f"%pal nprocs {nprocs} end", f"%maxcore {maxcore}", "",
             "%cpcm"]
    lines += [f"    radius[{z}] {r}" for z, r in RADII.items()]
    lines += ["    cut_area 0.01", "end", "", f"* xyz {charge} {multiplicity}"]
    for line in atoms:
        el, x, y, z = line.split()[:4]
        lines.append(f"{el:>2s} {float(x):15.10f} {float(y):15.10f} {float(z):15.10f}")
    return "\n".join(lines + ["*", ""])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ensemble")
    ap.add_argument("surfaces")
    ap.add_argument("--orca", default=shutil.which("orca"), help="full path of the ORCA executable")
    ap.add_argument("--nprocs", type=int, default=4)
    ap.add_argument("--maxcore", type=int, default=4000, help="memory per core in MB")
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--inputs-only", action="store_true")
    a = ap.parse_args()

    for k, (_, atoms) in enumerate(read_xyz(a.ensemble)):
        name = f"CONF{k}"
        folder = Path(a.surfaces) / name
        folder.mkdir(parents=True, exist_ok=True)
        (folder / f"{name}.inp").write_text(orca_input(atoms, a.nprocs, a.maxcore, a.charge))
        if a.inputs_only:
            continue
        # ORCA has to be called with its full path for parallel runs
        with open(folder / f"{name}.out", "w") as out:
            subprocess.run([a.orca, f"{name}.inp"], cwd=folder, stdout=out, stderr=subprocess.STDOUT, check=True)
        for ext in (".gbw", ".densities", ".densitiesinfo"):      # large and not needed afterwards
            if (folder / f"{name}{ext}").exists():
                os.remove(folder / f"{name}{ext}")


if __name__ == "__main__":
    main()
