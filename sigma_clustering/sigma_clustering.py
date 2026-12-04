"""Remove conformers with near-identical sigma profiles from a conformer ensemble.

This is the sigma-clustering step applied to the CRENSO and GNNImplicitSolvent ensembles
(Section 3.3 of the paper, SI Section B.5). Every conformer has a COSMO surface from an
ORCA r2SCAN-3c CPCM single point (see orca_single_points.py). From each surface we build a
sigma profile, compare all pairs of profiles and keep a conformer only if it is not too
similar to a conformer of lower energy that was already kept.

Usage:
    python sigma_clustering.py ensemble.xyz surfaces/ kept.xyz [--order xyz|orca] [--threshold 0.97]

ensemble.xyz    multi-structure xyz file; the first number on each comment line is the energy
surfaces/       one folder per conformer, CONF0, CONF1, ... (in the order of ensemble.xyz),
                each holding CONFk.cpcm and CONFk.out written by orca_single_points.py
--order         which energy sets the processing order: the one in ensemble.xyz (used for
                CRENSO, CENSO free energy) or the ORCA single-point energy (used for
                GNNImplicitSolvent, whose energies are only comparable within one solvent)
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np

BOHR = 0.529177210903          # Angstrom per bohr
AVERAGING_RADIUS = 0.5         # Angstrom, as in COSMO-RS
SIGMA_GRID = np.arange(-0.03, 0.03, 0.001)   # e/A^2; 60 points, -0.030 ... +0.029
THRESHOLD = 0.97


# ---------------------------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------------------------

def read_xyz(path):
    """Return the structures of a multi-structure xyz file as (comment, atom lines) pairs."""
    lines = Path(path).read_text().splitlines()
    frames, i = [], 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i])
        frames.append((lines[i + 1], lines[i + 2:i + 2 + n]))
        i += n + 2
    return frames


def first_number(text):
    """First number in a string, e.g. the energy on an xyz comment line."""
    m = re.search(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", text)
    return float(m.group()) if m else None


def read_orca_surface(path):
    """Segment positions (A), charges (e) and areas (A^2) from an ORCA .cpcm file.

    ORCA writes the surface in atomic units (bohr and bohr^2). Earlier versions of this code
    used those numbers as if they were Angstrom, which made sigma 3.57 times too small and
    removed too many conformers; this was corrected for the revised manuscript.
    """
    lines = Path(path).read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if "# SURFACE POINTS" in line)
    if "(A.U.)" not in lines[start]:
        raise ValueError(f"{path}: the surface section does not say it is in atomic units")
    rows = []
    for line in lines[start + 1:]:
        if line.strip().startswith(("#", "X")):
            continue
        if not line.strip():
            break
        rows.append([float(v) for v in line.split()[:6]])
    rows = np.array(rows)       # columns: x, y, z, area, potential, charge
    return rows[:, :3] * BOHR, rows[:, 5], rows[:, 3] * BOHR ** 2


def orca_energy(path):
    """Final single-point energy (hartree) from an ORCA output file."""
    return float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", Path(path).read_text())[-1])


# ---------------------------------------------------------------------------------------------
# Sigma profile and similarity
# ---------------------------------------------------------------------------------------------

def averaged_sigma(xyz, charges, areas, r_av=AVERAGING_RADIUS):
    """Screening charge density of every segment, averaged over its neighbours.

    The usual COSMO-RS average: each segment j contributes with weight
    w_j = r_j^2 r_av^2 / (r_j^2 + r_av^2) * exp(-d_ij^2 / (r_j^2 + r_av^2)), where r_j is the
    radius of a circle with the segment's area and d_ij the distance between segments i and j.
    """
    sigma = charges / areas
    r2 = areas / np.pi
    s2 = r2 + r_av ** 2
    d2 = ((xyz[:, None, :] - xyz[None, :, :]) ** 2).sum(-1)
    w = (r2 * r_av ** 2 / s2)[None, :] * np.exp(-d2 / s2[None, :])
    return (w * sigma[None, :]).sum(1) / w.sum(1)


def sigma_profile(sigma, areas, grid=SIGMA_GRID):
    """Area of the surface at each sigma value of the grid.

    The area of a segment is split between the two neighbouring grid points in proportion to
    how close sigma is to each of them. A few tiny segments where the atomic spheres meet can
    lie just outside the grid; they are counted at the nearest end point.
    """
    s = np.clip(sigma, grid[0], grid[-1])
    left = np.searchsorted(grid, s, side="right") - 1
    profile = np.zeros(len(grid))
    on_grid = s == grid[left]
    np.add.at(profile, left[on_grid], areas[on_grid])
    i = left[~on_grid]
    lo, hi, a, v = grid[i], grid[i + 1], areas[~on_grid], s[~on_grid]
    np.add.at(profile, i, a * (hi - v) / (hi - lo))
    np.add.at(profile, i + 1, a * (v - lo) / (hi - lo))
    return profile


def similarity(p, q):
    """1 for identical sigma profiles, 0 for profiles that do not overlap at all."""
    return 1 - np.abs(p - q).sum() / (p.sum() + q.sum())


def greedy_clustering(profiles, threshold=THRESHOLD):
    """Go through the conformers from low to high energy and keep a conformer unless it is at
    least `threshold` similar to one already kept. The lowest-energy conformer is always kept.

    `profiles` must be sorted by energy. Returns the indices of the kept conformers and, for
    every conformer, the index of the kept conformer it was assigned to.
    """
    kept, assigned = [], []
    for i, p in enumerate(profiles):
        match = next((k for k in kept if similarity(p, profiles[k]) >= threshold), None)
        if match is None:
            kept.append(i)
            match = i
        assigned.append(match)
    return kept, assigned


# ---------------------------------------------------------------------------------------------
# One ensemble
# ---------------------------------------------------------------------------------------------

def cluster_ensemble(xyz_file, surfaces, order="xyz", threshold=THRESHOLD):
    """Cluster one ensemble. Returns the kept structures (energy order) and a short report."""
    frames = read_xyz(xyz_file)
    surfaces = Path(surfaces)
    ids = [f"CONF{k}" for k in range(len(frames))]
    if order == "orca":
        energies = [orca_energy(surfaces / c / f"{c}.out") for c in ids]
    else:
        energies = [first_number(comment) for comment, _ in frames]
    by_energy = sorted(range(len(frames)), key=lambda k: energies[k])    # stable for equal energies

    profiles = []
    for k in by_energy:
        xyz, charges, areas = read_orca_surface(surfaces / ids[k] / f"{ids[k]}.cpcm")
        profiles.append(sigma_profile(averaged_sigma(xyz, charges, areas), areas))
    kept, assigned = greedy_clustering(profiles, threshold)

    kept_frames = [(f"{energies[by_energy[i]]:.10f}  {ids[by_energy[i]]}", frames[by_energy[i]][1])
                   for i in kept]
    report = {"n_in": len(frames), "n_kept": len(kept), "threshold": threshold, "order": order,
              "kept": [ids[by_energy[i]] for i in kept],
              "assigned_to": {ids[by_energy[i]]: ids[by_energy[a]] for i, a in enumerate(assigned)}}
    return kept_frames, report


def write_xyz(path, frames):
    with open(path, "w") as f:
        for comment, atoms in frames:
            f.write(f"{len(atoms)}\n{comment}\n" + "\n".join(atoms) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ensemble")
    ap.add_argument("surfaces")
    ap.add_argument("output")
    ap.add_argument("--order", choices=["xyz", "orca"], default="xyz")
    ap.add_argument("--threshold", type=float, default=THRESHOLD)
    a = ap.parse_args()
    frames, report = cluster_ensemble(a.ensemble, a.surfaces, a.order, a.threshold)
    write_xyz(a.output, frames)
    Path(a.output).with_suffix(".json").write_text(json.dumps(report, indent=1))
    print(f"{report['n_in']} conformers -> {report['n_kept']} kept")


if __name__ == "__main__":
    main()
