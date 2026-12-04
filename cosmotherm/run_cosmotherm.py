"""COSMOtherm calculations of the benchmark systems with the CE or the LEC of each method.

For every system of a data set (one JSON file per system, see ../molecule_sets and the data
on Zenodo) this script writes a COSMOtherm input, runs COSMOtherm and reads the result:

    dGsolvation   Gibbs free energy of solvation of the solute, kcal/mol (henry ... GSOLV)
    logK          partition coefficient of the solute between two liquid phases (LogP)
    LLE_NIST      partition coefficient K_i = x_i(phase 1) / x_i(phase 2) = gamma_i(phase 2) /
                  gamma_i(phase 1) of every component, with the activity coefficients at the
                  measured phase compositions (Gamma in both phases)

Usage:
    python run_cosmotherm.py DATASET_DIR COSMO_TREE OUTPUT_DIR --mode CE|LEC \\
        --cosmotherm /path/to/cosmotherm --ctd /path/to/BP_TZVPD_FINE_25.ctd \\
        --license /path/to/licensefiles [--vq volume_quotients.json] [--workers 8]

COSMO_TREE holds one folder per molecule, named <key>_<name> (e.g. C2H6O_001_ethanol; water
is just H2O), with the conformers in COSMO_TZVPD_FINE/*.cosmo and their gas-phase energies in
energy_TZVPD_FINE/*.energy (same base name), as written by COSMOconf. Further tautomers of a
molecule are in folders <key>_<name>_tautomer_<n>.

    CE    all conformers of the molecule and of its tautomers form one COSMOtherm compound
    LEC   only the conformer with the lowest COSMO energy ("Total energy" in the .cosmo
          file) of the molecule itself, without tautomers

We used COSMOtherm 2025 with the BP_TZVPD_FINE_25 parametrization. Writes OUTPUT_DIR/work/
(inputs and COSMOtherm output) and OUTPUT_DIR/results.json (one record per system).
"""

import argparse
import json
import math
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

PARAMETRIZATION = "TZVPD_FINE"
LONG_NAME = 130     # COSMOtherm truncates longer .cosmo file names; such files are linked under a short name


# ---------------------------------------------------------------------------------------------
# Systems
# ---------------------------------------------------------------------------------------------

def as_rows(v):
    """A composition is stored as one list or as one list per temperature."""
    return [v] if v and not isinstance(v[0], list) else (v or [])


def read_system(path):
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    T = d.get("T", [298.15])
    s = {"sysname": d.get("sysname", Path(path).stem), "systype": d["systype"], "keys": d["cmpDBkeys"],
         "names": d.get("cmpnames", d["cmpDBkeys"]), "T": T if isinstance(T, list) else [T]}
    if s["systype"] == "dGsolvation":
        s["exp"], s["x"] = d.get("G_transf", []), as_rows(d.get("x_1", []))
    elif s["systype"] == "logK":
        s["exp"], s["x_org"], s["x_aq"] = d.get("logK", []), as_rows(d.get("x", [])), as_rows(d.get("x_ref", []))
    elif s["systype"] == "LLE_NIST":
        s["x1"], s["x2"] = as_rows(d.get("x_1", [])), as_rows(d.get("x_2", []))
    else:
        raise ValueError(f"{path}: unknown systype {s['systype']}")
    if isinstance(s.get("exp"), (int, float)):
        s["exp"] = [s["exp"]]
    return s


# ---------------------------------------------------------------------------------------------
# COSMO files of a molecule
# ---------------------------------------------------------------------------------------------

def molecule_key(folder_name):
    """C2H6O_001_ethanol -> C2H6O_001; H2O -> H2O."""
    p = folder_name.split("_")
    return f"{p[0]}_{p[1]}" if len(p) >= 2 and p[1].isdigit() else p[0]


class CosmoTree:
    """The molecule folders of one method and their tautomer folders."""

    def __init__(self, root):
        self.root = Path(root)
        self.folder, self.tautomers = {}, {}
        folders = sorted(p.name for p in self.root.iterdir() if p.is_dir())
        bases = [f for f in folders if "_tautomer_" not in f]
        for f in bases:
            self.folder[molecule_key(f)] = f
        # a tautomer folder belongs to the molecule with the same formula and name
        by_name = {(f.split("_")[0], "_".join(f.split("_")[2:])): molecule_key(f) for f in bases}
        for f in folders:
            if "_tautomer_" in f:
                base = f[:f.find("_tautomer_")].split("_")
                key = by_name.get((base[0], "_".join(base[2:])))
                if key:
                    self.tautomers.setdefault(key, []).append(f)

    def conformers(self, folder):
        return sorted((self.root / folder / f"COSMO_{PARAMETRIZATION}").glob("*.cosmo"))

    def files(self, key, mode):
        """The .cosmo files that represent molecule `key` in the CE or the LEC."""
        if key not in self.folder:
            raise FileNotFoundError(f"no folder for {key} in {self.root}")
        files = self.conformers(self.folder[key])
        if not files:
            raise FileNotFoundError(f"no COSMO files for {key}")
        if mode == "LEC":
            return [min(files, key=cosmo_energy)]       # file order decides ties
        for t in self.tautomers.get(key, []):
            files += self.conformers(t)
        return files


def cosmo_energy(path):
    with open(path, errors="replace") as f:
        for line in f:
            if "Total energy [a.u.]" in line:
                return float(re.search(r"-?\d+\.\d+", line).group())
    raise ValueError(f"{path}: no total energy")


# ---------------------------------------------------------------------------------------------
# COSMOtherm input
# ---------------------------------------------------------------------------------------------

def compound_lines(key, files, links):
    """Input lines of one compound. Several files form one compound (Comp = "..." [ ... ]), whose
    conformers COSMOtherm weights by their free energies. Each conformer gets its gas-phase
    energy from the .energy file of the same name, if there is one. Files with very long names
    are linked into the work folder under a short name; `links` collects them."""
    lines, n_links = [], 0
    for f in files:
        energy = f.parent.parent / f"energy_{PARAMETRIZATION}" / f"{f.stem}.energy"
        name, folder = f.name, str(f.parent)
        ef = f"../energy_{PARAMETRIZATION}/{energy.name}" if energy.exists() else None
        if len(f.name) > LONG_NAME:
            name, folder = f"{key}_c{n_links:03d}.cosmo", "."
            links.append((name, f))
            if ef:
                ef = f"{key}_c{n_links:03d}.energy"
                links.append((ef, energy))
            n_links += 1
        lines.append(f'f = "{name}" fdir="{folder}"' + (f' ef="{ef}"' if ef else ""))
    if len(lines) > 1:
        comp = lines[0].split('"')[1][:-len(".cosmo")].rsplit("_c", 1)[0]
        lines[0] += f' Comp = "{comp}" ['
        lines[-1] += " ]"
    lines[0] += " VPfile"
    return lines


def calculation_lines(s, vq):
    lines = []
    for i, T in enumerate(s["T"]):
        if s["systype"] == "dGsolvation":
            # solute at infinite dilution in the solvent (or the solvent mixture of the data set)
            x = s["x"][i] if i < len(s["x"]) else [0.0] * (len(s["keys"]) - 1) + [1.0]
            lines.append(f"henry xh={{ {' '.join(f'{c:.8e}' for c in x)} }} tk={T} GSOLV")
        elif s["systype"] == "logK":
            # xl1 = aqueous phase, xl2 = organic phase; vq = molar volume ratio of the two phases
            # where it was measured, otherwise estimated by COSMOtherm
            xl1 = s["x_aq"][i] if i < len(s["x_aq"]) else [0.0] * (len(s["keys"]) - 1) + [1.0]
            xl2 = s["x_org"][i] if i < len(s["x_org"]) else [0.0, 1.0] + [0.0] * (len(s["keys"]) - 2)
            line = (f"LogP xl1={{ {' '.join(f'{c:.6g}' for c in xl1)} }} "
                    f"xl2={{ {' '.join(f'{c:.6g}' for c in xl2)} }} tc={T - 273.15:.1f}")
            lines.append(line + (f" vq={vq:.4f}" if vq is not None else "")
                         + " # Automatic Partition Coefficient Calculation")
        else:
            for phase in ("x1", "x2"):
                if i < len(s[phase]):
                    lines.append(f"Gamma xg={{ {' '.join(f'{c:.8e}' for c in s[phase][i])} }} tk={T} "
                                 f"# LLE Phase {phase[1]} T={T}")
    return lines


def volume_quotient(s, quotients):
    """Measured vq of the solvent pair of a log K system (solute, solvent 1, solvent 2), if any."""
    if s["systype"] != "logK" or len(s["keys"]) < 3:
        return None
    pair = {s["keys"][1], s["keys"][2]}
    return next((q["vq"] for q in quotients.values() if set(q["components"]) == pair), None)


def write_input(s, tree, mode, workdir, ctd, license_dir, quotients):
    links, lines = [], [f'ctd = {Path(ctd).name} cdir = "{Path(ctd).parent}" ldir = "{license_dir}"',
                        "notempty wtln"]
    for key in s["keys"]:
        lines += compound_lines(key, tree.files(key, mode), links)
    lines += calculation_lines(s, volume_quotient(s, quotients))
    name = re.sub(r"[/\\, ()'\";&|$]", "_", s["sysname"])
    inp = Path(workdir) / f"{name}.inp"
    inp.write_text("\n".join(lines))
    for alias, target in links:
        (Path(workdir) / alias).unlink(missing_ok=True)
        (Path(workdir) / alias).symlink_to(target)
    return inp


# ---------------------------------------------------------------------------------------------
# COSMOtherm output (.tab file)
# ---------------------------------------------------------------------------------------------

def read_gsolv(lines, n):
    """Gsolv of the solute (first compound) of each calculation, kcal/mol."""
    out = []
    for i, line in enumerate(lines[:-1]):
        head = line.split()
        if head[:2] == ["Nr", "Compound"] and "Gsolv" in head:
            out.append(float(lines[i + 1].split()[head.index("Gsolv")]))
    return out[:n]


def read_logp(lines, n):
    """log10 of the partition coefficient of the solute (compound 1) of each calculation."""
    out = []
    for i, line in enumerate(lines):
        if "log10(P)" in line or "logP" in line.replace(" ", ""):
            row = next((r.split() for r in lines[i + 1:] if r.split()[:1] == ["1"] and len(r.split()) >= 3), None)
            if row:
                out.append(float(row[-1]))
    return out[:n]


def read_lngamma(lines, n_comp):
    """ln(gamma) of every compound, one list per Gamma calculation."""
    blocks = []
    for i, line in enumerate(lines):
        if re.match(r"Nr\s+Compound\s+ln\(gamma\)", line.strip()):
            block = []
            for row in lines[i + 1:]:
                p = row.split()
                if not p or p[0] == "Nr" or row.strip().startswith("=") or len(block) == n_comp:
                    break
                block.append(float(p[-1]))
            if block:
                blocks.append(block)
    return blocks


def read_result(s, tab):
    """Calculated values of a system and the experimental values they are compared with."""
    lines = Path(tab).read_text().splitlines()
    if s["systype"] == "dGsolvation":
        return read_gsolv(lines, len(s["T"])), s["exp"]
    if s["systype"] == "logK":
        return read_logp(lines, len(s["T"])), s["exp"]
    # LLE: K_i = gamma_i(phase 2) / gamma_i(phase 1) at the measured compositions, compared with
    # the measured x_i(phase 1) / x_i(phase 2); compounds absent from phase 2 are skipped
    g = read_lngamma(lines, len(s["keys"]))
    calc, exp = [], []
    for i in range(min(len(s["T"]), len(g) // 2)):
        for c, (x1, x2) in enumerate(zip(s["x1"][i], s["x2"][i])):
            if x2 > 1e-15:
                calc.append(math.exp(g[2 * i + 1][c] - g[2 * i][c]))
                exp.append(x1 / x2)
    return calc, exp


# ---------------------------------------------------------------------------------------------
# Running
# ---------------------------------------------------------------------------------------------

def run_system(path, a, tree, quotients, workdir):
    s = read_system(path)
    rec = {"sysname": s["sysname"], "systype": s["systype"], "cmpDBkeys": s["keys"], "cmpnames": s["names"],
           "temperatures": s["T"], "experimental": s.get("exp", []), "calculated": [], "success": False}
    try:
        inp = write_input(s, tree, a.mode, workdir, a.ctd, a.license, quotients)
        subprocess.run([a.cosmotherm, inp.name], cwd=workdir, capture_output=True, timeout=600, check=True)
        rec["calculated"], rec["experimental"] = read_result(s, inp.with_suffix(".tab"))
        rec["success"] = 0 < len(rec["calculated"]) == len(rec["experimental"])
    except (OSError, ValueError, subprocess.SubprocessError) as e:
        rec["error"] = f"{type(e).__name__}: {e}"
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("datasets", help="folder with one JSON file per system")
    ap.add_argument("tree", help="COSMO files of one method")
    ap.add_argument("output")
    ap.add_argument("--mode", choices=["CE", "LEC"], required=True)
    ap.add_argument("--cosmotherm", required=True, help="COSMOtherm executable")
    ap.add_argument("--ctd", required=True, help="parametrization file, e.g. .../CTDATA-FILES/BP_TZVPD_FINE_25.ctd")
    ap.add_argument("--license", required=True, help="COSMOtherm licence folder")
    ap.add_argument("--vq", help="measured volume quotients of the log K solvent pairs (volume_quotients.json)")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()

    tree = CosmoTree(a.tree)
    quotients = json.loads(Path(a.vq).read_text()) if a.vq else {}
    workdir = Path(a.output) / "work"
    workdir.mkdir(parents=True, exist_ok=True)
    # the data set folders also hold a few reference files without a system type
    systems = [p for p in sorted(Path(a.datasets).glob("*.json")) if "systype" in json.loads(p.read_text(encoding="utf-8"))]
    # COSMOtherm runs as a separate process, so threads are enough to run several at once
    with ThreadPoolExecutor(a.workers) as pool:
        records = list(pool.map(lambda p: run_system(p, a, tree, quotients, workdir), systems))
    (Path(a.output) / "results.json").write_text(json.dumps(records, indent=1))
    n_ok = sum(r["success"] for r in records)
    print(f"{n_ok}/{len(records)} systems computed")


if __name__ == "__main__":
    main()
