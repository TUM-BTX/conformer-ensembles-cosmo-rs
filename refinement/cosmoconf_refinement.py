"""COSMOconf input for the DFT refinement of a CRENSO or GNNImplicitSolvent ensemble.

The sigma-clustered ensembles of CRENSO and GNNImplicitSolvent are refined with the same
BP86 COSMO and gas-phase steps that COSMOconf uses for its own ensembles (paper Section 3.3,
SI Sections B.2 and B.5). The steps are those of the job template BP-TZVPD-FINE-COSMO+GAS_18
of COSMOconf 25.0.0 without its conformer generation (template steps 10-40) and without the
reduction to at most 150 conformers (step 70).

Usage:
    python cosmoconf_refinement.py ensemble.xyz workdir/ --name NAME
    python cosmoconf_refinement.py ensemble.xyz workdir/ --name NAME --geocheck --cosmoconf /path/to/COSMOconf

ensemble.xyz    the kept conformers of sigma_clustering.py (the first number on each comment
                line is the energy; COSMOconf sorts by it in its first step)
--geocheck      GNNImplicitSolvent only: remove geometric duplicates with COSMOconf's
                cluster_geocheck before the ORCA single points, and write the survivors to
                workdir/geocheck_kept.xyz. Run this step before sigma_clustering.py.

Writes workdir/input_set.xml and workdir/job.xml. The job is then run in workdir with
COSMOconf 25.0.0 and TURBOMOLE:
    perl /path/to/COSMOconf/cosmoconf_job_wrap.pl job.xml
"""

import argparse
import re
import subprocess
from pathlib import Path


def read_xyz(path):
    """Return the structures of a multi-structure xyz file as (comment, atom lines) pairs."""
    lines = Path(path).read_text().splitlines()
    frames, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        frames.append((lines[i + 1], lines[i + 2:i + 2 + n]))
        i += n + 2
    return frames


def first_number(text):
    m = re.search(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", text)
    return float(m.group()) if m else 0.0


# ---------------------------------------------------------------------------------------------
# The refinement steps
# ---------------------------------------------------------------------------------------------

def step(method, info, params=None, out=None, extractable="no", directory=None):
    """One COSMOconf step. `out` names the molecule set the step saves for later steps."""
    s = {"method": method, "info": info, "params": params or {}}
    if out:
        s["out"] = {"file": out, "extractable": extractable, "directory": directory}
    return s


GAS_ENERGY = {"add_gas_phase_energy": "on"}

STEPS = [
    step("SORT_BY_E", "sort w.r.t. energy"),
    step("BP-TZVP-COSMO", "BP/TZVP COSMO optimization", GAS_ENERGY),
    step("SORT_BY_E", "sort w.r.t. energy"),
    step("CLUSTER_GEOCHECK", "clustering (geometry)", out="TZVP-COSMO_OPT_RESULTS.xml"),
    step("BP-TZVPD-FINE-COSMO-SP", "BP-TZVPD-FINE COSMO single point", GAS_ENERGY,
         out="FINE-COSMO_SP_RESULTS.xml"),
    step("CONF_SELECT", "conformer selection (COSMO FINE)",
         {"dg_threshold": "0.2", "def_file": "confselect18.def", "def_path": "CONFSELECT/FINE"},
         out="FINE_COSMO_SELECTION.xml"),
    step("SWITCH_INPUT_SET", "switch set", {"file": "TZVP-COSMO_OPT_RESULTS.xml"}),
    step("CONF_SELECT", "conformer selection (COSMO TZVP)",
         {"dg_threshold": "0.2", "def_file": "confselect18.def", "def_path": "CONFSELECT/TZVP",
          "frozen_set": "FINE_COSMO_SELECTION.xml"}),
    step("COPY_COSMO_FILE", "copy TZVP COSMO files", {"path": "COSMO_TZVP", "global_name": ""},
         out="BP-TZVP-COSMO.xml", extractable="separate", directory="BP-TZVP"),
    # gas phase: the selected COSMO conformers are optimised in the gas phase
    step("BP-TZVP-GAS", "BP/TZVP GAS optimization"),
    step("MAP_GAS_COSMO", "energy to cosmo mapping", {"cosmo_set": "BP-TZVP-COSMO.xml"}),
    step("SORT_BY_E", "sort w.r.t. energy"),
    step("PRINT_CONF_INFO", "BP-TZVP gas phase conformer(s):"),
    step("WRITE_ENERGY_FILE", "write BP-TZVP energy files",
         {"path": "energy_TZVP", "add_comment": "METHOD=b-p;BASIS=def-TZVP;", "global_name": ""},
         out="BP-TZVP-GAS.xml", extractable="separate", directory="BP-TZVP"),
    step("BP-TZVPD-GAS-SP", "BP-TZVPD-FINE single point"),
    step("SORT_BY_E", "sort w.r.t. energy"),
    step("PRINT_CONF_INFO", "BP-TZVPD-FINE gas phase conformer(s):"),
    step("WRITE_ENERGY_FILE", "write FINE level energy files",
         {"path": "energy_TZVPD_FINE", "add_comment": "METHOD=b-p;BASIS=def2-TZVPD;", "global_name": ""},
         out="BP-TZVPD-GAS.xml", extractable="separate", directory="BP-TZVPD-FINE"),
    # FINE-level COSMO files of the same conformers as at the TZVP level
    step("SWITCH_INPUT_SET", "switch set to full FINE level COSMO set", {"file": "FINE-COSMO_SP_RESULTS.xml"}),
    step("CREATE_SELECTION", "create FINE level cosmo set from TZVP template",
         {"do_not_complain": "0", "template_file": "BP-TZVP-COSMO.xml"}),
    step("COPY_COSMO_FILE", "copy FINE COSMO files", {"path": "COSMO_TZVPD_FINE", "global_name": ""},
         out="BP-TZVPD-FINE-COSMO.xml", extractable="separate", directory="BP-TZVPD-FINE"),
    step("SORT_BY_E", "sort w.r.t. energy"),
    step("PRINT_CONF_INFO", "FINE level COSMO conformer(s):"),
]

# TURBOMOLE cannot build internal coordinates for a single atom (noble gases), so single atoms
# are optimised in Cartesian coordinates. COSMOconf ships these methods as .def files but does
# not list them in Methods.xml; see register_cart_methods() below.
CART = {"BP-TZVP-COSMO": "BP-TZVP-COSMO-CART", "BP-TZVP-GAS": "BP-TZVP-GAS-CART"}


# ---------------------------------------------------------------------------------------------
# COSMOconf xml files
# ---------------------------------------------------------------------------------------------

def molecule_set_xml(name, frames, charge=0, info=None, names=None):
    """A COSMOconf molecule set with one entry per conformer, named NAME_c000, NAME_c001, ...
    unless `names` are given. COSMOconf uses <info> as the base name of the files it writes.
    """
    names = names or [f"{name}_c{k:03d}" for k in range(len(frames))]
    x = ['<?xml version="1.0" encoding="ISO-8859-1"?>', "<molecule_set>", f"   <info>{info or name}</info>",
         f"   <number_of_molecules>{len(frames)}</number_of_molecules>", "   <level>input</level>"]
    for conf, (comment, atoms) in zip(names, frames):
        x += [f'   <molecule name="{conf}">', f"      <number_of_atoms>{len(atoms)}</number_of_atoms>",
              f"      <charge>{charge}</charge>", f"      <energy>{first_number(comment)}</energy>",
              "      <error>", "         <number>0</number>", "         <message></message>", "      </error>"]
        for line in atoms:
            el, *xyz = line.split()[:4]
            x.append(f"      <atom>{el.lower()} {' '.join(xyz)}</atom>")
        x.append("   </molecule>")
    return "\n".join(x + ["</molecule_set>"]) + "\n"


def job_xml(steps, info, set_in, set_out):
    """A COSMOconf job that runs `steps` on the molecule set `set_in`. Steps are numbered 10, 20, ..."""
    x = ['<?xml version="1.0" encoding="ISO-8859-1"?>', "<job>", "   <error>", "      <number>0</number>",
         "      <message>0</message>", "   </error>", f"   <info>{info}</info>", "   <clean_up>1</clean_up>",
         f"   <molecule_set_in>{set_in}</molecule_set_in>",
         f'   <molecule_set_out extractable="join">{set_out}</molecule_set_out>', "   <job_schedule>"]
    for number, s in enumerate(steps, start=1):
        x += ["      <step>", f"         <number>{10 * number}</number>", f"         <info>{s['info']}</info>",
              f"         <method>{s['method']}</method>"]
        x += [f"         <{k}>{v}</{k}>" for k, v in s["params"].items()]
        if "out" in s:
            o = s["out"]
            attrs = f' extractable="{o["extractable"]}"' + (f' directory="{o["directory"]}"' if o["directory"] else "")
            x.append(f"         <molecule_set_out{attrs}>{o['file']}</molecule_set_out>")
        x += ["         <status>waiting</status>", "         <error>", "            <number>0</number>",
              "            <message></message>", "         </error>", "      </step>"]
    return "\n".join(x + ["   </job_schedule>", "</job>"]) + "\n"


def for_single_atoms(steps, frames):
    """Cartesian optimisation methods if the molecule is a single atom."""
    if len(frames[0][1]) > 1:
        return steps
    return [dict(s, method=CART.get(s["method"], s["method"])) for s in steps]


def write_job(ensemble, workdir, name, charge=0):
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    frames = read_xyz(ensemble)
    (workdir / "input_set.xml").write_text(molecule_set_xml(name, frames, charge))
    (workdir / "job.xml").write_text(job_xml(for_single_atoms(STEPS, frames),
                                             f"COSMOconf COSMO job for {name}", "input_set.xml", "output_set.xml"))


def register_cart_methods(wrapper):
    """Make COSMOconf 25.0.0 accept the -CART methods (needed only for single atoms).

    COSMOconf checks every step method against Methods.xml, which has no -CART entries,
    although DEF_FILES contains BP-TZVP-COSMO-CART.def and BP-TZVP-GAS-CART.def. They differ
    from the standard methods only in using Cartesian coordinates, so we register them with
    the parameters of the standard methods. Pass a copy of cosmoconf_job_wrap.pl; the copy
    is changed in place.
    """
    text = Path(wrapper).read_text()
    if "cart_read_methods" in text:
        return
    perl = """
{
   no warnings 'redefine';
   my $cart_read_methods = \\&Job::readMethodDefinition;
   *Job::readMethodDefinition = sub {
      my @ret = $cart_read_methods->(@_);
      my $mp = $_[1];
      foreach my $m ("BP-TZVP-COSMO", "BP-TZVP-GAS") {
         (exists($mp->{$m}) && !exists($mp->{"$m-CART"})) && ($mp->{"$m-CART"} = { %{$mp->{$m}} });
      }
      return @ret;
   };
}
"""
    if "\nuse JobLoop;\n" not in text:
        raise ValueError(f"{wrapper}: no 'use JobLoop;' line, is this the COSMOconf 25.0.0 wrapper?")
    Path(wrapper).write_text(text.replace("\nuse JobLoop;\n", "\nuse JobLoop;\n" + perl, 1))


# ---------------------------------------------------------------------------------------------
# Geometry check of the GNNImplicitSolvent ensembles
# ---------------------------------------------------------------------------------------------

def geometry_check(frames, cosmoconf, workdir):
    """Indices of the conformers that COSMOconf's cluster_geocheck keeps (-d 0.5 -a 20).

    GNNImplicitSolvent pools the conformers of all its solvents, so many are geometric
    duplicates. They are removed before the more expensive ORCA single points.
    """
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    by_energy = sorted(range(len(frames)), key=lambda k: (first_number(frames[k][0]), k))
    # each entry is named by its position in the input file (F0, F1, ...) to map the kept ones back
    (workdir / "g.xml").write_text(molecule_set_xml("F", [frames[k] for k in by_energy], info="g",
                                                    names=[f"F{k}" for k in by_energy]))
    subprocess.run([str(Path(cosmoconf) / "bin" / "cluster_geocheck"), "g.xml", "-d", "0.5", "-a", "20", "-n", "1"],
                   cwd=workdir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
    kept = re.findall(r'<molecule name="F(\d+)"', (workdir / "g.geocls.xml").read_text())
    return sorted(int(k) for k in kept)


def write_xyz(path, frames):
    with open(path, "w") as f:
        for comment, atoms in frames:
            f.write(f"{len(atoms)}\n{comment}\n" + "\n".join(atoms) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ensemble")
    ap.add_argument("workdir")
    ap.add_argument("--name", required=True, help="molecule name (base name of the output files)")
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--geocheck", action="store_true", help="only run the geometry check (GNNImplicitSolvent)")
    ap.add_argument("--cosmoconf", help="COSMOconf 25.0.0 installation (for --geocheck)")
    a = ap.parse_args()

    if a.geocheck:
        frames = read_xyz(a.ensemble)
        kept = geometry_check(frames, a.cosmoconf, Path(a.workdir) / "geocheck") if len(frames) > 1 else [0]
        write_xyz(Path(a.workdir) / "geocheck_kept.xyz", [frames[k] for k in kept])
        print(f"{len(frames)} conformers -> {len(kept)} after the geometry check")
    else:
        write_job(a.ensemble, a.workdir, a.name, a.charge)


if __name__ == "__main__":
    main()
