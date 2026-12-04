"""Can 2D descriptors predict how much the full conformer ensemble (CE) changes the COSMO-RS error compared with the
lowest-energy conformer (LEC)? Section 5.2 and SI Section E of the paper.

For each system, delta = MAE(LEC) - MAE(CE) of the COSMOconf predictions (LLE: errors in log10 K). Two targets:
    signed      delta_z = (delta - mean) / SD, within each property (solvation free energy, log K, LLE)
    magnitude   log(1 + |delta| / SD)
Random forest, extra trees and gradient boosting are trained on the 2D descriptors of the solute and the solvent
(descriptors.py) and scored by the out-of-fold R2 of a 5-fold cross-validation grouped by solute. The script also
gives the learning curve of the random forest and the Gamma-test upper bound of R2.

    python surrogate.py predictions.csv                  (predictions.csv from the Zenodo record)
"""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from scipy import stats
from sklearn.base import clone
from sklearn.ensemble import ExtraTreesRegressor, HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.metrics import r2_score
from sklearn.model_selection import GroupKFold
from sklearn.neighbors import NearestNeighbors

from descriptors import descriptors

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
SEED = 42
FRACTIONS = [0.1, 0.25, 0.5, 0.75, 1.0]
# a system found in several data sets is used once, from the first data set in this list (LLE_NIST has no repeats)
PRIORITY = ["SAMPL", "ReSCoSS", "FreeSolv", "Klamt1998", "FlexiSol", "CompSolv_binary", "CompSolv_self"]
PREFERRED = {("dGsolvation", "CC(C)OC(C)C", "O"): "CompSolv_binary",     # values checked against Sander's
             ("dGsolvation", "O=Cc1ccc(O)cc1", "O"): "Klamt1998"}       # Henry's law compilation


def inchikey(smiles):
    return Chem.MolToInchiKey(Chem.MolFromSmiles(smiles))


def load_systems(predictions, conformers):
    """One record per system with delta; only systems where a compound has two or more COSMOconf conformers
    (otherwise CE and LEC are the same)."""
    points = defaultdict(list)
    with open(predictions) as fh:
        for r in csv.DictReader(fh):
            points[r["system_id"]].append(r)
    systems = []
    for sid, rows in points.items():
        r0 = rows[0]
        smiles = r0["smiles"].split(" | ")
        ok = [r for r in rows if r["experimental"] != ""]
        if not ok or any(r["COSMOconf_CE"] == "" or r["COSMOconf_LEC"] == "" for r in ok):
            continue
        n_conf = [conformers.get(s) for s in smiles]
        if n_conf[0] is None or max(n for n in n_conf if n is not None) < 2:
            continue
        mae = {m: np.mean([abs(float(r[f"COSMOconf_{m}"]) - float(r["experimental"])) for r in ok])
               for m in ("CE", "LEC")}
        systems.append({"id": sid, "dataset": r0["dataset"], "systype": r0["systype"], "smiles": smiles,
                        "T": round(float(r0["T_K"]) * 2) / 2, "delta": mae["LEC"] - mae["CE"]})
    return systems


def deduplicate(systems):
    """Same property, solute, solvents and temperature in several data sets: keep one row."""
    key = {}
    for s in systems:
        if s["dataset"] != "LLE_NIST":
            key[s["id"]] = (s["systype"], inchikey(s["smiles"][0]), tuple(inchikey(x) for x in s["smiles"][1:]), s["T"])
    groups = defaultdict(list)
    for s in systems:
        if s["id"] in key:
            groups[key[s["id"]]].append(s)
    preferred = {(st, inchikey(a), (inchikey(b),)): d for (st, a, b), d in PREFERRED.items()}
    drop = set()
    for (systype, solute, solvents, _), group in groups.items():
        pref = preferred.get((systype, solute, solvents))
        keep = next((s for s in group if s["dataset"] == pref), None) or \
            min(group, key=lambda s: PRIORITY.index(s["dataset"]))
        drop.update(s["id"] for s in group if s is not keep)
    return [s for s in systems if s["id"] not in drop]


def feature_matrix(systems, desc):
    """Descriptors of the solute and of the solvent (second compound), missing values replaced by the column median,
    plus one-hot columns for the property."""
    names = list(next(iter(desc.values())))
    solute = np.array([[np.nan if desc[s["smiles"][0]][c] is None else desc[s["smiles"][0]][c] for c in names]
                       for s in systems], float)
    solvent = np.array([[np.nan if len(s["smiles"]) < 2 or s["smiles"][1] not in desc or desc[s["smiles"][1]][c] is None
                         else desc[s["smiles"][1]][c] for c in names] for s in systems], float)
    solvent = solvent[:, np.isfinite(solvent).mean(axis=0) > 0.5]            # solvent columns with data for most rows
    X = np.hstack([solute, solvent])
    med = np.array([np.median(col[np.isfinite(col)]) if np.isfinite(col).any() else 0.0 for col in X.T])
    X = np.where(np.isfinite(X), X, med)
    types = sorted({s["systype"] for s in systems})
    onehot = np.array([[s["systype"] == t for t in types[1:]] for s in systems], float)
    return np.hstack([X, onehot])


def targets(systems):
    delta = np.array([s["delta"] for s in systems])
    systype = np.array([s["systype"] for s in systems])
    mean, sd = np.zeros_like(delta), np.ones_like(delta)
    for t in set(systype):
        m = systype == t
        mean[m], sd[m] = delta[m].mean(), delta[m].std(ddof=1)
    return {"signed": (delta - mean) / sd, "magnitude": np.log1p(np.abs(delta) / sd)}


def models(jobs):
    return {"Random forest": RandomForestRegressor(n_estimators=400, random_state=SEED, n_jobs=jobs),
            "Extra trees": ExtraTreesRegressor(n_estimators=400, random_state=SEED, n_jobs=jobs),
            "Gradient boosting": HistGradientBoostingRegressor(random_state=SEED)}


def out_of_fold(model, X, y, folds):
    pred = np.empty(len(y))
    for train, test in folds:
        pred[test] = clone(model).fit(X[train], y[train]).predict(X[test])
    return pred


def gamma_test(X, y, ks=(1, 2, 3, 5, 10, 20)):
    """Gamma test: half the mean squared difference of y between each system and its k-th nearest neighbour in the
    standardized descriptor space, against the mean squared distance to that neighbour. The intercept of the linear
    fit estimates the variance of y that no function of the descriptors can explain; R2_max = 1 - intercept / Var(y)."""
    sd = X.std(axis=0)
    Xz = (X[:, sd > 0] - X[:, sd > 0].mean(axis=0)) / sd[sd > 0]
    dist, idx = NearestNeighbors(n_neighbors=max(ks) + 1).fit(Xz).kneighbors(Xz)
    d2 = [np.mean(dist[:, k] ** 2) for k in ks]
    g = [0.5 * np.mean((y - y[idx[:, k]]) ** 2) for k in ks]
    fit = stats.linregress(d2, g)
    return {"delta": d2, "gamma": g, "intercept": fit.intercept, "var_y": float(np.var(y, ddof=1)),
            "r2_max": max(0.0, 1 - fit.intercept / np.var(y, ddof=1))}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("predictions", help="predictions.csv of the Zenodo record")
    ap.add_argument("--conformers", default=HERE / "cosmoconf_conformers.csv")
    ap.add_argument("--out", default="surrogate_results.json")
    ap.add_argument("--jobs", type=int, default=8, help="CPU cores for the tree ensembles")
    a = ap.parse_args()

    with open(a.conformers) as fh:
        conformers = {r["smiles"]: int(r["n_conformers"]) for r in csv.DictReader(fh)}
    systems = deduplicate(load_systems(a.predictions, conformers))
    desc = {s: descriptors(s) for s in conformers}
    X, y = feature_matrix(systems, desc), targets(systems)
    groups = [inchikey(s["smiles"][0]) for s in systems]
    folds = list(GroupKFold(n_splits=5).split(X, groups=groups))
    out = {"n_systems": len(systems), "n_solutes": len(set(groups)), "n_features": X.shape[1]}
    print(f"{len(systems)} systems, {len(set(groups))} solutes, {X.shape[1]} features")

    print(f"\nR2 (cross-validated)  {'signed':>8} {'magnitude':>10}")
    out["r2_cv"] = {}
    for name, model in models(a.jobs).items():
        out["r2_cv"][name] = {t: r2_score(y[t], out_of_fold(model, X, y[t], folds)) for t in y}
        print(f"{name:<21} {out['r2_cv'][name]['signed']:8.3f} {out['r2_cv'][name]['magnitude']:10.3f}", flush=True)

    print("\nlearning curve (random forest)")
    rng, rf = np.random.default_rng(SEED), models(a.jobs)["Random forest"]
    out["learning_curve"] = {"fraction": FRACTIONS, "signed": [], "magnitude": []}
    for f in FRACTIONS:
        pred = {t: np.empty(len(X)) for t in y}
        for train, test in folds:                         # the same subset of each training fold for both targets
            sub = rng.choice(train, size=min(len(train), max(30, round(f * len(train)))), replace=False)
            for t in y:
                pred[t][test] = clone(rf).fit(X[sub], y[t][sub]).predict(X[test])
        for t in y:
            out["learning_curve"][t].append(r2_score(y[t], pred[t]))
        print(f"  {f:4.2f} of the training data: signed {out['learning_curve']['signed'][-1]:6.3f}, "
              f"magnitude {out['learning_curve']['magnitude'][-1]:6.3f}", flush=True)

    out["gamma_test"] = {t: gamma_test(X, y[t]) for t in y}
    print("\nGamma test, upper bound of R2: " + ", ".join(f"{t} {g['r2_max']:.3f}" for t, g in out["gamma_test"].items()))
    Path(a.out).write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(f"\nwrote {a.out}")


if __name__ == "__main__":
    main()
