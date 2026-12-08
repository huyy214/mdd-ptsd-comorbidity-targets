# Ported from C:\gpa_run\_make_matrix.py (original docking work of 2026-11-16).
# Changes for the repository: the score tables are read from results/12_docking/ and the matrix
# is written there as scores_matrix.tsv. Nothing else changed.
#
# NOT USED FOR THE FINAL PAPER. The matrix (8 compounds + control x 10 targets, rounded to two
# decimals) fed an earlier version of the docking figure (Fig5_A_dockheat.R); the submitted paper
# shows SLC12A5 only (Fig 5E). The "ligand (content)" labels of the original are kept.
# Run from the folder of this script (code/12_docking/other_targets):
#     D:/ana/envs/docking/python.exe -I 03_make_matrix.py
import csv
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

rows = []
# DRD2 (separate file)
for r in csv.DictReader(open(os.path.join(OUT, "scores_drd2.tsv")), delimiter="\t"):
    rows.append(("DRD2", "6CM4", r["ligand"], float(r["best_affinity_kcal_mol"]), "co-crystal ligand box (8NU)+5A"))
for r in csv.DictReader(open(os.path.join(OUT, "scores_all_targets.tsv")), delimiter="\t"):
    if r["best_affinity"] in ("", "None", None):
        continue
    rows.append((r["receptor"], r["pdb"], r["ligand"], float(r["best_affinity"]), r["box_source"]))

receptors = ["DRD2", "SLC12A5", "CD40", "TRAF3", "LRFN5", "TMEM106B", "BAG5", "B3GLCT", "CNTF", "MED19"]
ligands = ["limonene", "a-pinene", "b-pinene", "myrcene", "cyclofenchene", "germacreneD",
           "d-cadinene", "d-cadinol", "risperidone"]
zh = {"limonene": "(+)-Limonene 34.3%", "a-pinene": "alpha-Pinene 22.2%", "b-pinene": "beta-Pinene 2.1%",
      "myrcene": "Myrcene 4.1%", "cyclofenchene": "Cyclofenchene 3.9%", "germacreneD": "Germacrene D 4.2%",
      "d-cadinene": "delta-Cadinene 3.8%", "d-cadinol": "delta-Cadinol 2.9%", "risperidone": "Risperidone (control)"}

grid = {(r, l): v for (r, p, l, v, b) in rows}
matrix = os.path.join(OUT, "scores_matrix.tsv")
with open(matrix, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["ligand (content)"] + receptors + ["best_target"])
    for l in ligands:
        vals = [grid.get((r, l)) for r in receptors]
        best = min((v for v in vals if v is not None), default=None)
        bi = receptors[vals.index(best)] if best is not None else ""
        w.writerow([zh[l]] + [f"{v:.2f}" if v is not None else "" for v in vals] + [f"{bi}({best:.2f})"])
print(open(matrix).read())

# highlights
oil = [l for l in ligands if l != "risperidone"]
print("=== per-receptor best oil compound ===")
for r in receptors:
    bl = min(oil, key=lambda l: grid.get((r, l), 0))
    print(f"{r:9s} {bl:14s} {grid[(r,bl)]:.2f}   (risperidone {grid[(r,'risperidone')]:.2f})")
n50 = sum(1 for r in receptors for l in oil if grid.get((r, l), 0) <= -5.0)
print(f"\noil compound-receptor pairs <= -5.0 kcal/mol: {n50} / {len(receptors)*len(oil)}")
