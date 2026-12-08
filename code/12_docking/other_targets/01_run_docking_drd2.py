# Ported from C:\gpa_run\_run_docking_drd2.py (original docking work of 2026-11-16).
# Changes for the repository: paths come from the configuration; ligand PDBQT files are read
# from <work_dir>/ligands_pdbqt/, poses go to <work_dir>/out_DRD2_<ligand>.pdbqt, the score
# table to results/12_docking/scores_drd2.tsv, and the thread count can be set (docking.vina_cpu).
# Nothing else changed.
#
# TARGET NOT SHOWN IN THE PAPER. DRD2 was docked in the exploratory phase of the original work
# (receptor PDB 6CM4 with the co-crystal ligand 8NU). Its receptor file drd2_6cm4.pdbqt and the
# box (centre 9.177, 5.470, -8.665; size 16.757, 19.715, 24.815 = 8NU envelope + 5 A) were made
# interactively with mk_prepare_receptor; no script of that step exists, so this script needs
# an existing <work_dir>/drd2_6cm4.pdbqt and was not re-run for the repository.
# Run from the folder of this script (code/12_docking/other_targets):
#     D:/ana/envs/docking/python.exe -I 01_run_docking_drd2.py
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

import subprocess, re, glob  # noqa: E402

D = P("docking.work_dir") or SCRATCH
VINA = P("docking.vina_exe")
CPU = (P("docking.vina_cpu") or "").strip()
REC = os.path.join(D, "drd2_6cm4.pdbqt")
CX, CY, CZ = 9.177, 5.470, -8.665
SX, SY, SZ = 16.757, 19.715, 24.815
SEED = 20260916
EXH = 8

ligs = sorted(glob.glob(os.path.join(D, "ligands_pdbqt", "*.pdbqt")))
results = []
for lg in ligs:
    name = os.path.basename(lg).replace(".pdbqt", "")
    out = os.path.join(D, "out_DRD2_%s.pdbqt" % name)
    cmd = [VINA, "--receptor", REC, "--ligand", lg,
           "--center_x", str(CX), "--center_y", str(CY), "--center_z", str(CZ),
           "--size_x", str(SX), "--size_y", str(SY), "--size_z", str(SZ),
           "--exhaustiveness", str(EXH), "--seed", str(SEED), "--out", out]
    if CPU:
        cmd += ["--cpu", CPU]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    m = re.search(r"^   1\s+(-?\d+\.?\d*)", r.stdout, re.M)
    best = float(m.group(1)) if m else None
    results.append((name, best))
    print(f"{name:16s} best affinity: {best}", flush=True)

print("\n===== SUMMARY (kcal/mol, more negative = stronger) =====")
for name, sc in sorted(results, key=lambda x: (x[1] is None, x[1])):
    print(f"{name:16s} {sc}")
with open(os.path.join(OUT, "scores_drd2.tsv"), "w") as f:
    f.write("ligand\tbest_affinity_kcal_mol\n")
    for name, sc in sorted(results, key=lambda x: (x[1] is None, x[1])):
        f.write(f"{name}\t{sc}\n")
print("saved ->", os.path.join(OUT, "scores_drd2.tsv"))
