# Ported from C:\gpa_run\_run_docking_all.py (original docking work of 2026-11-16).
# Changes for the repository: paths come from the configuration; ligand PDBQT files are read
# from <work_dir>/ligands_pdbqt/, poses are written to <work_dir>/out_<receptor>_<ligand>.pdbqt,
# the score table goes to results/12_docking/scores_all_targets.tsv, the Vina output of every
# run is kept in <work_dir>/logs/, and the number of threads can be set with docking.vina_cpu
# ('' = Vina default, i.e. all CPUs, which is what the original run used). Nothing else changed.
#
# What it does: docks every ligand PDBQT to every receptor listed in <work_dir>/_receptors.json
# with AutoDock Vina 1.2.7, exhaustiveness 8, seed 20260916, in the box stored per receptor by
# 03_prepare_receptor.py. The best affinity of the Vina result table (mode 1) is appended to the
# score table. Runs whose output file already exists are skipped (incremental behaviour of the
# original script: delete the files in <work_dir> to repeat a run).
# Run from the code/12_docking folder with the Python that has meeko installed:
#     D:/ana/envs/docking/python.exe -I 04_run_docking.py
import glob
import json
import os
import re
import subprocess
import sys
import time

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

D = P("docking.work_dir") or SCRATCH
VINA = P("docking.vina_exe")
CPU = (P("docking.vina_cpu") or "").strip()
SEED, EXH = 20260916, 8
LOGDIR = os.path.join(D, "logs")
os.makedirs(LOGDIR, exist_ok=True)
recs = json.load(open(os.path.join(D, "_receptors.json")))
ligs = sorted(glob.glob(os.path.join(D, "ligands_pdbqt", "*.pdbqt")))
TSV = os.path.join(OUT, "scores_all_targets.tsv")

if not os.path.exists(TSV):
    with open(TSV, "w") as f:
        f.write("receptor\tpdb\tligand\tbest_affinity\tbox_source\n")

for gene, info in recs.items():
    if not info.get("ok"):
        print(f"[skip] {gene}: no receptor"); continue
    rec = os.path.join(D, f"rec_{gene}.pdbqt")
    cx, cy, cz = info["center"]; sx, sy, sz = info["size"]
    for lg in ligs:
        name = os.path.basename(lg).replace(".pdbqt", "")
        out = os.path.join(D, f"out_{gene}_{name}.pdbqt")
        if os.path.exists(out):
            continue
        t0 = time.time()
        cmd = [VINA, "--receptor", rec, "--ligand", lg,
               "--center_x", f"{cx:.3f}", "--center_y", f"{cy:.3f}", "--center_z", f"{cz:.3f}",
               "--size_x", f"{sx:.3f}", "--size_y", f"{sy:.3f}", "--size_z", f"{sz:.3f}",
               "--exhaustiveness", str(EXH), "--seed", str(SEED), "--out", out]
        if CPU:
            cmd += ["--cpu", CPU]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
        with open(os.path.join(LOGDIR, f"vina_{gene}_{name}.log"), "w") as f:
            f.write(" ".join(cmd) + "\n\n" + r.stdout + "\n" + r.stderr + "\nwall_s %.1f\n" % (time.time() - t0))
        m = re.search(r"^   1\s+(-?\d+\.?\d*)", r.stdout, re.M)
        best = float(m.group(1)) if m else None
        with open(TSV, "a") as f:
            f.write(f"{gene}\t{info['pdb']}\t{name}\t{best}\t{info['box_source']}\n")
        print(f"{gene:8s} {name:14s} {best}  ({time.time()-t0:.0f}s)", flush=True)
print("\nALL DONE ->", TSV)
