# Ported from C:\gpa_run\_run_med19.py (original docking work of 2026-11-16).
# Changes for the repository: paths come from the configuration (downloaded PDB in
# <work_dir>/inputs/pdbs/, ligand PDBQT files in <work_dir>/ligands_pdbqt/), the score table is
# results/12_docking/scores_all_targets.tsv (created with its header if it does not exist), and
# the thread count can be set (docking.vina_cpu). Nothing else changed.
#
# TARGET NOT SHOWN IN THE PAPER. MED19 (7EMF chain S) was added after the other targets; the box
# is the envelope of the whole chain plus 5 A (blind box), prepared with mk_prepare_receptor.
# Run from the folder of this script (code/12_docking/other_targets):
#     D:/ana/envs/docking/python.exe -I 02_run_docking_med19.py
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

import subprocess, re, glob, json  # noqa: E402

MK = P("docking.mk_prepare_receptor_exe")
VINA = P("docking.vina_exe")
CPU = (P("docking.vina_cpu") or "").strip()
D = P("docking.work_dir") or SCRATCH
PDBS_IN = os.path.join(D, "inputs", "pdbs")
PDBS = os.path.join(D, "pdbs")
os.makedirs(PDBS_IN, exist_ok=True)
os.makedirs(PDBS, exist_ok=True)
SEED, EXH, PAD = 20260916, 8, 5.0
CLEAN_ENV = {k: v for k, v in os.environ.items() if not k.upper().startswith("PYTHON")}

src = os.path.join(PDBS_IN, "7EMF.pdb")
if not os.path.exists(src):
    import urllib.request, ssl
    ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
    req = urllib.request.Request("https://files.rcsb.org/download/7EMF.pdb", headers={"User-Agent": "Mozilla/5.0"})
    open(src, "wb").write(urllib.request.urlopen(req, timeout=120, context=ctx).read())

lines = open(src, errors="ignore").read().splitlines()
rec_lines = [l for l in lines if l.startswith("ATOM") and l[21] == "S"]
rec_pdb = os.path.join(PDBS, "MED19_7EMF_rec.pdb")
open(rec_pdb, "w").write("\n".join(rec_lines) + "\nTER\nEND\n")
co = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in rec_lines]
xs, ys, zs = zip(*co)
cx, cy, cz = (max(xs)+min(xs))/2, (max(ys)+min(ys))/2, (max(zs)+min(zs))/2
s = max(max(xs)-min(xs), max(ys)-min(ys), max(zs)-min(zs)) + 2*PAD
print(f"MED19 7EMF chainS atoms={len(rec_lines)} center=({cx:.1f},{cy:.1f},{cz:.1f}) size={s:.1f}")

out = os.path.join(D, "rec_MED19")
r = subprocess.run([MK, "--read_pdb", rec_pdb, "-o", out,
                    "--box_center", f"{cx:.3f}", f"{cy:.3f}", f"{cz:.3f}",
                    "--box_size", f"{s:.3f}", f"{s:.3f}", f"{s:.3f}",
                    "--default_altloc", "A", "-p", "-v", "-a"],
                   capture_output=True, text=True, timeout=900, env=CLEAN_ENV)
print("receptor ok:", os.path.exists(out + ".pdbqt"))

TSV = os.path.join(OUT, "scores_all_targets.tsv")
if not os.path.exists(TSV):
    with open(TSV, "w") as f:
        f.write("receptor\tpdb\tligand\tbest_affinity\tbox_source\n")
done = set()
for row in open(TSV).read().splitlines()[1:]:
    if row.startswith("MED19\t"):
        done.add(row.split("\t")[2])
for lg in sorted(glob.glob(os.path.join(D, "ligands_pdbqt", "*.pdbqt"))):
    name = os.path.basename(lg).replace(".pdbqt", "")
    if name in done:
        continue
    od = os.path.join(D, f"out_MED19_{name}.pdbqt")
    cmd = [VINA, "--receptor", out + ".pdbqt", "--ligand", lg,
           "--center_x", f"{cx:.3f}", "--center_y", f"{cy:.3f}", "--center_z", f"{cz:.3f}",
           "--size_x", f"{s:.3f}", "--size_y", f"{s:.3f}", "--size_z", f"{s:.3f}",
           "--exhaustiveness", str(EXH), "--seed", str(SEED), "--out", od]
    if CPU:
        cmd += ["--cpu", CPU]
    rr = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
    m = re.search(r"^   1\s+(-?\d+\.?\d*)", rr.stdout, re.M)
    best = float(m.group(1)) if m else None
    with open(TSV, "a") as f:
        f.write(f"MED19\t7EMF\t{name}\t{best}\t('self', None)\n")
    print(f"MED19    {name:14s} {best}", flush=True)
print("MED19 DONE")
