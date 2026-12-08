# NEWLY WRITTEN for the repository (2026-12-08); there was no original script.
# In the original work (2026-11-16) the ligand PDBQT files were produced one by one on the
# command line with meeko 0.7.1 and default settings:
#     mk_prepare_ligand -i <tag>.sdf -o <tag>.pdbqt
# (PubChem 3D SDF in, Meeko PDBQT out: Gasteiger charges, non-polar hydrogens merged,
# rotatable bonds detected by Meeko). This script runs exactly that command for every SDF file
# in <work_dir>/inputs/ligands_sdf. It reproduces the archived PDBQT files of the original run
# byte for byte (docs/reproducibility/12_docking.md).
# Run from the code/12_docking folder with the Python that has meeko installed:
#     D:/ana/envs/docking/python.exe -I 02_prepare_ligands.py
import glob
import os
import subprocess
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

# the Meeko launcher must not see PYTHON* variables of the calling interpreter (as in _prep_targets.py)
CLEAN_ENV = {k: v for k, v in os.environ.items() if not k.upper().startswith("PYTHON")}
_work = P("docking.work_dir") or SCRATCH
MKL = P("docking.mk_prepare_ligand_exe")
SDF_DIR = os.path.join(_work, "inputs", "ligands_sdf")
PDBQT_DIR = os.path.join(_work, "ligands_pdbqt")
os.makedirs(PDBQT_DIR, exist_ok=True)

for sdf in sorted(glob.glob(os.path.join(SDF_DIR, "*.sdf"))):
    tag = os.path.basename(sdf)[:-4]
    dest = os.path.join(PDBQT_DIR, tag + ".pdbqt")
    if os.path.exists(dest):
        print("exists, skipped:", dest)
        continue
    r = subprocess.run([MKL, "-i", sdf, "-o", dest], capture_output=True, text=True,
                       timeout=600, env=CLEAN_ENV)
    ok = os.path.exists(dest)
    n_atoms = sum(1 for l in open(dest) if l.startswith(("ATOM", "HETATM"))) if ok else 0
    print("%-14s pdbqt: %s (%d atoms) rc=%d" % (tag, ok, n_atoms, r.returncode), flush=True)
    if not ok:
        print(r.stdout[-800:], r.stderr[-800:])
print("ligand PDBQT files ->", PDBQT_DIR)
