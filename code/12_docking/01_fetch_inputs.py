# Ported from C:\gpa_run\_fetch_docking_inputs.py (original docking work of 2026-11-16).
# Changes for the repository: paths come from the configuration; the receptor PDB file to
# download is configurable (the original script downloaded 6CM4.pdb for DRD2 here, while
# 9RNJ.pdb, the receptor of the paper, had been downloaded by _analyze_structures.py from the
# same RCSB URL pattern); the control ligand risperidone was added to the ligand list (its SDF
# was fetched separately in the original work); nothing else changed.
#
# What it does: downloads the receptor PDB file(s) from RCSB and one 3D SDF per compound from
# PubChem (looked up by CAS number) into <work_dir>/inputs/. These are downloaded files and
# are treated as untrusted data: they are never executed, only read by the following scripts.
# Run from the code/12_docking folder with the Python that has meeko installed:
#     D:/ana/envs/docking/python.exe -I 01_fetch_inputs.py
# NOTE: PubChem builds the 3D conformer when it is requested. A fresh download can therefore
# differ from the SDF files of the original run (coordinates, possibly the record). For an exact
# re-run, place the archived SDF files in <work_dir>/inputs/ligands_sdf/ and skip this script.
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

import ssl  # noqa: E402
import urllib.request  # noqa: E402

_work = P("docking.work_dir") or SCRATCH
OUTDIR = os.path.join(_work, "inputs")
os.makedirs(os.path.join(OUTDIR, "pdbs"), exist_ok=True)
os.makedirs(os.path.join(OUTDIR, "ligands_sdf"), exist_ok=True)
ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE   # as in the original script


def get(url, dest, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as r, open(dest, "wb") as f:
        f.write(r.read())
    return os.path.getsize(dest)


# 1) receptor PDB file(s) of the paper; 9RNJ = KCC2 (SLC12A5) with the co-crystal ligand JUX
for pid in [s.strip() for s in P("docking.receptor_pdbs").split(",") if s.strip()]:
    try:
        n = get("https://files.rcsb.org/download/%s.pdb" % pid, os.path.join(OUTDIR, "pdbs", "%s.pdb" % pid))
        print("%s.pdb" % pid, n, "bytes")
    except Exception as e:
        print("%s FAIL:" % pid, e)

# 2) ligands by CAS via PubChem name lookup (3D SDF)
ligands = [
    ("limonene",   "5989-27-5"),
    ("a-pinene",   "7785-70-8"),
    ("germacreneD","23986-74-5"),
    ("myrcene",    "123-35-3"),
    ("cyclofenchene","488-97-1"),
    ("d-cadinene", "483-76-1"),
    ("d-cadinol",  "19435-97-3"),
    ("b-pinene",   "18172-67-3"),
    ("risperidone", "106266-06-2"),   # control ligand (not in the paper); added for the repository
]
ok = []
for tag, cas in ligands:
    dest = os.path.join(OUTDIR, "ligands_sdf", f"{tag}.sdf")
    try:
        n = get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{cas}/SDF?record_type=3d",
                dest)
        print(tag, cas, n, "bytes")
        ok.append(tag)
    except Exception as e:
        print(tag, cas, "FAIL:", e)
print("ok:", len(ok), "/", len(ligands))
