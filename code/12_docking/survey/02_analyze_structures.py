# Ported from C:\gpa_run\_analyze_structures.py (original docking work of 2026-11-16).
# Changes for the repository: paths come from the configuration; the downloaded PDB files go to
# <work_dir>/inputs/pdbs/ (untrusted data, never executed) and the report to
# <work_dir>/survey/_report.json. Nothing else changed.
#
# Exploratory target survey of the original work (NOT needed to reproduce Fig 5E): downloads the
# candidate PDB entries of every candidate target and reports method, resolution, chains and the
# organic HET groups of each. The SLC12A5 entry 9RNJ, the receptor of the paper, is among them
# (the paper re-run gets it from 01_fetch_inputs.py instead). It needs network access to
# files.rcsb.org.
# Run from the folder of this script (code/12_docking/survey):
#     D:/ana/envs/docking/python.exe -I 02_analyze_structures.py
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

import urllib.request, ssl, re, json  # noqa: E402
from collections import Counter  # noqa: E402

ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
_work = P("docking.work_dir") or SCRATCH
D = os.path.join(_work, "inputs", "pdbs")     # downloaded PDB files
os.makedirs(D, exist_ok=True)
SURVEY = os.path.join(_work, "survey")
os.makedirs(SURVEY, exist_ok=True)

candidates = {
    "CD40":    ["3QD6", "1LB6", "1CZZ"],
    "SLC12A5": ["9RNJ", "7D8Z", "6M23"],
    "TRAF3":   ["1FLL", "1FLK", "1ZMS"],
    "LRFN5":   ["5XNP", "5XNQ", "5XWS"],
    "TMEM106B":["7QVC", "7SAQ", "7U10"],
    "BAG5":    ["2D9D", "3A8Y"],
    "B3GLCT":  ["12EM"],
    "CNTF":    ["8D74", "1CNT"],
    "MED19":   ["7EMF", "8GXQ"],
}
BORING = {"HOH","NA","CL","K","MG","MN","ZN","CA","SO4","PO4","GOL","EDO","PEG","ACT","DMS","MES","TRS","EPE","PEG","NAG","BMA","MAN","FUC","FUL","ACY","IOD","CD","HG","BR","FLC","CIT","NO3","NH4","AU","PB","CO","NI","CU","FE","F3S","HEM"}

report = []
for gene, pdbs in candidates.items():
    for pid in pdbs:
        path = os.path.join(D, pid + ".pdb")
        if not os.path.exists(path):
            try:
                req = urllib.request.Request(f"https://files.rcsb.org/download/{pid}.pdb", headers={"User-Agent": "Mozilla/5.0"})
                open(path, "wb").write(urllib.request.urlopen(req, timeout=60, context=ctx).read())
            except Exception as e:
                print(gene, pid, "DL FAIL", e); continue
        txt = open(path, errors="ignore").read()
        reso = re.search(r"REMARK   2 RESOLUTION\. *([0-9.]+)", txt)
        reso = reso.group(1) if reso else "NMR/EM"
        method = "XRAY" if "X-RAY" in txt[:3000] else (" CryoEM" if "CRYO" in txt[:3000].upper() else " NMR")
        het = Counter()
        chains = set()
        for line in txt.splitlines():
            if line.startswith(("ATOM", "HETATM")):
                chains.add(line[21])
                if line.startswith("HETATM"):
                    r = line[17:20].strip()
                    if r not in BORING:
                        het[r] += 1
        print(f"{gene:8s} {pid}  res={reso:>5s}{method}  chains={''.join(sorted(chains))}  organicHET={dict(het)}")
        report.append((gene, pid, reso, ''.join(sorted(chains)), dict(het)))
json.dump(report, open(os.path.join(SURVEY, "_report.json"), "w"), indent=1)
print("\nsaved survey\\_report.json ->", SURVEY)
