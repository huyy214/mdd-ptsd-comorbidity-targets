# Ported from C:\gpa_run\_prep_targets.py (original docking work of 2026-11-16).
# Changes for the repository: paths come from the configuration; the downloaded PDB files are
# read from <work_dir>/inputs/pdbs/; the receptor PDBQT, box files and summary JSON go to
# <work_dir>/; the targets can be selected on the command line
#     D:/ana/envs/docking/python.exe -I 03_prepare_receptor.py SLC12A5
# (without arguments all 8 targets of the original run are prepared, as in the original script).
# Nothing else changed.
#
# What it does, per target:
#   1. writes the ATOM records of the receptor chain(s) to pdbs/<gene>_<pdb>_rec.pdb
#      (HETATM records, i.e. water, ions and co-crystal ligands, are dropped);
#   2. computes the centre and the size of the search box from the "box" atoms plus a 5 A
#      padding on each side, then makes the box a cube with the longest edge;
#   3. runs mk_prepare_receptor (meeko 0.7.1): --read_pdb, -p (write PDBQT), -v (write Vina
#      box file), -a (--allow_bad_res), --default_altloc A; Gasteiger charges and polar
#      hydrogens are added by Meeko.
#
# NOTE on the SLC12A5 (9RNJ) box, kept unchanged because it produced the numbers of the paper:
# the box atoms are all HETATM records named JUX in the file, and 9RNJ is a dimer, so the JUX
# molecules of chain A AND chain B are used. The centre is therefore the midpoint between the two
# JUX copies (29 A from the JUX of chain A) and the cube has an edge of 63.8 + 10 = 73.8 A
# (402,000 A^3), not "JUX envelope + 5 A" as stated in Methods 2.10. See
# docs/reproducibility/12_docking.md.
import json
import os
import subprocess
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

CLEAN_ENV = {k: v for k, v in os.environ.items() if not k.upper().startswith("PYTHON")}

_work = P("docking.work_dir") or SCRATCH
D = _work
PDBS_IN = os.path.join(D, "inputs", "pdbs")     # downloaded structures
PDBS = os.path.join(D, "pdbs")                  # extracted receptor chains
os.makedirs(PDBS, exist_ok=True)
MK = P("docking.mk_prepare_receptor_exe")
PAD = 5.0

# gene: (pdb, receptor_chains, box_source)  box_source: ("het", RES) or ("chain", ID) or ("self", None)
CFG = {
    "CD40":    ("3QD6", ["A"], ("chain", "R")),      # CD40 ectodomain; box from CD40L chain R (protein-protein interface)
    "SLC12A5": ("9RNJ", ["A"], ("het", "JUX")),      # KCC2 cryoEM; box from organic ligand JUX
    "TRAF3":   ("1FLL", ["A", "B"], ("chain", "X")), # TRAF3 dimer; box from CD40 peptide chain X
    "LRFN5":   ("5XNQ", ["A"], ("self", None)),      # blind: whole-chain envelope
    "TMEM106B":("7QVC", ["A"], ("self", None)),
    "BAG5":    ("3A8Y", ["A"], ("self", None)),
    "B3GLCT":  ("12EM", ["A", "B"], ("het", "UDP")), # glycosyltransferase active site
    "CNTF":    ("1CNT", ["1"], ("self", None)),
}
if len(sys.argv) > 1:                               # wrapper: run a subset of the targets
    for g in sys.argv[1:]:
        if g not in CFG:
            sys.exit("unknown target %s (choose from %s)" % (g, ", ".join(CFG)))
    CFG = {g: CFG[g] for g in sys.argv[1:]}

def atom_coords(lines):
    return [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in lines]

summary = {}
for gene, (pid, rec_chains, box) in CFG.items():
    src = os.path.join(PDBS_IN, pid + ".pdb")
    txt = open(src, errors="ignore").read().splitlines()
    # receptor extraction: ATOM records of target chains
    rec_lines = [l for l in txt if l.startswith("ATOM") and l[21] in rec_chains]
    rec_pdb = os.path.join(PDBS, f"{gene}_{pid}_rec.pdb")
    with open(rec_pdb, "w") as f:
        f.write("\n".join(rec_lines) + "\nTER\nEND\n")
    # box atoms
    if box[0] == "het":
        blines = [l for l in txt if l.startswith("HETATM") and l[17:20].strip() == box[1]]
    elif box[0] == "chain":
        blines = [l for l in txt if l.startswith(("ATOM", "HETATM")) and l[21] == box[1]]
    else:
        blines = rec_lines
    co = atom_coords(blines)
    if not co:
        print(gene, pid, "NO BOX ATOMS", box); continue
    xs, ys, zs = zip(*co)
    cx, cy, cz = (max(xs)+min(xs))/2, (max(ys)+min(ys))/2, (max(zs)+min(zs))/2
    sx, sy, sz = (max(xs)-min(xs))+2*PAD, (max(ys)-min(ys))+2*PAD, (max(zs)-min(zs))+2*PAD
    sx = sy = sz = max(sx, sy, sz)  # cubic box like --padding behaviour
    print(f"{gene:8s} {pid} rec_atoms={len(rec_lines)} box_atoms={len(blines)} "
          f"center=({cx:.1f},{cy:.1f},{cz:.1f}) size={sx:.1f}")
    out = os.path.join(D, f"rec_{gene}")
    r = subprocess.run([MK] + ["--read_pdb", rec_pdb, "-o", out,
                        "--box_center", f"{cx:.3f}", f"{cy:.3f}", f"{cz:.3f}",
                        "--box_size", f"{sx:.3f}", f"{sy:.3f}", f"{sz:.3f}",
                        "--default_altloc", "A",
                        "-p", "-v", "-a"], capture_output=True, text=True, timeout=900, env=CLEAN_ENV)
    ok = os.path.exists(out + ".pdbqt")
    nline = sum(1 for _ in open(out + ".pdbqt")) if ok else 0
    print(f"   receptor pdbqt: {ok} ({nline} lines)")
    if not ok:
        print(r.stdout[-1500:], r.stderr[-1500:])
    summary[gene] = dict(pdb=pid, ok=ok, center=[cx, cy, cz], size=[sx, sy, sz],
                         box_source=str(box), rec_atoms=len(rec_lines))
json.dump(summary, open(os.path.join(D, "_receptors.json"), "w"), indent=1)
print("\nsaved _receptors.json ->", D)
