# 12_docking, script 06: docking controls on SLC12A5 (9RNJ), added for the reviewer response
# (2026-12-09).
# 1) Redocking validation: the co-crystallized ligand of 9RNJ (JUX,
#    N-cyclopropyl-N-(4-methyl-1,3-thiazol-2-yl)-2-[(6-phenylpyridazin-3-yl)sulfanyl]acetamide)
#    is rebuilt with the bond orders of the RCSB chemical-component CIF and the crystal
#    coordinates of chain A, redocked into the paper box, and the best pose is compared with
#    the crystal pose (in-place heavy-atom RMSD).
# 2) Positive controls: the KCC2 enhancers CLP257 and CLP290 (PubChem CIDs 44188931 and
#    44188755, 3D conformers) docked under the same settings.
# Vina parameters are those of script 04 (exhaustiveness 8, seed 20260916, box of
# _receptors.json). Output: results/12_docking/scores_controls.tsv.
# Run from the code/12_docking folder with the Python that has RDKit (D:/ana/python.exe -I).
import csv
import os
import re
import subprocess
import sys
import urllib.request

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

from rdkit import Chem  # noqa: E402

D = P("docking.work_dir") or os.path.join(SCRATCH, "work")
VINA = P("docking.vina_exe")
MKL = P("docking.mk_prepare_ligand_exe")
CPU = (P("docking.vina_cpu") or "").strip()
SEED, EXH = 20260916, 8
CTL = os.path.join(D, "controls")
os.makedirs(CTL, exist_ok=True)
CLEAN_ENV = {k: v for k, v in os.environ.items() if not k.upper().startswith("PYTHON")}

PDB_9RNJ = os.path.join(D, "inputs", "pdbs", "9RNJ.pdb")
REC = os.path.join(D, "rec_SLC12A5.pdbqt")
import json  # noqa: E402

INFO = json.load(open(os.path.join(D, "_receptors.json")))["SLC12A5"]
CX, CY, CZ = INFO["center"]
SX, SY, SZ = INFO["size"]

FETCH = {
    "JUX.cif": "https://files.rcsb.org/ligands/view/JUX.cif",
    "CLP257.sdf": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/44188931/SDF?record_type=3d",
    "CLP290.sdf": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/44188755/SDF?record_type=3d",
}
for name, url in FETCH.items():
    dest = os.path.join(CTL, name)
    if not os.path.exists(dest):
        print("fetching", url)
        urllib.request.urlretrieve(url, dest)


def loop_rows(text, first_col):
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            j = i + 1
            cols = []
            while j < len(lines) and lines[j].strip().startswith("_"):
                cols.append(lines[j].strip())
                j += 1
            if cols and cols[0] == first_col:
                rows, buf = [], ""
                while j < len(lines):
                    s = lines[j].strip()
                    if not s or s.startswith("_") or s == "loop_" or s.startswith("#"):
                        break
                    buf = (buf + " " + s).strip()
                    if buf.count('"') % 2 == 0 and buf.count("'") % 2 == 0:
                        rows.append(re.findall(r'"[^"]*"|\'[^\']*\'|\S+', buf))
                        buf = ""
                    j += 1
                return cols, rows
            i = j
        else:
            i += 1
    raise SystemExit("loop not found: " + first_col)


# ---- rebuild JUX: CIF bond orders + chain-A crystal coordinates -> V2000 MOL -> SDF ----
cif = open(os.path.join(CTL, "JUX.cif"), encoding="utf-8").read()
acols, arows = loop_rows(cif, "_chem_comp_atom.comp_id")
bcols, brows = loop_rows(cif, "_chem_comp_bond.comp_id")
ai = {c: k for k, c in enumerate(acols)}
bi = {c: k for k, c in enumerate(bcols)}
atoms = [(r[ai["_chem_comp_atom.atom_id"]], r[ai["_chem_comp_atom.type_symbol"]]) for r in arows]
bonds = [(r[bi["_chem_comp_bond.atom_id_1"]], r[bi["_chem_comp_bond.atom_id_2"]],
          r[bi["_chem_comp_bond.value_order"]]) for r in brows]

crd = {}
for line in open(PDB_9RNJ):
    if line.startswith("HETATM") and line[17:20].strip() == "JUX" and line[21] == "A" \
            and line[16] in (" ", "A"):
        crd.setdefault(line[12:16].strip(),
                       (float(line[30:38]), float(line[38:46]), float(line[46:54])))

heavy = [(n, e) for n, e in atoms if e != "H"]
assert all(n in crd for n, _ in heavy) and set(crd) <= set(n for n, _ in atoms)
name2i = {n: i for i, (n, _) in enumerate(heavy)}
hbonds = [(a1, a2, bo) for a1, a2, bo in bonds if a1 in name2i and a2 in name2i]
mol_lines = ["JUX crystal pose (9RNJ chain A)", "  RDkit          3D", "",
             "%3d%3d  0  0  0  0  0  0  0  0999 V2000" % (len(heavy), len(hbonds))]
for n, e in heavy:
    x, y, z = crd[n]
    mol_lines.append("%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0" % (x, y, z, e))
ORD = {"SING": "1", "DOUB": "2", "TRIP": "3", "ARO": "4"}
for a1, a2, bo in hbonds:
    mol_lines.append("%3d%3d%3d  0  0  0  0" % (name2i[a1] + 1, name2i[a2] + 1, int(ORD[bo])))
mol_lines.append("M  END")
mol = Chem.MolFromMolBlock("\n".join(mol_lines) + "\n", removeHs=False)
assert mol is not None and mol.GetNumAtoms() == len(heavy)
from rdkit.Chem import rdMolDescriptors  # noqa: E402

assert rdMolDescriptors.CalcMolFormula(Chem.RemoveHs(mol)) == "C19H18N4OS2"
Chem.AssignStereochemistryFrom3D(mol)
mh = Chem.AddHs(mol, addCoords=True)
jux_sdf = os.path.join(CTL, "JUX_crystal.sdf")
Chem.SDWriter(jux_sdf).write(mh)


def meeko(sdf_path, out_pdbqt):
    r = subprocess.run([MKL, "-i", sdf_path, "-o", out_pdbqt], capture_output=True,
                       text=True, timeout=600, env=CLEAN_ENV)
    assert os.path.exists(out_pdbqt), (r.stdout[-800:], r.stderr[-800:])


meeko(jux_sdf, os.path.join(CTL, "JUX.pdbqt"))
for tag in ("CLP257", "CLP290"):
    meeko(os.path.join(CTL, tag + ".sdf"), os.path.join(CTL, tag + ".pdbqt"))


def load_pdbqt_heavy(path):
    models, els, pos = [], [], []
    for line in open(path):
        if line.startswith("MODEL"):
            els, pos = [], []
        elif line.startswith(("ATOM", "HETATM")):
            t = line[77:79].strip() or line.split()[-1]
            el = t[0] if t[0] in "CNOSH" else {"A": "C"}.get(t[0], t[0])
            if el == "H":
                continue
            els.append(el)
            pos.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        elif line.startswith("ENDMDL"):
            models.append((els, pos))
    if pos and not models:
        models.append((els, pos))
    return models


results = []
for tag, role in (("JUX", "co-crystal ligand of 9RNJ (redocking validation)"),
                  ("CLP257", "KCC2 enhancer (positive control)"),
                  ("CLP290", "KCC2 enhancer prodrug (positive control)")):
    out = os.path.join(CTL, "out_SLC12A5_%s.pdbqt" % tag)
    cmd = [VINA, "--receptor", REC, "--ligand", os.path.join(CTL, tag + ".pdbqt"),
           "--center_x", "%.3f" % CX, "--center_y", "%.3f" % CY, "--center_z", "%.3f" % CZ,
           "--size_x", "%.3f" % SX, "--size_y", "%.3f" % SY, "--size_z", "%.3f" % SZ,
           "--exhaustiveness", str(EXH), "--seed", str(SEED), "--out", out]
    if CPU:
        cmd += ["--cpu", CPU]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=7200)
    open(os.path.join(CTL, "vina_SLC12A5_%s.log" % tag), "w").write(
        " ".join(cmd) + "\n\n" + r.stdout + "\n" + r.stderr)
    best = float(re.search(r"^   1\s+(-?\d+\.?\d*)", r.stdout, re.M).group(1))
    rmsd = ""
    if tag == "JUX":
        import numpy as np
        ref = load_pdbqt_heavy(os.path.join(CTL, "JUX.pdbqt"))[0]
        els, pos = load_pdbqt_heavy(out)[0]
        assert els == ref[0]
        d = np.asarray(pos) - np.asarray(ref[1])
        rmsd = "%.2f" % float(np.sqrt((d * d).sum() / len(d)))
    results.append({"ligand": tag, "role": role, "best_affinity_kcal_mol": best,
                    "best_pose_heavy_rmsd_A": rmsd})
    print(tag, best, rmsd, flush=True)

with open(os.path.join(OUT, "scores_controls.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["ligand", "role", "best_affinity_kcal_mol",
                                      "best_pose_heavy_rmsd_A"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(results)
print("saved ->", os.path.join(OUT, "scores_controls.tsv"))
