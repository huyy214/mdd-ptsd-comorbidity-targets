# NEWLY WRITTEN for the repository (2026-12-08).
# Compares the re-run docking scores (results/12_docking/scores_all_targets.tsv) with the values
# printed in the paper (Results 3.7, paragraph P75, and Fig 5E), optionally with the archived
# score table of the original run (docking.original_scores), and reports where the best poses
# sit relative to the co-crystal ligand JUX. It only reads files; nothing is docked here.
# Run from the code/12_docking folder:
#     D:/ana/envs/docking/python.exe -I 05_compare_paper.py
# Outputs (results/12_docking/):
#     docking_scores_vs_paper.tsv   one row per compound
#     docking_run_summary.json      settings, software versions and box geometry of the re-run
import json
import os
import subprocess
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

D = P("docking.work_dir") or SCRATCH
TARGET = "SLC12A5"                      # the only receptor shown in the paper (Fig 5E)

# tag -> (label of Fig 5E, content % from Table S12, PubChem CID of the SDF, CAS number)
COMPOUNDS = {
    "limonene":    ("(+)-Limonene", 34.3, 440917,  "5989-27-5"),
    "a-pinene":    ("\u03b1-Pinene", 22.2, 82227,   "7785-70-8"),
    "germacreneD": ("Germacrene D", 4.2, 5317570,  "23986-74-5"),
    "myrcene":     ("Myrcene", 4.1, 31253,         "123-35-3"),
    "cyclofenchene": ("Cyclofenchene", 3.9, 79022, "488-97-1"),
    "d-cadinene":  ("\u03b4-Cadinene", 3.8, 441005, "483-76-1"),
    "d-cadinol":   ("\u03b4-Cadinol", 2.9, 3084311, "19435-97-3"),
    "b-pinene":    ("\u03b2-Pinene", 2.1, 440967,  "18172-67-3"),
}
# values printed in Fig 5E (Fig5_E_dockstrip.R) and, for three compounds, in the text of Results 3.7
PAPER = {"d-cadinene": -6.79, "d-cadinol": -6.41, "myrcene": -5.53, "cyclofenchene": -5.42,
         "b-pinene": -5.33, "a-pinene": -5.30, "limonene": -5.29, "germacreneD": -4.05}
PAD = 5.0                              # margin of the box described in Methods 2.10


def read_scores(path):
    rows = {}
    with open(path, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == TARGET:
                rows[f[2]] = float(f[3])
    return rows


def read_pdbqt_models(path):
    models, cur = [], None
    for line in open(path):
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("REMARK VINA RESULT") and cur is not None:
            cur.append(("E", float(line.split()[3])))
        elif line.startswith(("ATOM", "HETATM")) and cur is not None:
            cur.append(("X", (float(line[30:38]), float(line[38:46]), float(line[46:54])), line[77:79].strip()))
        elif line.startswith("ENDMDL"):
            models.append(cur)
            cur = None
    return models


def centroid(co):
    return [sum(c[i] for c in co) / len(co) for i in range(3)]


def dist(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


rerun = read_scores(os.path.join(OUT, "scores_all_targets.tsv"))
orig_path = (P("docking.original_scores") or "").strip()
orig = read_scores(orig_path) if orig_path and os.path.exists(orig_path) else {}

# co-crystal ligand JUX in the receptor structure, per chain
recs = json.load(open(os.path.join(D, "_receptors.json")))
pdb = os.path.join(D, "inputs", "pdbs", recs[TARGET]["pdb"] + ".pdb")
jux = {}
for line in open(pdb, errors="ignore"):
    if line.startswith("HETATM") and line[17:20].strip() == "JUX":
        jux.setdefault(line[21], []).append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
jux_a = jux["A"]
cen_a = centroid(jux_a)
ext_a = [(min(c[i] for c in jux_a), max(c[i] for c in jux_a)) for i in range(3)]
cen_all = centroid([c for ch in jux for c in jux[ch]])
ext_all = [(min(c[i] for ch in jux for c in jux[ch]), max(c[i] for ch in jux for c in jux[ch])) for i in range(3)]

rows = []
for tag, (label, content, cid, cas) in COMPOUNDS.items():
    v = rerun.get(tag)
    models = read_pdbqt_models(os.path.join(D, f"out_{TARGET}_{tag}.pdbqt"))
    m = models[0]
    pose = [x[1] for x in m if x[0] == "X" and x[2] != "HD"]      # heavy atoms of the best mode
    e_pose = [x[1] for x in m if x[0] == "E"][0]
    cen_p = centroid(pose)
    d_a = dist(cen_p, cen_a)
    d_min = min(dist(p, j) for p in pose for j in jux_a)
    inside = all(ext_a[i][0] - PAD <= p[i] <= ext_a[i][1] + PAD for p in pose for i in range(3))
    paper = PAPER[tag]
    rows.append(dict(ligand=tag, fig5e_label=label, pubchem_cid=cid, cas=cas, content_pct=content,
                     best_affinity_rerun=v, best_affinity_rerun_posefile=e_pose,
                     best_affinity_original_run=orig.get(tag), paper_fig5E=paper,
                     match="MATCH" if v is not None and "%.2f" % v == "%.2f" % paper else "MISMATCH",
                     match_original=("MATCH" if tag in orig and v == orig[tag] else ("MISMATCH" if tag in orig else "NA")),
                     pose_centroid_dist_JUX_chainA=round(d_a, 1),
                     pose_min_heavy_atom_dist_JUX_chainA=round(d_min, 1),
                     pose_inside_JUX_chainA_envelope_plus_5A="yes" if inside else "no",
                     n_models=len(models)))

order = ["ligand", "fig5e_label", "pubchem_cid", "cas", "content_pct", "best_affinity_rerun",
         "best_affinity_rerun_posefile", "best_affinity_original_run", "paper_fig5E", "match",
         "match_original", "pose_centroid_dist_JUX_chainA", "pose_min_heavy_atom_dist_JUX_chainA",
         "pose_inside_JUX_chainA_envelope_plus_5A", "n_models"]
with open(os.path.join(OUT, "docking_scores_vs_paper.tsv"), "w", encoding="utf-8", newline="\n") as fh:
    fh.write("\t".join(order) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[k]) for k in order) + "\n")

# ---- console report -------------------------------------------------------
print("Re-run docking scores vs paper (%s, kcal/mol)" % TARGET)
for r in rows:
    print("  %-20s rerun %7s  original %7s  paper %6.2f  %s %s" % (
        r["fig5e_label"], r["best_affinity_rerun"], r["best_affinity_original_run"], r["paper_fig5E"],
        r["match"], r["match_original"]))
vals = [r["best_affinity_rerun"] for r in rows if r["best_affinity_rerun"] is not None]
lo = min(rows, key=lambda r: r["best_affinity_rerun"])
hi = max(rows, key=lambda r: r["best_affinity_rerun"])
second = sorted(rows, key=lambda r: r["best_affinity_rerun"])[1]
print("  range %.2f to %.2f (paper: -4.05 to -6.79)" % (hi["best_affinity_rerun"], lo["best_affinity_rerun"]))
print("  lowest: %s (paper: delta-cadinene); second: %s (paper: delta-cadinol); highest: %s (paper: germacrene D)"
      % (lo["fig5e_label"], second["fig5e_label"], hi["fig5e_label"]))
print("Best poses relative to the JUX molecule of chain A (heavy atoms, centroid distance / minimum atom distance):")
for r in sorted(rows, key=lambda r: r["pose_centroid_dist_JUX_chainA"]):
    print("  %-20s %5.1f A  %5.1f A   inside JUX envelope + 5 A: %s" % (
        r["fig5e_label"], r["pose_centroid_dist_JUX_chainA"], r["pose_min_heavy_atom_dist_JUX_chainA"],
        r["pose_inside_JUX_chainA_envelope_plus_5A"]))

# ---- run summary ----------------------------------------------------------
info = recs[TARGET]
cx, cy, cz = info["center"]
sx, sy, sz = info["size"]
ext_size = [b - a for a, b in ext_all]
try:
    import meeko
    meeko_version = meeko.__version__
except Exception:
    meeko_version = "not importable with this Python"
try:
    vina_version = subprocess.run([P("docking.vina_exe"), "--version"], capture_output=True, text=True,
                                  timeout=60).stdout.strip()
except Exception as e:
    vina_version = "vina not runnable: %s" % e
summary = dict(
    receptor_gene=TARGET, pdb_id=info["pdb"], receptor_chains=["A"],
    receptor_atoms_in_pdb=info["rec_atoms"], receptor_pdbqt_lines=sum(1 for _ in open(os.path.join(D, f"rec_{TARGET}.pdbqt"))),
    software=dict(vina=vina_version, meeko=meeko_version),
    ligand_source="PubChem 3D SDF (https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/<CAS>/SDF?record_type=3d)",
    ligand_preparation="mk_prepare_ligand -i <tag>.sdf -o <tag>.pdbqt (meeko defaults: Gasteiger charges, non-polar H merged)",
    receptor_preparation="ATOM records of chain A -> mk_prepare_receptor --read_pdb -p -v -a --default_altloc A",
    exhaustiveness=8, seed=20260916,
    cpu=(P("docking.vina_cpu") or "Vina default (all CPUs)"),
    box_as_run=dict(center=[round(cx, 4), round(cy, 4), round(cz, 4)], size=[round(sx, 3), round(sy, 3), round(sz, 3)],
                    volume_A3=round(sx * sy * sz), box_atoms=52,
                    box_source="HETATM named JUX in all chains (A and B) of 9RNJ, padding 5 A, cube of the longest edge"),
    box_described_in_methods=dict(
        what="JUX site of chain A, ligand envelope + 5 A",
        jux_chainA_centroid=[round(c, 3) for c in cen_a],
        jux_chainA_extent_A=[round(b - a, 3) for a, b in ext_a],
        rectangular_size_A=[round(b - a + 2 * PAD, 3) for a, b in ext_a],
        rectangular_volume_A3=round((ext_a[0][1] - ext_a[0][0] + 2 * PAD) * (ext_a[1][1] - ext_a[1][0] + 2 * PAD)
                                    * (ext_a[2][1] - ext_a[2][0] + 2 * PAD))),
    jux_in_chains=sorted(jux), jux_atoms_per_chain={k: len(v) for k, v in jux.items()},
    jux_extent_all_chains_A=[round(b - a, 3) for a, b in ext_all],
    distance_box_centre_to_JUX_chainA_centroid_A=round(dist([cx, cy, cz], cen_a), 2),
    distance_JUX_chainA_to_JUX_chainB_centroid_A=round(dist(cen_a, centroid(jux["B"])), 2) if "B" in jux else None,
)
with open(os.path.join(OUT, "docking_run_summary.json"), "w", encoding="utf-8") as fh:
    json.dump(summary, fh, indent=1)
print("\nBox as run:    centre %s, cube of %.3f A (%d A^3)" % (summary["box_as_run"]["center"], sx, summary["box_as_run"]["volume_A3"]))
print("Box (Methods): JUX chain A extent %s + 5 A -> %s A (%d A^3)" % (
    summary["box_described_in_methods"]["jux_chainA_extent_A"],
    summary["box_described_in_methods"]["rectangular_size_A"],
    summary["box_described_in_methods"]["rectangular_volume_A3"]))
print("Distance box centre -> JUX chain A centroid: %.2f A" % summary["distance_box_centre_to_JUX_chainA_centroid_A"])
print("software:", summary["software"])
print("\nwritten:", os.path.join(OUT, "docking_scores_vs_paper.tsv"), "and docking_run_summary.json")
