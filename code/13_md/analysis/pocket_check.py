#!/usr/bin/env python3
"""Extract ligand + pocket residue coords per frame (PBC-corrected) from md.xtc.

Reads the .gro (has box), the xtc (binary frames), and computes:
  1. ligand centroid vs pocket-residue centroid distance per frame (PBC-aware)
  2. min heavy-atom distance ligand <-> pocket residues per frame

Pure python xtc reading is complex, so we shell out to gmx trjconv to dump
only the ligand + pocket atoms as a .gro-per-frame trajectory, then parse.

Usage: python3 pocket_check.py
"""
import subprocess, sys, math, re

# pocket residues: the 16 residues within 8 A of JUX (from earlier analysis,
# computed on 9RNJ chain A). We select them by residue range from the tpr.
# From the earlier analysis: residues 113-558 range, 16 residues.
# We extract them via gmx select-style make_ndx on resname/resid.
POCKET_RES = []  # filled below by reading npt.gro around ligand

def run(cmd, inp=None):
    return subprocess.run(cmd, input=inp, capture_output=True, text=True).stdout

# 1) find pocket residues: residues with any atom within 0.55 nm of ligand in npt.gro (production start)
lines = open("npt.gro").read().splitlines()
n = int(lines[1])
atoms = []
for i, l in enumerate(lines[2:2+n], 1):
    atoms.append((i, l[5:10].strip(), l[10:15].strip(), int(l[0:5]),
                  float(l[20:28]), float(l[28:36]), float(l[36:44])))
ligand = [a for a in atoms if a[1] == "UNL"]
protein = [a for a in atoms if a[1] != "UNL" and a[1] not in ("SOL","NA","CL")]
box = [float(x) for x in lines[2+n].split()[:3]]

def pbc_mindist(pa, pb, box):
    best = 1e9
    for a in pa:
        for b in pb:
            d = 0.0
            for k in range(3):
                dd = abs(a[4+k] - b[4+k])
                dd = min(dd, box[k]-dd)
                d += dd*dd
            if d < best: best = d
    return math.sqrt(best)

# residues within 0.55 nm of ligand at t=0
from collections import defaultdict
res_atoms = defaultdict(list)
for a in protein:
    res_atoms[(a[3], a[1])].append(a)
pocket_res = []
for key, aa in res_atoms.items():
    # quick screen on centroid
    for a in aa:
        for l in ligand:
            d2 = sum(min(abs(a[4+k]-l[4+k]), box[k]-abs(a[4+k]-l[4+k]))**2 for k in range(3))
            if d2 < 0.55**2:
                pocket_res.append(key)
                break
        else:
            continue
        break
pocket_res = sorted(set(pocket_res))
print("pocket residues at t0 (n=%d): %s" % (len(pocket_res), [r[1]+str(r[0]) for r in pocket_res]))

# 2) per-frame analysis via trjconv output of only these atoms
# build make_ndx input: group = ligand + pocket residues by resid range string
resid_str = " ".join(str(r[0]) for r in pocket_res)
sel = "r " + " ".join(str(r) for r in sorted(set(x[0] for x in pocket_res)))
# ligand group exists in index_lig.ndx as 'ligand' (group 0)
run(["gmx", "make_ndx", "-f", "md.tpr", "-o", "idx_pocket.ndx"], inp=sel + "\nname %d pocket\nq\n" % 0)
# check group numbering from output; simpler: merge ligand+pocket into one group via a new selection
# We'll just output two groups separately: use trjconv with -n idx_pocket.ndx selecting pocket, and ligand group from same file
# Build combined: 'group pocket' should exist; also 'ligand'
out = run(["gmx", "make_ndx", "-f", "md.tpr", "-n", "idx.ndx", "-o", "idx_pocket.ndx"],
          inp="r UNL\n" + sel + "\nq\n")

# dump pocket + ligand coords per frame as gro
run(["gmx", "trjconv", "-f", "md.xtc", "-s", "md.tpr", "-n", "idx.ndx",
     "-o", "pl_traj.gro", "-pbc", "mol", "-ur", "compact", "-center"],
    inp="C-alpha\npocket\n")  # center on CA, output pocket group... need ligand too

# Simpler final approach: output System minus water? too big.
# Instead: two dumps
run(["gmx", "trjconv", "-f", "md.xtc", "-s", "md.tpr", "-n", "idx.ndx",
     "-o", "lig_traj.gro", "-pbc", "mol", "-ur", "compact", "-center"],
    inp="C-alpha\nligand\n")
run(["gmx", "trjconv", "-f", "md.xtc", "-s", "md.tpr", "-n", "idx.ndx",
     "-o", "poc_traj.gro", "-pbc", "mol", "-ur", "compact", "-center"],
    inp="C-alpha\npocket\n")

# 3) parse the two gro trajectories frame by frame
def read_frames(path):
    lines = open(path).read().splitlines()
    i = 2
    frames = []
    while i < len(lines):
        try:
            n = int(lines[i])
        except ValueError:
            break
        at = []
        for l in lines[i+1:i+1+n]:
            at.append((l[5:10].strip(), l[10:15].strip(),
                       float(l[20:28]), float(l[28:36]), float(l[36:44])))
        frames.append((at, lines[i+n] if i+n < len(lines) else ""))
        i += n + 1
    return frames

ligF = read_frames("lig_traj.gro")
pocF = read_frames("poc_traj.gro")
print("frames: lig %d, poc %d" % (len(ligF), len(pocF)))

dists = []
mindists = []
for (la, lb), (pa, pb) in zip(ligF, pocF):
    lc = [sum(a[k] for a in la[2:] if True)/len(la) for k in range(3)]
    pc = [sum(a[k] for a in pa[2:])/len(pa) for k in range(3)]
    dists.append(math.dist(lc, pc))
    md = min(math.dist((a[2],a[3],a[4]), (b[2],b[3],b[4])) for a in la for b in pa)
    mindists.append(md)

n = len(dists)
print("\n=== ligand-centroid to pocket-centroid distance (nm) ===")
print("t=0: %.3f | mean: %.3f | max: %.3f | final frame: %.3f" % (dists[0], sum(dists)/n, max(dists), dists[-1]))
print("=== minimum heavy-atom distance (nm) ===")
print("mean: %.3f | max: %.3f | final frame: %.3f" % (sum(mindists)/n, max(mindists), mindists[-1]))
print("\ncentroid distance sampled every 10 ns:")
for i in range(0, n, max(1, n//5)):
    print("  t=%5.1f ns  d=%.3f nm  min=%.3f nm" % (i*0.1, dists[i], mindists[i]))
