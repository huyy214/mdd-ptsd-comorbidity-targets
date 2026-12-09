#!/usr/bin/env python3
"""Pocket retention analysis on pre-dumped gro trajectories.

Input files (already produced with trjconv -pbc mol -ur compact -center,
centered on C-alpha):
  lig_traj.gro   — ligand atoms only (39 atoms/frame)
  poc_traj.gro   — pocket residue atoms (335 atoms/frame)

Output: per-frame ligand-centroid vs pocket-centroid distance,
min heavy-atom distance, summary stats.
"""
import math

def read_frames(path):
    lines = open(path).read().splitlines()
    frames, i = [], 0
    while i < len(lines):
        # frame: title, count, atoms..., (box)
        if i + 1 >= len(lines):
            break
        try:
            n = int(lines[i + 1])
        except ValueError:
            break
        coords = []
        for l in lines[i + 2 : i + 2 + n]:
            coords.append((float(l[20:28]), float(l[28:36]), float(l[36:44])))
        frames.append(coords)
        i += n + 3  # title + count + atoms + box
    return frames

lig = read_frames("lig_traj.gro")
poc = read_frames("poc_traj.gro")
print("frames: lig %d, poc %d" % (len(lig), len(poc)))
assert len(lig) == len(poc), "frame count mismatch"

def cen(pts):
    return tuple(sum(p[k] for p in pts) / len(pts) for k in range(3))

dists, mind = [], []
for la, pa in zip(lig, poc):
    lc, pc = cen(la), cen(pa)
    dists.append(math.dist(lc, pc))
    mind.append(min(math.dist(a, b) for a in la for b in pa))

n = len(dists)
print("\n=== ligand-centroid <-> pocket-centroid distance (nm) ===")
print("t=0: %.3f | mean: %.3f | max: %.3f | last: %.3f" %
      (dists[0], sum(dists)/n, max(dists), dists[-1]))
print("=== min heavy-atom distance (nm) ===")
print("mean: %.3f | max: %.3f | last: %.3f" % (sum(mind)/n, max(mind), mind[-1]))

print("\nsampled every 10 ns:")
step = max(1, n // 5)
for i in range(0, n, step):
    print("  t=%5.1f ns   centroid=%.3f nm   min-dist=%.3f nm" %
          (i * 0.1, dists[i], mind[i]))
