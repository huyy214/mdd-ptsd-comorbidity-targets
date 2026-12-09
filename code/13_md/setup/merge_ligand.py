#!/usr/bin/env python3
"""Merge a protein .gro with an acpype ligand .gro and patch topol.top.

GROMACS .gro columns (1-based): resid 1-5, resname 6-10, atomname 11-15,
atomnum 16-20, x 21-28, y 29-36, z 37-44, then optional velocities.
"""
import sys, os, re

prot_gro, lig_gro, top, lig_itp, out_gro, out_top = sys.argv[1:7]


def read_gro(path):
    lines = open(path).read().splitlines()
    n = int(lines[1])
    return lines[2:2 + n], lines[2 + n]


pa, box = read_gro(prot_gro)
la, _ = read_gro(lig_gro)

maxres = max(int(l[0:5]) for l in pa)
lig_res = maxres + 1

merged = list(pa)
for l in la:
    aname = l[10:15].strip().rjust(5)
    xyz = l[20:44]
    merged.append("%5d%-5s%5s%5d%-24s" % (lig_res, "UNL", aname, 0, xyz))

with open(out_gro, "w") as f:
    f.write("SLC12A5 + ligand\n%5d\n" % len(merged))
    for i, l in enumerate(merged, 1):
        f.write("%-15s%5d%-24s\n" % (l[:15], i, l[20:44]))
    f.write(box + "\n")

# ---- patch topology ----
t = open(top).read()
inc = '#include "%s"' % os.path.relpath(lig_itp, os.path.dirname(os.path.abspath(out_top)))
if inc not in t:
    m = re.search(r'^#include ".*forcefield\.itp"\s*$', t, re.M)
    pos = m.end() if m else 0
    t = t[:pos] + "\n" + inc + "\n" + t[pos:]

# acpype names the moleculetype after the -b basename, not the residue name
mt = re.search(r'\[\s*moleculetype\s*\]\s*\n\s*;.*\n\s*(\S+)', open(lig_itp).read())
mol_name = mt.group(1) if mt else "UNL"
if mol_name not in t.split("[ molecules ]")[1]:
    t = t.rstrip() + "\n%-20s 1\n" % mol_name
open(out_top, "w").write(t)

print("merged %d protein + %d ligand atoms -> %s" % (len(pa), len(la), out_gro))
