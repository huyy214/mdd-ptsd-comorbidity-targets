"""Quick pre-production check of an equilibrated complex: where is the ligand relative to the
protein, and how does the box compare with the delta-cadinene system?
usage (WSL, in the run dir): python3 lim_ligcheck.py system.gro npt.gro
Ligand atoms = the atoms between the protein (14118 atoms) and the solvent, i.e. the
molecule 'lig_*' in [ molecules ].
"""
import sys
import numpy as np

N_PROT = 14118


def load(path):
    L = open(path).read().splitlines()
    n = int(L[1])
    names = [l[10:15].strip() for l in L[2:2 + n]]     # atom name
    res = [l[5:10].strip() for l in L[2:2 + n]]        # residue name
    xyz = np.array([[float(l[20:28]), float(l[28:36]), float(l[36:44])] for l in L[2:2 + n]])
    box = [float(x) for x in L[2 + n].split()[:3]]
    return names, res, xyz, box


heavy = lambda nm: not (nm[0] == "H" or (len(nm) > 1 and nm[0].isdigit() and nm[1] == "H"))
a = load(sys.argv[1]); b = load(sys.argv[2])
lig_res = [r for r in a[1] if r not in ("SOL", "NA", "CL")][N_PROT:]
lig_res = lig_res[0]
print("ligand residue name:", lig_res, "| atoms:", sum(1 for r in a[1] if r == lig_res))
for tag, (names, res, xyz, box) in (("start (system.gro)", a), ("after 100 ps (npt.gro)", b)):
    lm = np.array([r == lig_res for r in res]); pm = np.array([r not in ("SOL", "NA", "CL") for r in res]) & ~lm
    lh = lm & np.array([heavy(n) for n in names]); ph = pm & np.array([heavy(n) for n in names])
    d = np.sqrt(((xyz[lh][:, None, :] - xyz[ph][None, :, :]) ** 2).sum(-1))
    ca = pm & np.array([n == "CA" for n in names])
    print("%-22s box %.3f x %.3f x %.3f nm | ligand heavy %d | min ligand-protein heavy-atom distance %.3f nm | "
          "ligand centroid rel. to CA centroid %s nm" % (tag, *box, lh.sum(), d.min(),
                                                        np.round(xyz[lh].mean(0) - xyz[ca].mean(0), 3)))
shift = (b[2][np.array([r == lig_res for r in b[1]]) & np.array([heavy(n) for n in b[0]])].mean(0)
         - b[2][np.array([n == "CA" for n in b[0]])].mean(0)) \
        - (a[2][np.array([r == lig_res for r in a[1]]) & np.array([heavy(n) for n in a[0]])].mean(0)
           - a[2][np.array([n == "CA" for n in a[0]])].mean(0))
print("ligand displacement relative to the protein during equilibration: %.3f nm" % np.linalg.norm(shift))
