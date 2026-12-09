#!/usr/bin/env python3
"""Per-frame analysis of one 50 ns MD system (run inside WSL, work dir ~/md_fig).

usage: python3 analyze.py [contact_cutoff_nm]      (default 0.50)

Inputs  (written by extract.sh):
    prot_compact.trr / lig_compact.trr   protein-centred, molecules in nearest periodic image
    prot_whole.trr  / lig_whole.trr      molecules made whole, periodic images left as stored
    final_prot.pdb                       residue/atom names for the protein atoms
Outputs (out/):
    frames.tsv                one row per frame (100 ps)
    residue_contacts.tsv      per-residue contact occupancy
    contact_matrix_<cut>.tsv  frame x residue contact matrix (heavy atoms)
    phases.tsv                phase boundaries for the plotting scripts
    summary.json              phase boundaries and headline numbers
    lig_heavy_coords.npy      ligand heavy-atom coordinates (compact)
All distances in nm.  Contacts are between heavy atoms.  No dependency beyond numpy.

Phases
  docked pocket      0 .. t_leave   ends after the last frame in which at least half of the residues
                                   that touch the ligand in the docked pose (t = 0) still touch it
  surface migration  t_leave .. t_res
  final groove       t_res .. end   last stretch in which the ligand centroid stays beyond 85 % of its
                                   late-trajectory (30-50 ns) mean distance to the docked pocket
"""
import json, os, shutil, sys
import numpy as np

C_MAIN = float(sys.argv[1]) if len(sys.argv) > 1 else 0.50   # contact cut-off defining sites, nm
CUTS = tuple(sorted({0.40, 0.50, C_MAIN}))
STABLE = (30.0, 50.0)          # reference window for the plateau level of the pocket distance, ns
OCC = 0.50                     # occupancy threshold for final-site residues
os.makedirs("out", exist_ok=True)


def read_trr(path):
    """Return (times[ps], coords[n_frames][n_atoms][3]) from a GROMACS TRR file."""
    raw = np.fromfile(path, dtype=">i4")
    off, X, T = 0, [], []
    while off < raw.size:
        h = raw[off:off + 21]                        # 84-byte header
        if h[0] != 1993:
            raise RuntimeError("bad TRR magic at byte %d" % (off * 4))
        n = int(h[16])                                # natoms
        i = off + 21 + (int(h[6]) + int(h[7])) // 4   # ir + energies
        i += sum(int(h[k]) for k in range(8, 13)) // 4  # box, vir, pres, top, sym
        nx = int(h[13]) // 4                          # x_size
        X.append(raw[i:i + nx].view(">f4").reshape(n, 3).astype(np.float64))
        i += nx + (int(h[14]) + int(h[15])) // 4      # + velocities + forces
        T.append(float(h[19:20].view(">f4")[0]))
        off = i
    return np.array(T), np.array(X)


def kabsch(P, Q):
    """R, pc, qc with (P - pc) @ R ~= (Q - qc)  (row-vector convention: R = U D Vt)."""
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    D = np.diag([1.0, 1.0, float(np.sign(np.linalg.det(Vt.T @ U.T)))])
    return U @ D @ Vt, pc, qc


def _selftest():
    rng = np.random.default_rng(0); P = rng.normal(size=(12, 3)) * 0.3
    th = 1.1; ax = np.array([0.3, -0.5, 0.81]); ax /= np.linalg.norm(ax)
    K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    Rr = np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K
    Q = P @ Rr + np.array([1.0, -2.0, 0.5])
    R, pc, qc = kabsch(Q, P)
    assert np.sqrt((((Q - pc) @ R - (P - qc)) ** 2).sum(1).mean()) < 1e-12, "kabsch self-test failed"


_selftest()


def rmsd_fit(P, Q):
    """RMSD between P and Q after optimal superposition of P onto Q."""
    R, pc, qc = kabsch(P, Q)
    return np.sqrt((((P - pc) @ R - (Q - qc)) ** 2).sum(1).mean())


def is_hydrogen(name):
    return name[0] == "H" or (len(name) > 1 and name[0].isdigit() and name[1] == "H")


# ------------------------------------------------------------------ inputs
names, resn, resi = [], [], []
for l in open("final_prot.pdb"):
    if l.startswith(("ATOM", "HETATM")):
        names.append(l[12:16].strip()); resn.append(l[17:20].strip()); resi.append(int(l[22:26]))
names, resn, resi = map(np.array, (names, resn, resi))
heavy = np.array([not is_hydrogen(nm) for nm in names])
is_ca = np.array([nm == "CA" for nm in names])
is_bb = np.array([nm in ("N", "CA", "C", "O") for nm in names])   # backbone incl. the unrestrained N, C, O
ures, res_idx = np.unique(resi, return_inverse=True)      # residue index 0..n-1 per protein atom
Tc, Pc = read_trr("prot_compact.trr"); _, Lc = read_trr("lig_compact.trr")
Tw, Pw = read_trr("prot_whole.trr");  _, Lw = read_trr("lig_whole.trr")
assert np.allclose(Tc, Tw) and len(Pc) == len(Lc) == len(Pw) == len(Lw), "frame mismatch"
nf = len(Pc); t_ns = Tc / 1000.0

lnames = [l[12:16].strip() for l in open("final_lig.pdb") if l.startswith(("ATOM", "HETATM"))]
lheavy = np.array([not is_hydrogen(nm) for nm in lnames])
print("frames %d | protein atoms %d (heavy %d, CA %d, residues %d) | ligand atoms %d (heavy %d)"
      % (nf, len(names), heavy.sum(), is_ca.sum(), len(ures), len(lnames), lheavy.sum()))


def lab(r):                       # "LEU204"
    return "%s%d" % (resn[res_idx == r][0], ures[r])


# ------------------------------------------------------------------ per frame
nres = len(ures)
mind = np.zeros(nf); mind_whole = np.zeros(nf)
disp = np.zeros(nf); poc = np.zeros(nf); lrmsd = np.zeros(nf)
mat = {c: np.zeros((nf, nres), dtype=bool) for c in CUTS}
nat = {c: np.zeros(nf, dtype=int) for c in CUTS}
CA0, L0 = Pc[0][is_ca], Lc[0][lheavy]
BB0 = Pc[0][is_bb]
rmsd_ca = np.zeros(nf); rmsd_bb = np.zeros(nf)
# docked pocket = residues with a heavy atom within 0.55 nm of the ligand in the docked pose (t = 0)
d0 = np.sqrt(((L0[:, None, :] - Pc[0][heavy][None, :, :]) ** 2).sum(-1)).min(0)
pocket = np.unique(res_idx[heavy][d0 < 0.55])
poc_centroid = Pc[0][heavy][np.isin(res_idx[heavy], pocket)].mean(0)
for k in range(nf):
    L = Lc[k][lheavy]; P = Pc[k][heavy]; ri = res_idx[heavy]
    d = np.sqrt(((L[:, None, :] - P[None, :, :]) ** 2).sum(-1))   # ligand x protein heavy atoms
    dmin = d.min(0)                                               # nearest ligand atom per protein atom
    mind[k] = dmin.min()
    R, pc, qc = kabsch(Pc[k][is_ca], CA0)                         # superpose on the first frame (C-alpha)
    Lfit = (Lc[k][lheavy] - pc) @ R + qc
    disp[k] = np.linalg.norm(Lfit.mean(0) - L0.mean(0))
    poc[k] = np.linalg.norm(Lfit.mean(0) - poc_centroid)
    lrmsd[k] = rmsd_fit(Lc[k][lheavy], L0)                        # ligand conformation only (own fit)
    rmsd_ca[k] = rmsd_fit(Pc[k][is_ca], CA0)                      # C-alpha (restrained atoms)
    rmsd_bb[k] = rmsd_fit(Pc[k][is_bb], BB0)                      # backbone N, CA, C, O
    mind_whole[k] = np.sqrt(((Lw[k][lheavy][:, None, :] - Pw[k][heavy][None, :, :]) ** 2).sum(-1)).min()
    for c in CUTS:
        hit = dmin < c
        mat[c][k] = np.bincount(ri[hit], minlength=nres) > 0
        nat[c][k] = int(hit.sum())

# ------------------------------------------------------------------ sites and phases
M = mat[C_MAIN]
P0 = np.where(M[0])[0]                          # residues touching the ligand in the docked pose
nP0 = M[:, P0].sum(1)
inA = np.where(nP0 >= int(np.ceil(0.5 * len(P0))))[0]
t_leave = float(t_ns[inA[-1] + 1]) if inA[-1] + 1 < nf else float(t_ns[-1])
late = (t_ns >= STABLE[0]) & (t_ns <= STABLE[1])
lvl = float(poc[late].mean())
below = np.where(poc < 0.85 * lvl)[0]
t_res = 0.0 if not below.size else float(t_ns[below[-1] + 1]) if below[-1] + 1 < nf else float(t_ns[-1])
win = t_ns >= t_res                             # residence phase
occS = M[win].mean(0)
G = np.where(occS >= OCC)[0]                    # final-site residues
nG = M[:, G].sum(1)
contactG = np.where(M[:, G].any(1))[0]
t_first_G = float(t_ns[contactG[0]]) if contactG.size else None
lastP0 = np.where(nP0 > 0)[0]
t_last_P0 = float(t_ns[lastP0[-1]]) if lastP0.size else None

rows = []
for r in range(nres):
    row = dict(resid=int(ures[r]), resname=str(resn[res_idx == r][0]))
    for c in CUTS:
        row["occ_all_%.2f" % c] = float(mat[c][:, r].mean()); row["occ_res_%.2f" % c] = float(mat[c][win, r].mean())
        row["occ_docked_%.2f" % c] = float(mat[c][t_ns <= t_leave, r].mean())
    row["site"] = "both" if r in G and r in P0 else "final" if r in G else "docked" if r in P0 else "other"
    rows.append(row)
keep = [x for x in rows if x["site"] != "other" or x["occ_all_%.2f" % C_MAIN] > 0]
order = {"final": 0, "both": 1, "docked": 2, "other": 3}
keep.sort(key=lambda x: (order[x["site"]], -x["occ_res_%.2f" % C_MAIN]))

# ------------------------------------------------------------------ outputs
cols = ["t_ns", "rmsd_ca_nm", "rmsd_backbone_nm", "lig_rmsd_internal_nm", "lig_displacement_nm",
        "dist_to_docked_pocket_nm", "min_dist_to_protein_nm", "min_dist_no_pbc_nm"]
with open("out/frames.tsv", "w") as f:
    f.write("\t".join(cols + ["n_atom_contacts_%.2f" % c for c in CUTS] +
                      ["n_res_contacts_%.2f" % c for c in CUTS] + ["n_final_site_residues"]) + "\n")
    for k in range(nf):
        f.write("\t".join(["%.1f" % t_ns[k], "%.5f" % rmsd_ca[k], "%.5f" % rmsd_bb[k], "%.4f" % lrmsd[k],
                           "%.4f" % disp[k], "%.4f" % poc[k], "%.4f" % mind[k], "%.4f" % mind_whole[k]] +
                          ["%d" % nat[c][k] for c in CUTS] + ["%d" % mat[c][k].sum() for c in CUTS] +
                          ["%d" % nG[k]]) + "\n")
keys = ["resid", "resname", "site"] + ["occ_%s_%.2f" % (w_, c) for c in CUTS for w_ in ("all", "docked", "res")]
with open("out/residue_contacts.tsv", "w") as f:
    f.write("\t".join(keys) + "\n")
    for x in keep:
        f.write("\t".join(str(x[k]) if k in ("resid", "resname", "site") else "%.3f" % x[k] for k in keys) + "\n")
for c in CUTS:
    with open("out/contact_matrix_%.2f.tsv" % c, "w") as f:
        f.write("t_ns\t" + "\t".join(lab(r) for r in range(nres)) + "\n")
        for k in range(nf):
            f.write("%.1f\t" % t_ns[k] + "\t".join("1" if v else "0" for v in mat[c][k]) + "\n")
with open("out/phases.tsv", "w") as f:
    f.write("phase\tt_start_ns\tt_end_ns\n")
    f.write("docked_pocket\t0\t%.1f\n" % t_leave)
    f.write("surface_migration\t%.1f\t%.1f\n" % (t_leave, t_res))
    f.write("final_groove\t%.1f\t%.1f\n" % (t_res, t_ns[-1]))
np.save("out/lig_heavy_coords.npy", np.array([Lc[k][lheavy] for k in range(nf)]))
for fn in ("final_lig.pdb", "final_prot.pdb", "t0_lig.pdb"):
    shutil.copy(fn, "out/" + fn)

summ = dict(contact_cutoff_nm=C_MAIN, occupancy_threshold=OCC, plateau_reference_window_ns=STABLE, frames=nf,
            docked_pocket_residues=[lab(r) for r in pocket],
            docked_pose_contact_residues=[lab(r) for r in P0],
            final_site_residues=[lab(r) for r in G],
            final_site_occupancy={lab(r): round(float(occS[r]), 3) for r in G},
            t_docked_phase_end_ns=t_leave, t_first_final_site_contact_ns=t_first_G, t_residence_from_ns=t_res,
            t_last_docked_pose_contact_ns=t_last_P0, pocket_distance_plateau_nm=round(lvl, 3),
            min_dist_nm=dict(min=round(float(mind.min()), 4), max=round(float(mind.max()), 4),
                             mean=round(float(mind.mean()), 4)),
            min_dist_no_pbc_nm=dict(min=round(float(mind_whole.min()), 4), max=round(float(mind_whole.max()), 4),
                                    n_frames_over_1nm=int((mind_whole > 1.0).sum())),
            dist_to_pocket_nm=dict(t0=round(float(poc[0]), 3), residence_mean=round(float(poc[win].mean()), 3),
                                   residence_sd=round(float(poc[win].std()), 3), max=round(float(poc.max()), 3)),
            lig_rmsd_internal_nm=dict(max=round(float(lrmsd.max()), 3), mean=round(float(lrmsd.mean()), 3)),
            rmsd_ca_nm=dict(min=round(float(rmsd_ca.min()), 4), mean=round(float(rmsd_ca.mean()), 4),
                            max=round(float(rmsd_ca.max()), 4)),
            rmsd_backbone_nm=dict(min=round(float(rmsd_bb.min()), 4), mean=round(float(rmsd_bb.mean()), 4),
                                  max=round(float(rmsd_bb.max()), 4)),
            n_res_contacts=dict(min=int(M.sum(1).min()), max=int(M.sum(1).max()),
                                docked_mean=round(float(M[t_ns <= t_leave].sum(1).mean()), 2),
                                residence_mean=round(float(M[win].sum(1).mean()), 2)))
json.dump(summ, open("out/summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))

print("\nresidues with >= %.0f%% occupancy per phase (heavy-atom contact < %.2f nm):" % (OCC * 100, C_MAIN))
for name, lo, hi in (("docked pocket", 0.0, t_leave), ("migration", t_leave, t_res), ("groove", t_res, t_ns[-1])):
    w = (t_ns >= lo - 1e-9) & (t_ns < hi + 1e-9) if name != "groove" else (t_ns >= lo - 1e-9)
    o = M[w].mean(0); rr = np.where(o >= OCC)[0]
    print("%-14s %4.1f-%4.1f ns: %s" % (name, lo, hi, ", ".join("%s(%.2f)" % (lab(r), o[r]) for r in rr) or "-"))
print("\nevery 2 ns:   t   rmsd_int  disp    poc    mind   nres  nG   nP0")
for k in range(0, nf, 20):
    print("            %4.0f   %.3f    %.2f   %.2f   %.3f   %2d   %2d   %2d"
          % (t_ns[k], lrmsd[k], disp[k], poc[k], mind[k], M[k].sum(), nG[k], nP0[k]))
