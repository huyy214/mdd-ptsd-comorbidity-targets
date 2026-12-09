# Fig5-F3 render: binding mode of the ligand in the last frame of the 50 ns MD run.
# Style = pocket view of the docking panels (v7_render.py pocket_view): cartoon hidden,
#   residues within 5 A of the ligand heavy atoms as sticks (C/H gray80, N blue, O red, S yellow),
#   ligand magenta sticks + spheres (no hydrogens, as in the docking panels).
# Run (cwd = this folder):
#   C:/gpa_run/pymolenv/python.exe -m pymol -cq F3_render.py
# Outputs (render/):
#   F3_pocket.png    binding site at 50 ns (for the board)
#   F3_overview.png  whole transporter with the docked pose (0 ns, dark green) and the MD pose
#                    (50 ns, magenta); supplementary candidate
# Parameters go through environment variables (extra command-line args are loaded as files by PyMOL):
#   F3_CUT    contact cut-off for pocket residues in A (default 5)
#   F3_DASH   1 = draw grey dashes for ligand C - residue C pairs closer than F3_DASHD (default 0)
#   F3_DASHD  dash cut-off in A (default 4.2)
#   F3_ASP    target width/height of the pocket picture (default 1.94 = 56.3 x 29 mm board slot)
import os, math
from pymol import cmd

DAT = os.environ.get("F3_DAT", "data")     # analysis data dir (frames, PDBs); set F3_DAT
OUT = os.environ.get("F3_OUT", "render")   # output folder; set F3_OUT
TAG = os.environ.get("F3_TAG", "F3")                             # output file prefix
CUT = float(os.environ.get("F3_CUT", "5"))
DASH = os.environ.get("F3_DASH", "0") == "1"
DASHD = float(os.environ.get("F3_DASHD", "4.2"))
TASP = float(os.environ.get("F3_ASP", "1.94"))
os.makedirs(OUT, exist_ok=True)


def settings(w, h):
    # same renderer settings as the docking renders (v7_render.py)
    cmd.reinitialize()
    cmd.bg_color("white")
    cmd.set("ray_shadows", 0)
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("orthoscopic", 1)
    cmd.set("ray_trace_mode", 0)
    cmd.viewport(w, h)


def load_lig(path, obj, colour, stick=0.18, sphere=0.30):
    cmd.load(path, obj)
    cmd.show("sticks", obj)
    cmd.show("spheres", obj)
    cmd.hide("everything", "%s and elem H" % obj)
    cmd.color(colour, "%s and elem C" % obj)
    cmd.set("stick_radius", stick, obj)
    cmd.set("sphere_scale", sphere, obj)


def _cam(pts, v):
    """World -> camera coordinates (A) for an orthoscopic view (z smaller = nearer the camera)."""
    R, o = v[0:9], v[12:15]
    return [[sum(R[3 * i + k] * (p[k] - o[k]) for k in range(3)) for i in range(3)] for p in pts]


def occlusion(L, P, rad):
    return sum(1 for l in L for p in P
               if p[2] < l[2] - 1.0 and (p[0] - l[0]) ** 2 + (p[1] - l[1]) ** 2 < rad * rad)


def best_view(sel_lig, sel_occ, frame, rad=2.4, tasp=TASP):
    """Enumerate views built from the principal-axis frames of <frame> (each axis towards the
    camera x 4 in-plane spins x 9 small tilts).  Keep the view in which fewest <sel_lig> heavy
    atoms have a <sel_occ> heavy atom in front of them; ties go to the aspect ratio closest to the slot."""
    cmd.orient(frame, animate=0)
    v0 = cmd.get_view()
    LH = [tuple(a.coord) for a in cmd.get_model("%s and not elem H" % sel_lig).atom]
    PH = [tuple(a.coord) for a in cmd.get_model("%s and not elem H" % sel_occ).atom]
    bases = [[], [("y", 90)], [("y", 270)], [("x", 90)], [("x", 270)]]
    best = None
    for base in bases:
        for rz in (0, 90, 180, 270):
            for tx in (-30, 0, 30):
                for ty in (-30, 0, 30):
                    cmd.set_view(v0)
                    for ax, ang in base + [("z", rz), ("x", tx), ("y", ty)]:
                        if ang:
                            cmd.turn(ax, ang)
                    v = cmd.get_view()
                    L, P = _cam(LH, v), _cam(PH, v)
                    xs = [p[0] for p in P]; ys = [p[1] for p in P]
                    asp = (max(xs) - min(xs)) / max(max(ys) - min(ys), 1e-6)
                    key = (occlusion(L, P, rad), round(abs(math.log(max(asp, 1e-6) / tasp)), 2))
                    if best is None or key < best[0]:
                        best = (key, list(v), asp)
    cmd.set_view(best[1])
    print("VIEW occlusions=%d aspect=%.2f" % (best[0][0], best[2]), flush=True)


def pocket(out, W=3200):
    H = int(round(W / TASP))          # canvas follows the board slot aspect (F3_ASP)
    settings(W, H)
    cmd.load("%s/final_prot.pdb" % DAT, "rec")
    load_lig("%s/final_lig.pdb" % DAT, "lig", "magenta")
    cmd.hide("everything", "rec")
    # same contact criterion as the occupancy bars: heavy atoms closer than CUT
    cmd.select("pocket", "byres ((rec and not elem H) within %s of (lig and not elem H))" % CUT)
    cmd.show("sticks", "pocket")
    cmd.color("gray80", "pocket and elem C+H")
    cmd.color("blue", "pocket and elem N")
    cmd.color("red", "pocket and elem O")
    cmd.color("yellow", "pocket and elem S")
    cmd.set("stick_radius", 0.15, "pocket")
    if DASH:
        # carbon-carbon contacts as dashes.  NOTE: mode=2 switches the dashes off in this PyMOL
        # build, so the default mode is used and the labels are hidden instead.
        mean = cmd.dist("vdw", "lig and elem C", "pocket and elem C", cutoff=DASHD)
        cmd.hide("labels", "vdw")
        cmd.color("gray50", "vdw")
        cmd.set("dash_radius", 0.05, "vdw")
        cmd.set("dash_gap", 0.28, "vdw")
        cmd.set("dash_length", 0.28, "vdw")
        print("POCKET dashes (<%.1f A), mean distance %.2f A" % (DASHD, mean), flush=True)
    best_view("lig", "pocket", "pocket")
    cmd.zoom("pocket", buffer=1.5, complete=1, animate=0)
    cmd.png(out, dpi=300)
    print("POCKET residues=%d cut=%.1f -> %s" % (cmd.count_atoms("pocket and name CA"), CUT, out), flush=True)


def overview(out, W=5200, H=4000):
    """Whole transporter (cartoon as in the docking overview renders) with the docked pose (0 ns)
    in dark green and the MD pose at 50 ns in magenta; view chosen so that both ligands are exposed."""
    settings(W, H)
    cmd.set("depth_cue", 0)
    cmd.set("ray_trace_fog", 0)
    cmd.load("%s/final_prot.pdb" % DAT, "rec")
    cmd.show("cartoon", "rec")
    cmd.dss("rec")
    cmd.color("red", "byres (rec and name CA and ss H+G+I)")
    cmd.color("cyan", "byres (rec and name CA and ss S+B)")
    cmd.color("gray80", "byres (rec and name CA and ss L+'')")
    load_lig("%s/t0_lig.pdb" % DAT, "lig0", "splitpea", 0.22, 0.45)     # dark green (teal family)
    load_lig("%s/final_lig.pdb" % DAT, "lig50", "magenta", 0.22, 0.45)
    best_view("lig0 or lig50", "rec and name CA", "rec", rad=6.0, tasp=1.33)
    cmd.zoom("rec", buffer=2, complete=1, animate=0)
    cmd.png(out, dpi=300)
    print("OVERVIEW -> %s" % out, flush=True)


ONLY = os.environ.get("F3_ONLY", "all")
if ONLY in ("all", "pocket"):
    pocket("%s/%s_pocket.png" % (OUT, TAG))
if ONLY in ("all", "overview"):
    overview("%s/%s_overview.png" % (OUT, TAG))
print("F3 DONE", flush=True)
