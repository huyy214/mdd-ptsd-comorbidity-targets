# v7 - follows the rendering style of the previous project.
#   Overview: secondary-structure cartoon (red helices / cyan sheets / grey loops) + magenta ball-and-stick ligand, no surface, no side chains.
#   Pocket: cartoon hidden, all-stick residues within 6 A of the ligand (with hydrogens) + green dashed H-bonds + magenta ligand.
# Run (called by v7_batch.py, parameters via environment variables):
#   V7_POSE=<ligand.pdb> V7_REC=<receptor.pdb> V7_PREFIX=<output prefix>
#   without V7_ROT: only compute and print the 8 candidate views (JSON on the CANDS line), no image.
#   V7_ROT=rx,ry,tx,ty: render with the given view, producing <prefix>_overall.png + <prefix>_pocket.png.
#   V7_PREVIEW=1: 800x600 low-resolution preview only (no pocket image), to compare ligand exposure across views.
#   V7_NOREC=1: no protein in the overview (ligand only), to get the fully-exposed ligand pixel count.
# Note: python blocks inside .pml are silently dropped by this PyMOL build and extra CLI arguments are loaded as files, hence environment variables.
import os, math
from pymol import cmd

PREVIEW = os.environ.get("V7_PREVIEW", "0") == "1"
W, H = (800, 600) if PREVIEW else (1600, 1200)
TILTS = (-40, -20, 0, 20, 40)


def settings():
    # as in the previous project: no shadows / opaque background / orthographic view.
    cmd.reinitialize()
    cmd.bg_color("white")
    cmd.set("ray_shadows", 0)
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 1 if PREVIEW else 2)
    cmd.set("orthoscopic", 1)
    cmd.set("ray_trace_mode", 0)
    cmd.viewport(W, H)


def load_scene(pose, rec):
    cmd.load(pose, "lig")
    cmd.load(rec, "rec")
    cmd.hide("everything")
    # ligand: magenta ball-and-stick; in the overview it is small relative to the protein, enlarge it.
    cmd.show("sticks", "lig")
    cmd.show("spheres", "lig")
    cmd.color("magenta", "lig and elem C")
    cmd.set("stick_radius", 0.22, "lig")
    cmd.set("sphere_scale", 0.45, "lig")


def _cam(pts, v):
    R, o = v[0:9], v[12:15]
    return [[sum(R[3 * i + k] * (p[k] - o[k]) for k in range(3)) for i in range(3)] for p in pts]


def candidates():
    """Enumerate candidate views after principal-axis alignment. Eight base orientations
    (x 0/90/180/270 x y 0/180), keeping the least-occluded one each, ranked by CA count in front of the ligand."""
    cmd.orient("rec", animate=0)
    v0 = cmd.get_view()
    LA = [tuple(a.coord) for a in cmd.get_model("lig").atom]
    L = [sum(p[k] for p in LA) / len(LA) for k in range(3)]
    P = [tuple(a.coord) for a in cmd.get_model("rec and name CA").atom]
    best = {}
    for rx in (0, 90, 180, 270):
        for ry in (0, 180):
            for tx in TILTS:
                for ty in TILTS:
                    rot = (rx, ry, tx, ty)
                    cmd.set_view(v0)
                    for ax, ang in zip("xyxy", rot):
                        cmd.turn(ax, ang)
                    Q = _cam(P, cmd.get_view())
                    ql = _cam([L], cmd.get_view())[0]
                    blk = sum(1 for q in Q if q[2] < ql[2] - 2 and (q[0] - ql[0]) ** 2 + (q[1] - ql[1]) ** 2 < 121)
                    xs = [q[0] for q in Q]
                    ys = [q[1] for q in Q]
                    asp = (max(xs) - min(xs)) / max(max(ys) - min(ys), 1e-6)
                    key = (blk, int(not (1.0 <= asp <= 2.2)), abs(asp - 1.5))
                    if rot[:2] not in best or key < best[rot[:2]][0]:
                        best[rot[:2]] = (key, list(rot))
    cmd.set_view(v0)
    return [list(k) + [r] for k, r in sorted(best.values(), key=lambda kv: kv[0])]


def overall_cartoon():
    cmd.show("cartoon", "rec")
    # secondary-structure colours (as in the previous project): red helices / cyan sheets / grey loops; ss marks on CA, extended by byres.
    cmd.dss("rec")
    cmd.color("red", "byres (rec and name CA and ss H+G+I)")
    cmd.color("cyan", "byres (rec and name CA and ss S+B)")
    cmd.color("gray80", "byres (rec and name CA and ss L+'')")
    return cmd.count_atoms("rec and name CA and ss H+G+I"), cmd.count_atoms("rec and name CA and ss S+B")


def apply_rot(rot, tight):
    """Turn to the given view. tight=False (preview): the camera distance is fixed by the protein bounding sphere -
    PyMOL zoom frames the bounding box of the current orientation, so the scale varies per view; fixing it makes the
    ligand pixel counts comparable across views (exposure = magenta px with protein / ligand only). tight=True: native zoom."""
    cmd.orient("rec", animate=0)
    for ax, ang in zip("xyxy", rot):
        cmd.turn(ax, ang)
    if tight:
        cmd.zoom("rec", buffer=4, animate=0)
        return
    v = list(cmd.get_view())
    P = [tuple(a.coord) for a in cmd.get_model("rec").atom]
    ctr = [sum(p[k] for p in P) / len(P) for k in range(3)]
    rad = max(sum((p[k] - ctr[k]) ** 2 for k in range(3)) ** 0.5 for p in P)
    d = rad * 1.10 / math.tan(math.radians(float(cmd.get("field_of_view"))) / 2)
    v[12:15] = ctr
    v[9:12] = [0.0, 0.0, -d]            # orthographic: visible half-height at the origin plane = d * tan(fov/2)
    v[15], v[16] = d - rad - 10, d + rad + 10
    cmd.set_view(v)


def pocket_view():
    cmd.select("pocket", "byres (rec within 6 of lig)")
    cmd.hide("cartoon", "rec")
    cmd.set("stick_radius", 0.18, "lig")
    cmd.set("sphere_scale", 0.30, "lig")
    cmd.show("sticks", "pocket")
    # pocket residues back to element colours (light-grey C / blue N / red O / yellow S) - the ss colours belong to the overview cartoon only.
    cmd.color("gray80", "pocket and elem C+H")
    cmd.color("blue", "pocket and elem N")
    cmd.color("red", "pocket and elem O")
    cmd.color("yellow", "pocket and elem S")
    cmd.set("stick_radius", 0.15)
    # H-bond dashes in green.  NOTE: mode=2 draws no dashes in this PyMOL build (2026-11-27), so the
    # default mode is used and the labels are hidden instead.  dist() returns the mean distance of
    # the pairs found (0.0 when the hydrocarbon ligand forms no H-bond).
    hb_mean = cmd.dist("hb", "lig and elem O+N", "pocket and elem O+N", cutoff=3.5)
    cmd.hide("labels", "hb")
    cmd.color("green", "hb")
    cmd.zoom("pocket", buffer=4, animate=0)
    return cmd.count_atoms("pocket and name CA"), (1 if hb_mean > 0 else 0)


def shoot(path):
    cmd.ray(W, H)
    cmd.png(path, dpi=300)
    print("RENDERED", path, flush=True)


pose, rec, pre = os.environ["V7_POSE"], os.environ["V7_REC"], os.environ["V7_PREFIX"]
rot = [int(x) for x in os.environ["V7_ROT"].split(",")] if os.environ.get("V7_ROT") else None
norec = os.environ.get("V7_NOREC", "0") == "1"      # ligand only: pixel count of the fully exposed ligand
settings()
load_scene(pose, rec)
if rot is None:
    # compute candidate views only, no image.
    import json
    print("CANDS " + json.dumps(candidates()), flush=True)
    print("V7 DONE", flush=True)
    raise SystemExit(0)
nh, ns = overall_cartoon()
apply_rot(rot, tight=not PREVIEW)
if norec:
    cmd.hide("cartoon", "rec")
print("OVERALL rot=%s ss_CA helix=%d sheet=%d preview=%d ligand_only=%d" % (
    rot, nh, ns, 1 if PREVIEW else 0, 1 if norec else 0), flush=True)
shoot(pre + "_overall.png")
if not (PREVIEW or norec):
    nres, nbul = pocket_view()
    print("POCKET residues=%d hbond_atoms=%d" % (nres, nbul), flush=True)
    shoot(pre + "_pocket.png")
print("V7 DONE", flush=True)
