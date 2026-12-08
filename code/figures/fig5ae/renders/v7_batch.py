# v7 batch rendering (style of the previous project) - includes cleaning; one command runs all combinations.
# Style: overview = red helices / cyan sheets / grey loops cartoon + magenta ball-and-stick ligand, no surface;
#       pocket = no cartoon, all-stick residues within 6 A of the ligand (with hydrogens) + green dashed H-bonds + magenta ligand.
#
# Usage (a python with numpy + PIL, e.g. the docking environment):
#   python v7_batch.py                      # 10 targets x (8 compounds + risperidone control) = 90 combinations
#   python v7_batch.py SLC12A5 DRD2         # all ligands of the given targets
#   python v7_batch.py SLC12A5:d-cadinene   # a single combination
#   add --force to redo existing combinations; by default they are skipped (re-run after an interruption to resume)
#   run_v7_all.bat does the same on Windows.
#
# Each combination produces two images (written to OUT):
#   <target>_<ligand>_overall_c.png  overview (white margins cropped)   <target>_<ligand>_pocket_c.png  pocket (cropped)
#   the files without _c are the raw 1600x1200 renders; manifest.tsv records ligand pixels, exposure fraction and the chosen view per combination.
# About 10-20 s per combination, 15-30 minutes for all 90.
import os, subprocess, sys, time, json
import numpy as np
from PIL import Image

PYMOL_PY = "C:/gpa_run/pymolenv/python.exe"      # the PyMOL interpreter used for rendering
WORK_PY = "D:/ana/envs/docking/python.exe"       # pdbqt cleaning (any python with numpy/PIL works)
DOCK = "C:/gpa_run/docking"
HERE = os.path.join(DOCK, "render")
RECDIR = "D:/docking_results"   # set to the folder holding rec_<target>.pdbqt and the pose pdbqt files
OUT = "render_v7_out"           # output folder
TMP = os.path.join(HERE, "batch", "v7")          # PyMOL reads/writes ASCII paths only
PDB = os.path.join(TMP, "pdb")

LIGANDS = ["limonene", "a-pinene", "b-pinene", "myrcene", "cyclofenchene",
           "germacreneD", "d-cadinene", "d-cadinol", "risperidone"]
TARGETS = ["CD40", "SLC12A5", "DRD2", "TRAF3", "LRFN5", "TMEM106B", "BAG5", "B3GLCT", "CNTF", "MED19"]
GOOD_FRAC = 0.85      # stop trying other views once the ligand exposure in the overview reaches 85%


def paths(target, lig):
    """Locations of the pose and receptor pdbqt. DRD2 was docked in a separate first round, its file names carry no target."""
    if target == "DRD2":
        return os.path.join(DOCK, "out_%s.pdbqt" % lig), os.path.join(DOCK, "drd2_6cm4.pdbqt")
    return (os.path.join(DOCK, "out_%s_%s.pdbqt" % (target, lig)),
            os.path.join(RECDIR, "rec_%s.pdbqt" % target))


def clean(src, dst, sort):
    if os.path.exists(dst):
        return True
    r = subprocess.run([WORK_PY, os.path.join(HERE, "_clean_pose.py"), src, dst] + (["--sort"] if sort else []),
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    if r.returncode:
        print("   cleaning failed", src, r.stderr[-300:], flush=True)
    return r.returncode == 0


def run_pymol(pose, rec, pre, rot=None, preview=False, norec=False):
    """One PyMOL call. Without rot it only returns the candidate views; otherwise it renders."""
    env = dict(os.environ, V7_POSE=pose, V7_REC=rec, V7_PREFIX=pre,
               V7_ROT=",".join(str(x) for x in rot) if rot else "",
               V7_PREVIEW="1" if preview else "0", V7_NOREC="1" if norec else "0")
    r = subprocess.run([PYMOL_PY, "-m", "pymol", "-cq", "v7_render.py"], cwd=HERE, env=env,
                       capture_output=True, text=True, errors="replace")
    out = r.stdout.splitlines()
    cands = next((json.loads(l[6:]) for l in out if l.startswith("CANDS ")), None)
    info = " | ".join(l for l in out if l.startswith(("OVERALL", "POCKET")))
    return cands, info, (r.stderr.strip().splitlines()[-1] if r.returncode else "")


def load(path):
    return np.asarray(Image.open(path).convert("RGB")).astype(float) / 255


def magenta_px(a):
    r, g, b = a[..., 0], a[..., 1], a[..., 2]
    return int(((r > 0.35) & (b > 0.35) & (g < 0.6 * np.minimum(r, b))).sum())


def crop(src, dst, pad=0.06):
    a = load(src)
    ys, xs = np.where(a.min(axis=2) < 0.97)
    H, W = a.shape[:2]
    m = int(pad * max(H, W))
    Image.open(src).convert("RGB").crop(
        (max(xs.min() - m, 0), max(ys.min() - m, 0), min(xs.max() + m, W), min(ys.max() + m, H))).save(dst)


def main():
    force = "--force" in sys.argv
    sel = [a for a in sys.argv[1:] if not a.startswith("--")]
    combos = []
    for t in (sel or TARGETS):
        if ":" in t:
            ti, li = t.split(":", 1)
            combos.append((ti.upper(), li))
        else:
            combos += [(t.upper(), l) for l in LIGANDS]
    for d in (OUT, TMP, PDB):
        os.makedirs(d, exist_ok=True)
    manifest = os.path.join(OUT, "manifest.tsv")
    done = {}
    if os.path.exists(manifest):
        for ln in open(manifest, encoding="utf-8").read().splitlines()[1:]:
            p = ln.split("\t")
            done[p[0]] = ln
    t0, n = time.time(), 0
    for target, lig in combos:
        label = "%s_%s" % (target, lig)
        o_c, p_c = (os.path.join(OUT, "%s_%s_c.png" % (label, v)) for v in ("overall", "pocket"))
        if not force and label in done and os.path.exists(o_c) and os.path.exists(p_c):
            print("skip (exists) %s" % label, flush=True)
            continue
        pose_q, rec_q = paths(target, lig)
        if not (os.path.exists(pose_q) and os.path.exists(rec_q)):
            print("missing file %s: %s" % (label, pose_q if not os.path.exists(pose_q) else rec_q), flush=True)
            continue
        pose, rec = os.path.join(PDB, "%s_pose.pdb" % label), os.path.join(PDB, "rec_%s.pdb" % target)
        if not (clean(pose_q, pose, False) and clean(rec_q, rec, True)):
            continue
        n += 1
        rots, _, err = run_pymol(pose, rec, os.path.join(TMP, label))
        if not rots:
            print("failed %s: no candidate view %s" % (label, err), flush=True)
            continue
        rots = [c[3] for c in rots]
        # View choice: a small ligand in a big protein hides behind the protein from many angles.
        # Render two low-resolution images per candidate view - "ligand only" and "with protein";
        # the ratio of magenta pixels = ligand exposure. Take the view with the best ratio (stop at GOOD_FRAC).
        pv = os.path.join(TMP, "%s_pv" % label)
        fr, best_i, best_f = [], 0, -1.0
        for i, rot in enumerate(rots):
            run_pymol(pose, rec, pv, rot, preview=True, norec=True)
            full = max(magenta_px(load(pv + "_overall.png")), 1)
            run_pymol(pose, rec, pv, rot, preview=True)
            f = magenta_px(load(pv + "_overall.png")) / full
            fr.append(round(f, 2))
            if f > best_f:
                best_i, best_f = i, f
            if f >= GOOD_FRAC:
                break
        os.remove(pv + "_overall.png")
        pre = os.path.join(TMP, label)
        _, info, err = run_pymol(pose, rec, pre, rots[best_i])
        m0 = magenta_px(load(pre + "_overall.png"))
        info = "exposure per candidate view=%s, chose #%d | " % (fr, best_i + 1) + info
        crop(pre + "_overall.png", o_c)
        crop(pre + "_pocket.png", p_c)
        Image.open(pre + "_overall.png").save(os.path.join(OUT, "%s_overall.png" % label))
        Image.open(pre + "_pocket.png").save(os.path.join(OUT, "%s_pocket.png" % label))
        done[label] = "\t".join([label, target, lig, str(m0), "%.2f" % best_f, str(best_i + 1),
                                 info + ((" ERR " + err) if err else "")])
        with open(manifest, "w", encoding="utf-8") as fh:
            fh.write("label\ttarget\tligand\tmagenta_px(ligand pixels in overview)\tligand_exposure\tchosen_view\tinfo\n")
            fh.write("\n".join(done[k] for k in sorted(done)) + "\n")
        print("[%d/%d] %s  exposure %.0f%%  per-view %s  (%.0fs/combo) %s" % (
            n, len(combos), label, 100 * best_f, fr, (time.time() - t0) / n, err), flush=True)


main()
