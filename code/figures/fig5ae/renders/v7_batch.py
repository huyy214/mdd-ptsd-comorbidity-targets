# v7 批量渲染(上一课题风格) —— 自带清洗, 一条命令跑完全部组合
# 风格: 整体图 = 螺旋红/折叠青/loop 灰 cartoon + 品红配体球棍, 无表面
#       口袋图 = 无卡通, 配体 6A 内残基全棍(含氢) + 绿色氢键虚线 + 品红配体球棍
#
# 用法(必须用带 numpy + PIL 的 python, 即 docking 环境):
#   D:\ana\envs\docking\python.exe v7_batch.py                      # 10 靶点 x (8 成分 + 利培酮对照) = 90 个组合
#   D:\ana\envs\docking\python.exe v7_batch.py SLC12A5 DRD2         # 只跑指定靶点的全部配体
#   D:\ana\envs\docking\python.exe v7_batch.py SLC12A5:d-cadinene   # 只跑单个组合
#   加 --force 重跑已有结果的组合; 默认跳过(中断后再跑一遍即可续上)
#   也可以直接双击 run_v7_all.bat
#
# 每个组合出 2 张图(写入 OUT):
#   <靶点>_<成分>_overall_c.png   整体图(已裁白边)    <靶点>_<成分>_pocket_c.png   口袋图(已裁白边)
#   不带 _c 的是未裁边的原始 1600x1200 图; manifest.tsv 记录每个组合的配体像素数、露出比例、选用的视角
# 耗时约 10-20 秒/组合, 全部 90 个约 15-30 分钟
import os, subprocess, sys, time, json
import numpy as np
from PIL import Image

PYMOL_PY = "C:/gpa_run/pymolenv/python.exe"      # 渲染用 PyMOL 所在环境
WORK_PY = "D:/ana/envs/docking/python.exe"       # 清洗 pdbqt 用(任意带 numpy/PIL 的 python 均可)
DOCK = "C:/gpa_run/docking"
HERE = os.path.join(DOCK, "render")
RECDIR = "F:/研究生相关数据和资料/朱老师/香榧假种皮精油20261112/gwas/gene_attribution/docking_results"
OUT = "F:/研究生相关数据和资料/朱老师/香榧假种皮精油20261112/fig/对接"
TMP = os.path.join(HERE, "batch", "v7")          # PyMOL 直接读写的一律放纯英文路径
PDB = os.path.join(TMP, "pdb")

LIGANDS = ["limonene", "a-pinene", "b-pinene", "myrcene", "cyclofenchene",
           "germacreneD", "d-cadinene", "d-cadinol", "risperidone"]
TARGETS = ["CD40", "SLC12A5", "DRD2", "TRAF3", "LRFN5", "TMEM106B", "BAG5", "B3GLCT", "CNTF", "MED19"]
GOOD_FRAC = 0.85      # 整体图里配体露出比例达到 85% 就不再试别的视角


def paths(target, lig):
    """构象与受体 pdbqt 的位置. DRD2 是首轮单独跑的, 文件名不带靶点名"""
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
        print("   清洗失败", src, r.stderr[-300:], flush=True)
    return r.returncode == 0


def run_pymol(pose, rec, pre, rot=None, preview=False, norec=False):
    """调一次 PyMOL. 不给 rot 时只返回候选视角列表; 否则出图"""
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
            print("跳过(已有) %s" % label, flush=True)
            continue
        pose_q, rec_q = paths(target, lig)
        if not (os.path.exists(pose_q) and os.path.exists(rec_q)):
            print("缺文件 %s: %s" % (label, pose_q if not os.path.exists(pose_q) else rec_q), flush=True)
            continue
        pose, rec = os.path.join(PDB, "%s_pose.pdb" % label), os.path.join(PDB, "rec_%s.pdb" % target)
        if not (clean(pose_q, pose, False) and clean(rec_q, rec, True)):
            continue
        n += 1
        rots, _, err = run_pymol(pose, rec, os.path.join(TMP, label))
        if not rots:
            print("失败 %s: 算不出候选视角 %s" % (label, err), flush=True)
            continue
        rots = [c[3] for c in rots]
        # 选视角: 大蛋白里的小配体换个角度就被挡住(上一课题的 PTGS2 整体图就有这毛病).
        # 对每个候选视角各渲两张低清图——"只画配体"和"有蛋白", 其品红像素之比 = 配体露出的比例
        # (分子随视角变化的投影面积被逐视角的分母抵消). 取比例最大的视角出正式图, 达到 GOOD_FRAC 就不再试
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
        info = "各候选视角配体露出比例=%s, 选第%d个 | " % (fr, best_i + 1) + info
        crop(pre + "_overall.png", o_c)
        crop(pre + "_pocket.png", p_c)
        Image.open(pre + "_overall.png").save(os.path.join(OUT, "%s_overall.png" % label))
        Image.open(pre + "_pocket.png").save(os.path.join(OUT, "%s_pocket.png" % label))
        done[label] = "\t".join([label, target, lig, str(m0), "%.2f" % best_f, str(best_i + 1),
                                 info + ((" ERR " + err) if err else "")])
        with open(manifest, "w", encoding="utf-8") as fh:
            fh.write("label\ttarget\tligand\tmagenta_px(整体图中配体像素)\t配体露出比例\t选用第几候选视角\tinfo\n")
            fh.write("\n".join(done[k] for k in sorted(done)) + "\n")
        print("[%d/%d] %s  配体露出 %.0f%%  各视角 %s  (%.0fs/组合) %s" % (
            n, len(combos), label, 100 * best_f, fr, (time.time() - t0) / n, err), flush=True)
    print("完成 ->", OUT, flush=True)


main()
