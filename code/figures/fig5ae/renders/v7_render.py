# v7 —— 照搬上一课题风格(香榧假种皮…\分子对接\对接可视化\png 的成图)
#   整体图: 二级结构配色 cartoon(螺旋红/折叠片青/loop 灰) + 品红配体球棍, 无表面无侧链线
#   口袋图: 隐藏卡通, 配体 6A 内残基全棍(含氢) + 绿色氢键虚线 + 品红配体球棍
# 运行(由 v7_batch.py 调用, 参数走环境变量):
#   V7_POSE=<配体.pdb> V7_REC=<受体.pdb> V7_PREFIX=<输出前缀>
#   不给 V7_ROT: 只计算并打印 8 个候选视角(行首 CANDS 的 JSON), 不出图
#   V7_ROT=rx,ry,tx,ty:      用指定视角出图, 产出 <prefix>_overall.png + <prefix>_pocket.png
#   V7_PREVIEW=1             只出 800x600 低清预览(不出口袋图), 供快速比较各视角下配体露出的多少
#   V7_NOREC=1               整体图里不画蛋白(只画配体), 用来得到配体完全露出时的像素数
# 注意: .pml 的 python 块在本机 PyMOL 被静默吞掉; 命令行多余参数会被当文件加载, 所以只用环境变量
import os, math
from pymol import cmd

PREVIEW = os.environ.get("V7_PREVIEW", "0") == "1"
W, H = (800, 600) if PREVIEW else (1600, 1200)
TILTS = (-40, -20, 0, 20, 40)


def settings():
    # 与上一课题 render_all.pml 一致: 无阴影 / 不透明背景 / 正交视角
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
    # 配体: 品红球棍. 整体图里配体相对蛋白很小, 适当加大才看得见
    cmd.show("sticks", "lig")
    cmd.show("spheres", "lig")
    cmd.color("magenta", "lig and elem C")
    cmd.set("stick_radius", 0.22, "lig")
    cmd.set("sphere_scale", 0.45, "lig")


def _cam(pts, v):
    R, o = v[0:9], v[12:15]
    return [[sum(R[3 * i + k] * (p[k] - o[k]) for k in range(3)) for i in range(3)] for p in pts]


def candidates():
    """主轴对齐后枚举候选视角. 8 个基准朝向(绕 x 0/90/180/270 x 绕 y 0/180)各留遮挡最少的一个,
    按配体正前方遮挡的 CA 数排序. 上一课题用默认视角, 配体常被挡, 所以这里挑一下"""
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
    # 二级结构配色(同上一课题): 螺旋红 / 折叠片青 / loop 灰. ss 标记只打在 CA 上, 用 byres 扩到整个残基
    cmd.dss("rec")
    cmd.color("red", "byres (rec and name CA and ss H+G+I)")
    cmd.color("cyan", "byres (rec and name CA and ss S+B)")
    cmd.color("gray80", "byres (rec and name CA and ss L+'')")
    return cmd.count_atoms("rec and name CA and ss H+G+I"), cmd.count_atoms("rec and name CA and ss S+B")


def apply_rot(rot, tight):
    """转到指定视角. tight=False(预览用): 相机距离按蛋白包围球固定 —— PyMOL 的 zoom 是按当前朝向的
    包围盒取景的, 不同视角下缩放不一样; 固定成同一尺度后, 各候选视角里"配体的像素数"才可以直接比较
    (露出比例 = 有蛋白时的品红像素 / 只画配体时的品红像素). tight=True(正式图用): 用 PyMOL 自带 zoom 贴紧蛋白"""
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
    v[9:12] = [0.0, 0.0, -d]            # 正交视角: 原点平面处的可见半高 = d * tan(视场角/2)
    v[15], v[16] = d - rad - 10, d + rad + 10
    cmd.set_view(v)


def pocket_view():
    cmd.select("pocket", "byres (rec within 6 of lig)")
    cmd.hide("cartoon", "rec")
    cmd.set("stick_radius", 0.18, "lig")
    cmd.set("sphere_scale", 0.30, "lig")
    cmd.show("sticks", "pocket")
    # 口袋残基恢复标准元素配色(碳浅灰/氮蓝/氧红/硫黄) —— 二级结构配色只属于整体图的卡通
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
norec = os.environ.get("V7_NOREC", "0") == "1"      # 只渲配体: 用来得到"配体完全露出"时的像素数
settings()
load_scene(pose, rec)
if rot is None:
    # 只算候选视角, 不出图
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
