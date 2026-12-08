# -*- coding: utf-8 -*-
"""
PyMOL 批量渲染对接构象(出版物风格, 白底)
用法: pymol -cq render_one.py -- <TARGET> <LIGAND_KEY> <OUTPREFIX>
例:   pymol -cq render_one.py -- SLC12A5 d-cadinene render_test
风格: 受体 cartoon 灰蓝 + 半透明表面; 配体绿碳 stick;
      口袋残基(4.5A)青碳侧链 stick + 残基标签; 纯烃成分主打疏水口袋
"""
import sys
from pymol import cmd

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
TARGET, LIG, PREFIX = argv[0], argv[1], argv[2]

REC = rf"F:/研究生相关数据和资料/朱老师/香榧假种皮精油20261112/gwas/gene_attribution/docking_results/rec_{TARGET}.pdbqt"
POSE = rf"C:/gpa_run/docking/out_{TARGET}_{LIG}.pdbqt"

# ---- 载入: pose 取 state 1(Vina 最佳构象) ----
cmd.load(REC, "rec")
cmd.load(POSE, "pose_all")
cmd.create("lig", "pose_all", 1, 1)          # 仅 MODEL 1
cmd.delete("pose_all")

# ---- 全局 ----
cmd.bg_color("white")
cmd.set("ray_opaque_background", 0)
cmd.set("antialias", 2)
cmd.set("orthoscopic", "on")                 # 出版物正交视角
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_transparency", 0.25)
cmd.set("surface_quality", 1)
cmd.set("transparency", 0.82)
cmd.set("label_size", 14)
cmd.set("label_color", "black")
cmd.set("ray_trace_mode", 1)                 # 描边风格增强层次

# ---- 受体 ----
cmd.hide("everything", "rec")
cmd.show("cartoon", "rec")
cmd.color("0xB8C6D9", "rec")                 # 浅灰蓝
cmd.show("surface", "rec")
cmd.set("surface_color", "0x9FB6CC")

# ---- 口袋残基(配体 4.5 A 内, 侧链 stick) ----
cmd.select("pocket", "rec within 4.5 of lig")
cmd.show("sticks", "pocket and not name C+N+O+CA+H")
cmd.color("0x70C5B4", "pocket and elem C")   # 青绿侧链
cmd.color("atomic", "pocket and not elem C")

# ---- 配体 ----
cmd.show("sticks", "lig")
cmd.color("0x2AA62A", "lig and elem C")      # 亮绿碳
cmd.color("atomic", "lig and not elem C")
cmd.set("stick_radius", 0.16, "lig")
cmd.set("stick_radius", 0.12, "pocket")

# ---- 视角: 以配体为中心 ----
cmd.orient("lig")
cmd.zoom("lig", 5.5)
cmd.set("grid_mode", 0)

cmd.png(f"{PREFIX}_pocket.png", width=1600, height=1200, dpi=300, ray=1)

# ---- 第二视角: 全蛋白定位缩略(cartoon only + 配体红点) ----
cmd.hide("everything", "pocket")
cmd.hide("surface", "rec")
cmd.color("0xB8C6D9", "rec")
cmd.show("spheres", "lig")
cmd.color("0xD62728", "lig")
cmd.set("sphere_scale", 0.35, "lig")
cmd.orient("rec")
cmd.zoom("rec", 3)
cmd.png(f"{PREFIX}_global.png", width=1200, height=900, dpi=300, ray=1)

print("RENDER OK:", TARGET, LIG)
