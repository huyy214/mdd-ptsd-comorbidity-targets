# -*- coding: utf-8 -*-
"""
# PyMOL rendering of docking poses, one combination at a time (publication style, white background).
# Usage: pymol -cq render_one.py -- <TARGET> <LIGAND_KEY> <OUTPREFIX>
# Example: pymol -cq render_one.py -- SLC12A5 d-cadinene render_test
# Style: receptor grey-blue cartoon + translucent surface; ligand green-carbon sticks;
#       pocket residues (4.5 A) cyan-carbon side-chain sticks + residue labels (hydrocarbon pocket).
"""
import sys
from pymol import cmd

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
TARGET, LIG, PREFIX = argv[0], argv[1], argv[2]

REC = rf"D:/docking_results/rec_{TARGET}.pdbqt"   # set the folder holding rec_<TARGET>.pdbqt
POSE = rf"C:/gpa_run/docking/out_{TARGET}_{LIG}.pdbqt"

# ---- load: pose state 1 (best Vina conformation) ----
cmd.load(REC, "rec")
cmd.load(POSE, "pose_all")
cmd.create("lig", "pose_all", 1, 1)          # MODEL 1 only
cmd.delete("pose_all")

# ---- global settings ----
cmd.bg_color("white")
cmd.set("ray_opaque_background", 0)
cmd.set("antialias", 2)
cmd.set("orthoscopic", "on")                 # orthographic view for publication
cmd.set("cartoon_fancy_helices", 1)
cmd.set("cartoon_transparency", 0.25)
cmd.set("surface_quality", 1)
cmd.set("transparency", 0.82)
cmd.set("label_size", 14)
cmd.set("label_color", "black")
cmd.set("ray_trace_mode", 1)                 # outline style for depth

# ---- receptor ----
cmd.hide("everything", "rec")
cmd.show("cartoon", "rec")
cmd.color("0xB8C6D9", "rec")                 # light grey-blue
cmd.show("surface", "rec")
cmd.set("surface_color", "0x9FB6CC")

# ---- pocket residues (within 4.5 A of the ligand, side-chain sticks) ----
cmd.select("pocket", "rec within 4.5 of lig")
cmd.show("sticks", "pocket and not name C+N+O+CA+H")
cmd.color("0x70C5B4", "pocket and elem C")   # cyan side chains
cmd.color("atomic", "pocket and not elem C")

# ---- ligand ----
cmd.show("sticks", "lig")
cmd.color("0x2AA62A", "lig and elem C")      # bright green carbons
cmd.color("atomic", "lig and not elem C")
cmd.set("stick_radius", 0.16, "lig")
cmd.set("stick_radius", 0.12, "pocket")

# ---- view: centred on the ligand ----
cmd.orient("lig")
cmd.zoom("lig", 5.5)
cmd.set("grid_mode", 0)

cmd.png(f"{PREFIX}_pocket.png", width=1600, height=1200, dpi=300, ray=1)

# ---- second view: whole-protein overview (cartoon only + red ligand dot) ----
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
