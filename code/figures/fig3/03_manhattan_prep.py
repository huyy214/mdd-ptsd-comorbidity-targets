# =====================================================================
# Fig 3 A-C, step 3: three-track Manhattan table (equal-width chromosomes) and the marker list.
# Ported from: C:/gpa_run/_manhattan_prep.py (version of 2026-11-24)
#
# Inputs : <fig3.placo_results_full> (PLACO table: rsid, chr, pos, p1, p2, p_placo)
#        : data/figures/fig3/fuma_loci.tsv (30 lead SNVs)
#        : data/figures/fig3/key_shared_snvs.tsv (22 shared SNVs)
# Outputs: results/figures/fig3/manhattan_prep/manhattan_markers.tsv, chr_midpoints.tsv (archived copies in
#        :   data/figures/fig3/); manhattan_3track_data.tsv (224 MB) in the scratch folder
# Config : fig3.placo_results_full
# Changes: paths only. The final tracks do not read these tables (04_fig3_panels.R reads the PLACO table
#          directly); the step is kept for provenance.
# Run from this folder:  D:/ana/python.exe -I -B 03_manhattan_prep.py
# =====================================================================

import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

# ---- port block: paths only (everything below 'end of port block' is the original code) ----
OUT = os.path.join(REPO, "results", "figures", STEP)
FIGOUT = OUT                                             # panels and tables of this figure
os.makedirs(FIGOUT, exist_ok=True)
DATA = os.path.join(REPO, "data", "figures", STEP)        # committed figure source tables
SCRATCH = os.path.join(P("scratch"), "figures", STEP)     # large intermediates
os.makedirs(SCRATCH, exist_ok=True)
# ---- end of port block ----

# Build the 3-track Manhattan plotting table (MDD GWAS / PLACO / PTSD GWAS)
# from placo_results_full.tsv (has chr,pos,p1,p2,p_placo) + locus markers.
import pandas as pd
import numpy as np

SRC = P("fig3.placo_results_full")
OUTD = os.path.join(FIGOUT, "manhattan_prep")  # small tables (original: <project>/fig/Manhattan)
import os; os.makedirs(OUTD, exist_ok=True)

print("reading placo full results (543MB)...")
d = pd.read_csv(SRC, sep="\t", usecols=["rsid", "chr", "pos", "p1", "p2", "p_placo"])
print("rows:", len(d), "| chr range:", d.chr.min(), "-", d.chr.max())

# ---- Manhattan x: equal-width chromosomes, bp-scaled within chromosome ----
d = d.sort_values(["chr", "pos"], kind="mergesort").reset_index(drop=True)
g = d.groupby("chr")["pos"]
d["x"] = (d.chr - 1) + (d.pos - g.transform("min")) / (g.transform("max") - g.transform("min")) * 0.98

# ---- -log10 P (clip underflow at 1e-300) ----
for src, dst in [("p1", "ml_p1"), ("p2", "ml_p2"), ("p_placo", "ml_p_placo")]:
    d[dst] = -np.log10(d[src].clip(lower=1e-300))

# ---- markers: 30 loci lead SNVs (diamond) + 22 colocalized best SNVs (circle) ----
loci = pd.read_csv(os.path.join(DATA, "fuma_loci.tsv"), sep="\t")
coloc = pd.read_csv(
    os.path.join(DATA, "key_shared_snvs.tsv"),
    sep="\t")
m1 = d[d.rsid.isin(loci.lead_rsid)][["rsid", "chr", "x", "ml_p_placo"]].copy()
m1["type"] = "lead30"
m2 = d[d.rsid.isin(coloc.best_shared_snp)][["rsid", "chr", "x", "ml_p_placo"]].copy()
m2["type"] = "coloc22"
mk = pd.concat([m1, m2])
print("markers: lead30 matched", (mk.type == "lead30").sum(), "/30 |",
      "coloc22 matched", (mk.type == "coloc22").sum(), "/22")

# ---- outputs: main table (no rsid, lean) + markers table ----
main = d[["chr", "x", "ml_p1", "ml_p2", "ml_p_placo"]]
main.to_csv(f"{SCRATCH}/manhattan_3track_data.tsv", sep="\t",  # 224 MB: scratch, not results
            index=False, float_format="%.5f")
mk.to_csv(f"{OUTD}/manhattan_markers.tsv", sep="\t", index=False, float_format="%.5f")

chrmid = d.groupby("chr")["x"].mean()
chrmid.to_csv(f"{OUTD}/chr_midpoints.tsv", sep="\t", header=["x_mid"])
print("y ranges: MDD", main.ml_p1.max(), "| PLACO", main.ml_p_placo.max(),
      "| PTSD", main.ml_p2.max())
print("sig(5e-8): MDD", (d.p1 < 5e-8).sum(), "| PLACO", (d.p_placo < 5e-8).sum(),
      "| PTSD", (d.p2 < 5e-8).sum())
print("done ->", OUTD)
