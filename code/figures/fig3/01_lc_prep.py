# =====================================================================
# Fig 3 D-K / Fig S2, step 1: LocusCompare data of 25 loci (P values of both GWAS, LD r2 to the index SNP).
# Ported from: C:/gpa_run/_lc_prep.py (version of 2026-11-24)
#
# Inputs : data/figures/fig3/coloc_results.tsv (22 loci with PP.H4 > 0.7 and 3 with PP.H3 > 0.7)
#        : <fig3.coloc_input_merged> (MDD and PTSD P values of every variant)
#        : PLINK 1.9 <fig3.plink_exe> and the 1000 Genomes EUR panel <ld_panel_prefix> for the LD r2
# Outputs: results/figures/fig3/fig3_lc_data.tsv, fig3_lc_meta.tsv (archived copies in data/figures/fig3/)
# Config : fig3.coloc_input_merged
#        : fig3.plink_exe
#        : ld_panel_prefix
# Changes: paths only; the PLINK temporary files go to the scratch folder.
# Run from this folder:  D:/ana/python.exe -I -B 01_lc_prep.py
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

# Fig3 LocusCompare data prep: 22 H4 + 3 H3 loci from the MDD-PTSD coloc.
# Per locus: all SNPs in the FUMA region with p_mdd/p_ptsd from the merged
# sumstats, plus LD r^2 to the locus index SNP (coloc best_snp) via plink/1kg EUR.
import os, subprocess, pandas as pd

OUT = FIGOUT  # (original: <project>/fig/PLACO)
PLINK = P("fig3.plink_exe")  # PLINK 1.9 (original: <project>/辅助数据/plink_win64_20250819/plink.exe)
BFILE = P("ld_panel_prefix")  # 1000 Genomes phase 3 EUR (original: <project>/辅助数据/1kg.v3/EUR)
TMP = os.path.join(SCRATCH, "lc_tmp")  # (original: C:/gpa_run/_lc_tmp)
os.makedirs(TMP, exist_ok=True)

col = pd.read_csv(os.path.join(DATA, "coloc_results.tsv"), sep="\t")
col[["chr", "start", "end"]] = col["locus"].str.split(r"[:\-]", expand=True).astype(int)
h4 = col[col["PP.H4"] > 0.7].copy(); h4["cls"] = "H4"
h3 = col[col["PP.H3"] > 0.7].copy(); h3["cls"] = "H3"
meta = pd.concat([h4, h3], ignore_index=True)
meta["featured"] = 0
meta.loc[meta.sort_values("PP.H4", ascending=False).head(5).index, "featured"] = 1
print(f"H4 loci: {len(h4)} (featured 5) | H3 loci: {len(h3)}")
print("featured:", meta[meta.featured == 1][["locus", "PP.H4", "best_snp"]].to_string(index=False))

mg = pd.read_csv(P("fig3.coloc_input_merged"), sep="\t",
                 usecols=["rsid", "chr", "pos", "p_mdd", "p_ptsd"])

rows = []
for _, m in meta.iterrows():
    s = mg[(mg.chr == m.chr) & (mg.pos >= m.start) & (mg.pos <= m.end)]
    idx = m.best_snp
    if idx not in set(s.rsid):
        idx = s.loc[s.p_mdd.idxmin(), "rsid"]  # fallback: strongest MDD SNP in region
    # LD r2 vs index via plink (region-restricted)
    tag = f"loc_{m.chr}_{m.start}"
    subprocess.run([PLINK, "--bfile", BFILE, "--chr", str(m.chr),
                    "--from-bp", str(m.start), "--to-bp", str(m.end),
                    "--r2", "--ld-snp", idx, "--ld-window-kb", "3000",
                    "--ld-window", "99999", "--ld-window-r2", "0",
                    "--out", f"{TMP}/{tag}"], capture_output=True)
    ld = f"{TMP}/{tag}.ld"
    r2 = {}
    if os.path.exists(ld):
        ldf = pd.read_csv(ld, sep=r"\s+")
        r2 = dict(zip(ldf.SNP_B, ldf.R2))
    s = s.assign(r2=s.rsid.map(r2).fillna(0.0),
                 index_snp=idx, cls=m.cls, featured=m.featured,
                 pp=(m["PP.H4"] if m.cls == "H4" else m["PP.H3"]), locus=m.locus)
    rows.append(s)
    print(f"{m.cls} {m.locus}: n={len(s)}, idx={idx}, mean r2={s.r2.mean():.3f}")

d = pd.concat(rows, ignore_index=True)
d.to_csv(f"{OUT}/fig3_lc_data.tsv", sep="\t", index=False)
mm = meta[["locus", "cls", "featured", "best_snp", "PP.H4", "PP.H3"]]
mm.to_csv(f"{OUT}/fig3_lc_meta.tsv", sep="\t", index=False)
print("saved:", f"{OUT}/fig3_lc_data.tsv", len(d), "rows")
