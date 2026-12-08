# =====================================================================
# Fig 2 (LDSC), step 2: per-bin mean of z1*z2 against LD score for the six trait pairs.
# Ported from: C:/gpa_run/_ldsc_scatter.py (version of 2026-11-24)
#
# Inputs : <tools.ld_ref>/*.l2.ldscore.gz (1000 Genomes EUR LD scores)
#        : <tools.ldsc_run_dir>/{MDD,PTSD,AMD,CATARACT}.sumstats.gz (munged summary statistics)
# Outputs: results/figures/fig2/ldsc_binned_scatter.tsv (100 equal-count bins per pair; the archived
#        :   copy is data/figures/fig2/ldsc_binned_scatter.tsv) = the points of the six panels
# Config : tools.ld_ref
#        : tools.ldsc_run_dir
# Changes: paths only.
# Run from this folder:  D:/ana/python.exe -I -B 02_ldsc_binned_scatter.py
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

# LDSC scatter data: recompute the LD-score x chi^2 regression for 6 trait pairs
# Mirrors ldsc.py --rg: merge both sumstats with LD scores, drop non-finite, truncate chi^2,
# bin into EQUAL-COUNT (quantile) bins by LD score, report per-bin means.
# Equal-count binning is required for display: LD scores are heavily right-skewed
# (q50=18, q99=95, max~305), so equal-width bins leave <20 SNPs in each high-LD bin and
# those noisy bins destroy any unweighted trend line (R^2 ~ 0.001).
# Official rg / intercept / h2 are parsed from the stored logs (authoritative).
import glob, os, re
import numpy as np
import pandas as pd

REF = P("tools.ld_ref")  # 1000 Genomes EUR LD scores
RUN = P("tools.ldsc_run_dir")  # munged summary statistics
LOGD = P("tools.ldsc_run_dir")  # not used below (kept from the original script)
OUT = FIGOUT  # (original: C:/gpa_run/ldsc_fig)
os.makedirs(OUT, exist_ok=True)

ld = pd.concat(
    [pd.read_csv(f, sep="\t", usecols=["SNP", "L2"]) for f in sorted(glob.glob(f"{REF}/*.l2.ldscore.gz"))],
    ignore_index=True).drop_duplicates("SNP").set_index("SNP")["L2"]
print("LD scores:", len(ld))

def load_sumstat(name):
    d = pd.read_csv(f"{RUN}/{name}.sumstats.gz", sep="\t", usecols=["SNP", "A1", "A2", "Z", "N"])
    d["Z"] = pd.to_numeric(d["Z"], errors="coerce")
    d["N"] = pd.to_numeric(d["N"], errors="coerce")
    return d.dropna(subset=["Z"]).drop_duplicates("SNP").set_index("SNP")

traits = ["MDD", "PTSD", "AMD", "CATARACT"]
ss = {t: load_sumstat(t) for t in traits}

pairs = [("MDD", "PTSD"), ("MDD", "AMD"), ("MDD", "CATARACT"),
         ("PTSD", "AMD"), ("PTSD", "CATARACT"), ("AMD", "CATARACT")]
CHI_TRUNC = 80.0
NBINS = 100

rows = []
for t1, t2 in pairs:
    j = (ld.to_frame("L2").join(ss[t1][["A1", "A2", "Z", "N"]], how="inner")
         .join(ss[t2][["A1", "A2", "Z", "N"]], how="inner", lsuffix="_1", rsuffix="_2"))
    j = j.replace([np.inf, -np.inf], np.nan).dropna(subset=["Z_1", "Z_2"])
    # allele harmonisation (mirrors ldsc merge): flip Z2 when A1/A2 are swapped,
    # drop SNPs whose alleles do not match at all.  Without this, ~half the SNPs
    # between unrelated sources (e.g. MDD vs CATARACT) carry a wrong z1*z2 sign.
    same = (j["A1_1"] == j["A1_2"]) & (j["A2_1"] == j["A2_2"])
    flip = (j["A1_1"] == j["A2_2"]) & (j["A2_1"] == j["A1_2"])
    j = j[same | flip].copy()
    j["Z_2"] = np.where((j["A1_1"] == j["A2_2"]) & (j["A2_1"] == j["A1_2"]), -j["Z_2"], j["Z_2"])
    j["chi1"], j["chi2"] = j["Z_1"] ** 2, j["Z_2"] ** 2
    j = j[(j["chi1"] < CHI_TRUNC) & (j["chi2"] < CHI_TRUNC)].copy()
    # equal-count (quantile) bins: sort by LD score, split into NBINS groups with the
    # same SNP count. Robust to the heavy ties in LD scores (unlike pd.qcut).
    j = j.sort_values("L2", kind="mergesort")
    j["bin"] = np.arange(len(j)) * NBINS // len(j)
    g = j.groupby("bin").agg(ldscore=("L2", "mean"), mean_chi1=("chi1", "mean"),
                             mean_chi2=("chi2", "mean"), n=("L2", "size"))
    g["mean_chi1_chi2"] = j.assign(p=j["chi1"] * j["chi2"]).groupby("bin")["p"].mean()
    # y-axis of the BIVARIATE regression: E[z1*z2] (this is what ldsc regresses on LD
    # score for gencov; mean_chi1_chi2 = mean(z1^2*z2^2) above is NOT the plot variable)
    g["mean_z1z2"] = j.assign(p=j["Z_1"] * j["Z_2"]).groupby("bin")["p"].mean()
    g["p1"], g["p2"] = t1, t2
    rows.append(g.reset_index())
    print(f"{t1:8s} x {t2:8s}: {len(j):>8d} SNPs | {len(g)} bins | "
          f"N={j['N_1'].iloc[0]:.0f}/{j['N_2'].iloc[0]:.0f} | mean z1z2={(j['Z_1']*j['Z_2']).mean():+.4f} | mean chi1*chi2={(j['chi1']*j['chi2']).mean():.4f}")

pd.concat(rows, ignore_index=True).to_csv(f"{OUT}/ldsc_binned_scatter.tsv", sep="\t", index=False)

# Official rg / intercept / h2 estimates are parsed by _ldsc_parse_logs.py (authoritative).
