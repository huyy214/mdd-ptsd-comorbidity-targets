# =====================================================================
# Fig 2 (LDSC), step 4 (diagnostic): OLS of chi1*chi2 on LD score over all merged SNPs, MDD x PTSD.
# Ported from: C:/gpa_run/_ldsc_diag.py (version of 2026-11-24)
#
# Inputs : <tools.ld_ref>
#        : <tools.ldsc_run_dir>/MDD.sumstats.gz, PTSD.sumstats.gz
# Outputs: console only
# Config : tools.ld_ref
#        : tools.ldsc_run_dir
# Changes: paths only.
# Run from this folder:  D:/ana/python.exe -I -B 04_ldsc_diag.py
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

# Diagnose the LDSC regression scale: is slope really gencov/M with M = sum(M_5_50)?
# Recompute the regression on ALL merged SNPs (what ldsc.py actually does) for MDD x PTSD.
import glob, numpy as np, pandas as pd
from scipy import stats

REF = P("tools.ld_ref"); RUN = P("tools.ldsc_run_dir")
ld = pd.concat([pd.read_csv(f, sep="\t", usecols=["SNP", "L2"]) for f in sorted(glob.glob(f"{REF}/*.l2.ldscore.gz"))],
               ignore_index=True).drop_duplicates("SNP").set_index("SNP")["L2"]
M_files = sum(float(open(f).read()) for f in glob.glob(f"{REF}/[0-9]+.l2.M_5_50"))
print(f"sum M_5_50 files = {M_files:,.0f} | n LD scores = {len(ld):,}")

def load(n):
    d = pd.read_csv(f"{RUN}/{n}.sumstats.gz", sep="\t", usecols=["SNP", "Z", "N"])
    d["Z"] = pd.to_numeric(d["Z"], errors="coerce")
    return d.dropna(subset=["Z"]).drop_duplicates("SNP").set_index("SNP")

j = ld.to_frame("L2").join(load("MDD"), how="inner").join(load("PTSD"), how="inner", rsuffix="_2").dropna()
j["chi1"], j["chi2"] = j["Z"] ** 2, j["Z_2"] ** 2
j = j[(j.chi1 < 80) & (j.chi2 < 80)]
print(f"merged SNPs = {len(j):,}")
for Mname, M in [("sum M_5_50 files", M_files), ("n merged SNPs", len(j)), ("n LD scores", len(ld))]:
    sl = stats.linregress(j.L2, j.chi1 * j.chi2)
    s1 = stats.linregress(j.L2, j.chi1); s2 = stats.linregress(j.L2, j.chi2)
    print(f"\nOLS on all SNPs (M = {Mname} = {M:,.0f}):")
    print(f"  slope(gencov) = {sl.slope:.4e}  intercept = {sl.intercept:.4f}")
    print(f"  implied gencov = slope*M = {sl.slope*M:.5f}   (log says 0.0298)")
    print(f"  implied gcov_int = {sl.intercept:.4f}        (log says 0.0877)")
    print(f"  implied h2 MDD  = {s1.slope*M/j.N.iloc[0]:.4f}  (log 0.0618) | PTSD = {s2.slope*M/j.N_2.iloc[0]:.4f} (log 0.0200)")
    print(f"  implied rg = {sl.slope/np.sqrt(s1.slope*s2.slope):.4f}  (log 0.8474)")
    print(f"  implied MDD intercept = {s1.intercept:.4f} (log 0.9973) | PTSD intercept = {s2.intercept:.4f} (log 1.0303)")

# What does the cloud look like at the top end?
j["bin"] = pd.cut(j.L2, bins=200, labels=False, include_lowest=True)
g = j.groupby("bin").agg(ld=("L2", "mean"), y=("chi1", lambda s: np.nan), n=("L2", "size"))
g["y"] = j.assign(p=j.chi1 * j.chi2).groupby("bin")["p"].mean()
print("\nlowest and highest LD-score bins:")
print(pd.concat([g.head(3), g.tail(6)]).round(3).to_string())
print(f"\nmax LD score in data = {j.L2.max():.1f}")
