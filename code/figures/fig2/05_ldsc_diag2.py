# =====================================================================
# Fig 2 (LDSC), step 5 (diagnostic): the official LDSC line against the dense bins, five pairs.
# Ported from: C:/gpa_run/_ldsc_diag2.py (version of 2026-11-24)
#
# Inputs : <tools.ld_ref>
#        : <tools.ldsc_run_dir>/*.sumstats.gz
#        : results/figures/fig2/ldsc_log_estimates.tsv (step 1)
# Outputs: console only
# Config : tools.ld_ref
#        : tools.ldsc_run_dir
# Changes: paths only.
# Run from this folder:  D:/ana/python.exe -I -B 05_ldsc_diag2.py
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

# Verify the OFFICIAL LDSC line against the binned cloud, using only well-populated bins.
import glob, numpy as np, pandas as pd
REF = P("tools.ld_ref"); RUN = P("tools.ldsc_run_dir")
ld = pd.concat([pd.read_csv(f, sep="\t", usecols=["SNP", "L2"]) for f in sorted(glob.glob(f"{REF}/*.l2.ldscore.gz"))],
               ignore_index=True).drop_duplicates("SNP").set_index("SNP")["L2"]
M = sum(float(open(f).read()) for f in glob.glob(f"{REF}/[0-9]*.l2.M_5_50") if "old" not in f)
print(f"M = {M:,.0f}")

def load(n):
    d = pd.read_csv(f"{RUN}/{n}.sumstats.gz", sep="\t", usecols=["SNP", "Z", "N"])
    d["Z"] = pd.to_numeric(d["Z"], errors="coerce")
    return d.dropna(subset=["Z"]).drop_duplicates("SNP").set_index("SNP")

LOG = {"MDD|PTSD": (0.0298, 0.0877), "MDD|AMD": (-0.000261, 0.0061), "MDD|CATARACT": (0.0031, 0.0172),
       "PTSD|AMD": (-0.0000536, 0.0027), "PTSD|CATARACT": (0.003, 0.0043)}   # gencov, gcov_int (from logs)
est = pd.read_csv(os.path.join(FIGOUT, "ldsc_log_estimates.tsv"), sep="\t")  # output of 01_parse_ldsc_logs.py

for _, e in est.iterrows():
    t1, t2 = e.p1, e.p2
    j = ld.to_frame("L2").join(load(t1), how="inner").join(load(t2), how="inner", rsuffix="_2").dropna()
    j["chi1"], j["chi2"] = j.Z ** 2, j.Z_2 ** 2
    j = j[(j.chi1 < 80) & (j.chi2 < 80)]
    j["bin"] = pd.cut(j.L2, bins=200, labels=False, include_lowest=True)
    g = j.assign(p=j.chi1 * j.chi2).groupby("bin").agg(ld=("L2", "mean"), y=("p", "mean"), n=("L2", "size"))
    slope = e.gencov / M
    g["fit"] = e.gcov_int + slope * g.ld
    good = g[g.n >= 1000]
    r = np.corrcoef(good.ld, good.y)[0, 1]
    # where does the bulk of SNPs live, and where does the cloud end being dense?
    q = j.L2.quantile([0.5, 0.9, 0.99, 0.999]).values
    print(f"\n{t1} x {t2}: rg={e.rg:+.3f}  gencov={e.gencov:+.5f}  slope={slope:.3e}  int={e.gcov_int:.4f}")
    print(f"  bins with n>=1000: {len(good)} of {len(g)} | LD-score range of dense bins: {good.ld.min():.1f}-{good.ld.max():.1f}")
    print(f"  corr(LDscore, mean chi1*chi2) over dense bins = {r:.4f}")
    print(f"  official line: y(LD=10)={e.gcov_int + slope*10:.3f}  y(LD=50)={e.gcov_int + slope*50:.3f}  "
          f"y(LD=100)={e.gcov_int + slope*100:.3f}  y(LD=200)={e.gcov_int + slope*200:.3f}")
    print(f"  observed dense-bin y at nearest LD: " + ", ".join(
        f"{row.ld:.0f}->{row.y:.3f}" for _, row in good.iloc[[0, len(good)//4, len(good)//2, 3*len(good)//4, -1]].iterrows()))
    print(f"  LD score quantiles (50/90/99/99.9%): {q.round(1)}")
