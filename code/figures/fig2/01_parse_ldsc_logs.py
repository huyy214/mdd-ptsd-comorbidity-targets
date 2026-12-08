# =====================================================================
# Fig 2 (LDSC), step 1: parse the official LDSC estimates from the six rg_*.log files.
# Ported from: C:/gpa_run/_ldsc_parse_logs.py (version of 2026-11-24)
#
# Inputs : <tools.ldsc_run_dir>/rg_*.log (original: <project>/gwas/ldsc_results; same files)
# Outputs: results/figures/fig2/ldsc_log_estimates.tsv (rg, SE, P, intercepts of the six pairs; the
#        :   archived copy is data/figures/fig2/ldsc_log_estimates.tsv) = every number printed in Fig 2
# Config : tools.ldsc_run_dir
# Changes: paths only.
# Run from this folder:  D:/ana/python.exe -I -B 01_parse_ldsc_logs.py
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

# Parse the authoritative LDSC estimates from the summary table at the end of each log.
import glob, os, re
import numpy as np
import pandas as pd

LOGD = P("tools.ldsc_run_dir")  # folder with rg_*.log (original: <project>/gwas/ldsc_results)
OUT = FIGOUT  # (original: C:/gpa_run/ldsc_fig)

COLS = ["p1_file", "p2_file", "rg", "se", "z", "p", "h2_obs", "h2_obs_se",
        "h2_int", "h2_int_se", "gcov_int", "gcov_int_se"]

def parse_log(path):
    lines = open(path, errors="replace").read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("Summary of Genetic Correlation"))
    row = lines[i + 2].split()
    d = dict(zip(COLS, row))
    # per-phenotype h2 / lambda / mean chi^2 / intercept blocks
    t = "\n".join(lines)
    def block(title, pat):
        m = re.search(re.escape(title) + r".*?" + pat, t, re.S)
        return float(m.group(1)) if m else np.nan
    ph1 = "Heritability of phenotype 1"
    ph2 = "Heritability of phenotype 2/2"
    d.update(
        p1=re.search(r"rg_(\w+)_x_", os.path.basename(path)).group(1),
        p2=re.search(r"rg_\w+_x_(\w+)\.log", os.path.basename(path)).group(1),
        mean_chi2_p1=block(ph1, r"Mean Chi\^2: ([\d.]+)"),
        lambda_gc_p1=block(ph1, r"Lambda GC: ([\d.]+)"),
        h2_obs_p1=block(ph1, r"Total Observed scale h2: ([\d.]+)"),
        h2_obs_p1_se=block(ph1, r"Total Observed scale h2: [\d.]+ \(([\d.]+)\)"),
        h2_int_p1=block(ph1, r"Intercept: ([\d.]+)"),
        h2_int_p1_se=block(ph1, r"Intercept: [\d.]+ \(([\d.]+)\)"),
        mean_chi2_p2=block(ph2, r"Mean Chi\^2: ([\d.]+)"),
        lambda_gc_p2=block(ph2, r"Lambda GC: ([\d.]+)"),
        h2_obs_p2=block(ph2, r"Total Observed scale h2: ([\d.]+)"),
        h2_obs_p2_se=block(ph2, r"Total Observed scale h2: [\d.]+ \(([\d.]+)\)"),
        h2_int_p2=block(ph2, r"Intercept: ([\d.]+)"),
        h2_int_p2_se=block(ph2, r"Intercept: [\d.]+ \(([\d.]+)\)"),
        gencov=block("Genetic Covariance", r"Total Observed scale gencov: (-?[\d.]+)"),
        gencov_se=block("Genetic Covariance", r"Total Observed scale gencov: -?[\d.]+ \((-?[\d.]+)\)"),
        mean_z1z2=block("Genetic Covariance", r"Mean z1\*z2: (-?[\d.]+)"),
        file=os.path.basename(path),
    )
    return d

L = pd.DataFrame([parse_log(f) for f in sorted(glob.glob(f"{LOGD}/rg_*.log"))])
num = [c for c in L.columns if c not in ("p1", "p2", "file", "p1_file", "p2_file")]
for c in num:
    L[c] = pd.to_numeric(L[c].astype(str).str.replace("<", "", regex=False), errors="coerce")
L = L.drop(columns=["p1_file", "p2_file"])
# LDSC prints 'P: 0.' for underflow -> report as < 1e-300
L["p_display"] = L["p"].apply(lambda v: "<1e-300" if v == 0 else f"{v:.2e}")
L.to_csv(f"{OUT}/ldsc_log_estimates.tsv", sep="\t", index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40)
print(L[["p1", "p2", "rg", "se", "z", "p_display", "h2_obs", "h2_obs_se", "h2_int", "h2_int_se",
         "gcov_int", "gcov_int_se", "h2_obs_p1", "h2_int_p1", "h2_obs_p2", "h2_int_p2",
         "mean_chi2_p1", "mean_chi2_p2"]].to_string(index=False))
