# =====================================================================
# SUPERSEDED helper: the LDSC figure data as a Prism workbook for manual plotting (five-panel layout).
# Ported from: C:/gpa_run/_prism_export.py (version of 2026-11-24)
#
# Inputs : data/figures/fig2/ldsc_binned_scatter.tsv
#        : data/figures/fig2/ldsc_log_estimates.tsv
# Outputs: results/figures/fig2/legacy/LDSC_figdata_Prism.xlsx
# Config : none
# Changes: paths and the output file name (ASCII). The workbook was not used for the final figure.
# Run from the folder legacy/:  D:/ana/python.exe -B prism_export.py
# =====================================================================

import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

# ---- port block: paths only (everything below 'end of port block' is the original code) ----
OUT = os.path.join(REPO, "results", "figures", STEP, "legacy")
FIGOUT = OUT                                             # panels and tables of this figure
os.makedirs(FIGOUT, exist_ok=True)
DATA = os.path.join(REPO, "data", "figures", STEP)        # committed figure source tables
SCRATCH = os.path.join(P("scratch"), "figures", STEP)     # large intermediates
os.makedirs(SCRATCH, exist_ok=True)
# ---- end of port block ----

# Export LDSC figure data as a Prism-friendly multi-sheet workbook.
import pandas as pd

SRC = DATA  # (original: C:/gpa_run/ldsc_fig)
OUT = os.path.join(FIGOUT, "LDSC_figdata_Prism.xlsx")  # ASCII file name (original: LDSC_<Chinese name>_Prism.xlsx)

d   = pd.read_csv(f"{SRC}/ldsc_binned_scatter.tsv", sep="\t")
est = pd.read_csv(f"{SRC}/ldsc_log_estimates.tsv", sep="\t")

disp = {"MDD": "MDD", "PTSD": "PTSD", "AMD": "AMD", "CATARACT": "Cataract"}
want = [("A", "MDD", "PTSD"), ("B", "MDD", "AMD"), ("C", "MDD", "CATARACT"),
        ("D", "PTSD", "AMD"), ("E", "PTSD", "CATARACT")]

def pdisp(p):
    if p == 0: return "P < 1e-300"
    return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"

# ---- annotation summary (numbers to type as text in Prism) ----
rows = []
for i, (tag, a, b) in enumerate(want):
    e = est[(est.p1 == a) & (est.p2 == b)].iloc[0]
    rows.append(dict(panel=tag, trait_pair=f"{disp[a]} x {disp[b]}",
                     rg=e.rg, SE=e.se, P=pdisp(e.p),
                     mean_chi2_trait1=e.mean_chi2_p1, mean_chi2_trait2=e.mean_chi2_p2,
                     n_bins=int(((d.p1 == a) & (d.p2 == b)).sum())))
summary = pd.DataFrame(rows)

# ---- univariate QC summary per trait (one run per trait) ----
uni_rows = {
    "MDD":      est[(est.p1 == "MDD") & (est.p2 == "PTSD")].iloc[0],
    "PTSD":     est[(est.p1 == "MDD") & (est.p2 == "PTSD")].iloc[0],
    "AMD":      est[(est.p1 == "MDD") & (est.p2 == "AMD")].iloc[0],
    "Cataract": est[(est.p1 == "MDD") & (est.p2 == "CATARACT")].iloc[0],
}
uni = []
for t, e in uni_rows.items():
    p2 = t in ("PTSD", "AMD", "Cataract")
    uni.append(dict(trait=t,
                   mean_chi2=e.mean_chi2_p2 if p2 else e.mean_chi2_p1,
                    λGC=e.lambda_gc_p2 if p2 else e.lambda_gc_p1,
                   ldsc_intercept=e.h2_int_p2 if p2 else e.h2_int_p1,
                   intercept_se=e.h2_int_p2_se if p2 else e.h2_int_p1_se))
univar = pd.DataFrame(uni)

notes = pd.DataFrame({"notes": [
    "Data for the five-panel LDSC figure (for GraphPad Prism).",
    "",
    "[Plotting] one XY table per panel: X column = LD score, Y column = Mean z1.z2.",
    "Create each table separately (New -> XY table) and paste the X/Y columns of the matching sheet;",
    "scatter style: small solid grey dots; fit: Analyze -> Regression -> Simple linear regression",
    "(unweighted is fine, the difference to the formal estimate is negligible); a dashed y=0 reference line via the Draw menu.",
    "",
    "[Annotation] type the rg/SE/P values of the annotations sheet in the top-left of each panel -",
    "these numbers come from the official LDSC logs (not from the Prism slope); the paper uses them.",
    "",
    "[Binning] 100 equal-N bins (SNPs split by LD quantile, about 10k SNPs per bin);",
    "Y = mean(z1.z2) per bin, after allele alignment and the chi^2<80 truncation;",
    "the whole-genome mean(z1.z2) of all six pairs matches the log value Mean z1*z2 (residual <= 0.005).",
    "Under equal-N binning, unweighted simple linear regression gives a clean trend line (MDDxPTSD R^2 = 0.98).",
    "",
    "univariate_summary = the QC numbers of the four traits (paper Table 1 / main-text sentences).",
    "all_bins_detail = per-bin SNP weights, univariate chi^2 columns and the spare AMD x Cataract pair.",
]})

with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    notes.to_excel(xw, sheet_name="notes", index=False)
    summary.to_excel(xw, sheet_name="annotations", index=False)
    for tag, a, b in want:
        s = d[(d.p1 == a) & (d.p2 == b)][["ldscore", "mean_z1z2"]].reset_index(drop=True)
        s.columns = ["LD score (X)", "Mean z1·z2 (Y)"]
        s.round(6).to_excel(xw, sheet_name=f"{tag}_{disp[a]}x{disp[b]}", index=False)
    univar.round(4).to_excel(xw, sheet_name="univariate_summary", index=False)
    d.round(6).to_excel(xw, sheet_name="all_bins_detail", index=False)

# tidy column widths
import openpyxl
wb = openpyxl.load_workbook(OUT)
for ws in wb.worksheets:
    for col in ws.columns:
        w = max(len(str(c.value)) for c in col if c.value is not None)
        ws.column_dimensions[col[0].column_letter].width = min(max(w + 3, 10), 60)
    ws.freeze_panes = "A2"
wb.save(OUT)

print("written:", OUT)
print(summary.to_string(index=False))
print()
print(univar.to_string(index=False))
for tag, a, b in want:
    n = int(((d.p1 == a) & (d.p2 == b)).sum())
    print(f"sheet {tag}_{disp[a]}x{disp[b]}: {n} bins")
