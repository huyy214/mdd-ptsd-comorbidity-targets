# =====================================================================
# Fig 3 / Table S4, step 2: the 30 pleiotropic loci with lead SNV, alleles and colocalization status.
# Ported from: C:/gpa_run/_loci_table.py (version of 2026-11-24)
#
# Inputs : data/figures/fig3/coloc_results.tsv
#        : data/figures/fig3/fuma_loci.tsv
#        : <fig3.coloc_input_merged> (alleles and position of the lead SNVs)
# Outputs: results/figures/fig3/coloc_loci_table.tsv (working table behind Supplementary Table S4)
# Config : fig3.coloc_input_merged
# Changes: paths and the output file name (ASCII). Nothing is drawn by this step.
# Run from this folder:  D:/ana/python.exe -I -B 02_loci_table.py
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

# Build the colocalized-loci table (Gong eTable5-style) for all 30 PLACO loci.
import pandas as pd

# ROOT: inputs come from the config and from data/figures/fig3 (original: the project folder)
col = pd.read_csv(os.path.join(DATA, "coloc_results.tsv"), sep="\t")
loc = pd.read_csv(os.path.join(DATA, "fuma_loci.tsv"), sep="\t")
loc["locus"] = loc.chr.astype(str) + ":" + loc.start.astype(str) + "-" + loc.end.astype(str)
mg = pd.read_csv(P("fig3.coloc_input_merged"), sep="\t",
                 usecols=["rsid", "a1", "a2", "chr", "pos"])

t = col.merge(loc, on="locus", how="left")
leads = mg[mg.rsid.isin(set(t.lead_rsid))].drop_duplicates("rsid").set_index("rsid")
t["A1"] = t.lead_rsid.map(leads.a1); t["A2"] = t.lead_rsid.map(leads.a2)
t["BP"] = t.lead_rsid.map(leads.pos)

def status(r):
    if r["PP.H4"] > 0.7: return "Colocalized"
    if r["PP.H3"] > 0.7: return "Linkage-excluded"
    return "Indeterminate"
t["Status"] = t.apply(status, axis=1)
t["sortkey"] = t.Status.map({"Colocalized": 0, "Linkage-excluded": 1, "Indeterminate": 2})
t = t.sort_values(["sortkey", "PP.H4"], ascending=[True, False]).reset_index(drop=True)
t.insert(0, "No.", t.index + 1)

out = t[["No.", "Status", "chr", "start", "end", "lead_rsid", "BP", "A1", "A2",
         "lead_p", "best_snp", "best_snp_PP.H4", "PP.H4", "PP.H3", "n_snps"]].copy()
out.columns = ["No.", "Status", "CHR", "LocusStart", "LocusEnd", "LeadSNV", "BP", "A1", "A2",
               "PLACO_P", "BestSharedSNV", "SNP_PP.H4", "PP.H4", "PP.H3", "nSNPs"]
out["LocusBoundary"] = out.CHR.astype(str) + ":" + out.LocusStart.astype(str) + "-" + out.LocusEnd.astype(str)
out = out[["No.", "Status", "CHR", "LocusBoundary", "LocusStart", "LocusEnd", "LeadSNV", "BP",
           "A1", "A2", "PLACO_P", "BestSharedSNV", "SNP_PP.H4", "PP.H4", "PP.H3", "nSNPs"]]
out.to_csv(os.path.join(FIGOUT, "coloc_loci_table.tsv"), sep="\t", index=False)  # ASCII file name

pd.set_option("display.width", 250)
print(out[["No.", "Status", "CHR", "LocusBoundary", "LeadSNV", "PLACO_P",
           "BestSharedSNV", "PP.H4", "PP.H3"]].to_string(index=False))
print("\nsaved:", os.path.join(FIGOUT, "coloc_loci_table.tsv"), "|", len(out), "loci")
print("Status counts:", out.Status.value_counts().to_dict())
print("allele/BP missing:", out[["BP", "A1", "A2"]].isna().sum().to_dict())
