# Ported from C:/gpa_run/_loci_table.py (2026-11-24). Only paths, the output location and
# the output file name (ASCII) changed.
#
# Locus table in the style of Gong et al. 2023 (eTable 5) for all 30 loci: colocalization
# status, boundaries, lead SNV with BP/A1/A2 looked up in the merged table, PLACO+ P,
# candidate shared SNV, PP.H4, PP.H3, number of SNPs. Sorted by status and PP.H4.
#
# Input : OUT/coloc_results.tsv, results/05_fuma/fuma_loci.tsv, SCRATCH/mdd_ptsd_merged.tsv
# Output: OUT/loci_table_gong.tsv   (original name: a Chinese file name in loci_coloc_results)
#
# Run from this folder:  <python_ana> 06_loci_table_gong.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import pandas as pd

col = pd.read_csv(os.path.join(OUT, "coloc_results.tsv"), sep="\t")
loc = pd.read_csv(os.path.join(REPO, "results", "05_fuma", "fuma_loci.tsv"), sep="\t")
loc["locus"] = loc.chr.astype(str) + ":" + loc.start.astype(str) + "-" + loc.end.astype(str)
mg = pd.read_csv(os.path.join(SCRATCH, "mdd_ptsd_merged.tsv"), sep="\t",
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
out.to_csv(os.path.join(OUT, "loci_table_gong.tsv"), sep="\t", index=False)

pd.set_option("display.width", 250)
print(out[["No.", "Status", "CHR", "LocusBoundary", "LeadSNV", "PLACO_P",
           "BestSharedSNV", "PP.H4", "PP.H3"]].to_string(index=False))
print("\nsaved:", os.path.join(OUT, "loci_table_gong.tsv"), "|", len(out), "loci")
print("Status counts:", out.Status.value_counts().to_dict())
print("allele/BP missing:", out[["BP", "A1", "A2"]].isna().sum().to_dict())
