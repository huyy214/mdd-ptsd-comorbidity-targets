# Ported from C:/gpa_run/suppl_audit/build_S4.py (2026-11-28). Changes: paths and output
# locations, and one input: the original read the FUMA locus table from a browser copy of
# the result page (fuma_loci_full.json); this version reads GenomicRiskLoci.txt from the
# downloaded FUMA archive (identical values). The script reads a downloaded file: run it
# with "python -I".
#
# Effect sizes in the two original GWAS (OR with 95% CI, P, MAF, direction concordance) of
#   A. the 30 lead SNVs of the FUMA loci, joined with the colocalization results,
#   B. the candidate shared SNV (highest SNP.PP.H4) of every locus,
#   C. (not used in the paper) the 60 independent significant SNVs.
# The tables feed Table S4 (P, allele, MAF, PP.H4, call) and Table S5 (OR, CI, P).
#
# Input : SCRATCH/mdd_ptsd_merged.tsv                         (from 01_prep_coloc.py)
#         <scratch>/05_fuma/job<fuma_locus_job>/GenomicRiskLoci.txt  (from step 05_fuma)
#         results/05_fuma/fuma_loci.tsv, OUT/coloc_results.tsv, <gwas_placo_input>/placo_significant_snvs.tsv
# Output: OUT/S4_draft_leadSNP_effects.tsv, OUT/S4_draft_sharedSNV_effects.tsv,
#         OUT/S3_draft_indSigSNPs.tsv
#
# Run from this folder:  <python_ana> -I 04_build_effect_tables.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import json, math, os, sys
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")

MERGED = os.path.join(SCRATCH, "mdd_ptsd_merged.tsv")
FUMA_LOCI = os.path.join(REPO, "results", "05_fuma", "fuma_loci.tsv")
FUMA_LOCI_FULL = os.path.join(P("scratch"), "05_fuma", "job" + P("fuma_locus_job"), "GenomicRiskLoci.txt")
COLOC = os.path.join(OUT, "coloc_results.tsv")
PLACO_SIG = os.path.join(P("gwas_placo_input"), "placo_significant_snvs.tsv")
os.makedirs(OUT, exist_ok=True)

loci = pd.read_csv(FUMA_LOCI, sep="\t")
loci["No."] = range(1, len(loci) + 1)
tab = pd.read_csv(FUMA_LOCI_FULL, sep="\t")
coloc = pd.read_csv(COLOC, sep="\t")
placo_sig = pd.read_csv(PLACO_SIG, sep="\t")

lead = set(tab["rsID"])
ind = set(";".join(tab["IndSigSNPs"]).split(";"))
best = set(coloc["best_snp"])
want = lead | ind | best
print(f"lead SNPs: {len(lead)} | independent significant SNPs: {len(ind)} | best shared SNPs: {len(best)} | union: {len(want)}")

rows = []
for chunk in pd.read_csv(MERGED, sep="\t", chunksize=1_000_000,
                         dtype={"rsid": str, "a1": str, "a2": str}):
    rows.append(chunk[chunk["rsid"].isin(want)])
d = pd.concat(rows)
print("found in merged:", len(d), "/", len(want), "| missing:", sorted(want - set(d["rsid"])))

def orci(b, se):
    import numpy as np
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)

d["OR_MDD"], d["ORL_MDD"], d["ORU_MDD"] = orci(d["beta_mdd"], d["se_mdd"])
d["OR_PTSD"], d["ORL_PTSD"], d["ORU_PTSD"] = orci(d["beta_ptsd"], d["se_ptsd"])
d["MAF_MDD"] = d["freq_mdd"].where(d["freq_mdd"] <= 0.5, 1 - d["freq_mdd"])
d["MAF_PTSD"] = d["freq_ptsd"].where(d["freq_ptsd"] <= 0.5, 1 - d["freq_ptsd"])
d["same_direction"] = (d["beta_mdd"] * d["beta_ptsd"] > 0)
d["MA"] = d["a1"].where(d["freq_mdd"] >= 0.5, d["a2"])        # major allele (MDD freq)

# ---- S4 Table A: lead SNPs -------------------------------------------------
m = loci[["No.", "start", "end", "lead_rsid", "lead_p"]].merge(d, left_on="lead_rsid", right_on="rsid", how="left")
assert (m["P_PLACO" if "P_PLACO" in m else "lead_p"].notna()).all()
cl = coloc.copy()
cl["start"] = cl["locus"].str.extract(r":(\d+)-")[0].astype(int)
cl["end"] = cl["locus"].str.extract(r"-(\d+)$")[0].astype(int)
m = m.merge(cl[["start", "end", "PP.H3", "PP.H4", "best_snp", "best_snp_PP.H4", "n_snps"]], on=["start", "end"], how="left")
m = m.merge(placo_sig.rename(columns={"p_placo": "P_PLACO"})[["rsid", "P_PLACO"]].rename(columns={"rsid": "lead_rsid"}), on="lead_rsid", how="left")
m["Status"] = ["Colocalized" if h4 > 0.7 else ("Distinct causal variants" if h3 > 0.7 else "Indeterminate")
               for h3, h4 in zip(m["PP.H3"], m["PP.H4"])]
s4 = m[["No.", "lead_rsid", "chr", "pos", "start", "end", "P_PLACO", "a1", "a2", "MA", "MAF_MDD", "MAF_PTSD",
        "OR_MDD", "ORL_MDD", "ORU_MDD", "p_mdd", "OR_PTSD", "ORL_PTSD", "ORU_PTSD", "p_ptsd",
        "same_direction", "PP.H3", "PP.H4", "best_snp", "best_snp_PP.H4", "n_snps", "Status"]]
s4.columns = ["No.", "LeadSNV", "CHR", "BP", "LocusStart", "LocusEnd", "P_PLACO", "A1", "A2", "MA", "MAF_MDD", "MAF_PTSD",
              "OR_MDD", "OR_MDD_low95", "OR_MDD_up95", "P_MDD", "OR_PTSD", "OR_PTSD_low95", "OR_PTSD_up95", "P_PTSD",
              "SameDirection", "PP.H3", "PP.H4", "BestSharedSNV", "SNP_PP.H4", "nSNPs_coloc", "Status"]
s4.to_csv(os.path.join(OUT, "S4_draft_leadSNP_effects.tsv"), sep="\t", index=False, float_format="%.4g")
print("\nlead SNPs: all 30 found:", s4["OR_MDD"].notna().all() and s4["OR_PTSD"].notna().all())
print("lead SNPs same effect direction in MDD and PTSD:", int(s4["SameDirection"].sum()), "/", len(s4))
print("P_PLACO missing:", int(s4["P_PLACO"].isna().sum()))
print(s4[["No.", "LeadSNV", "CHR", "BP", "P_PLACO", "A1", "A2", "MAF_MDD", "OR_MDD", "P_MDD", "OR_PTSD", "P_PTSD", "SameDirection", "PP.H4", "Status"]].to_string(index=False))

# ---- S4 Table B: best shared (candidate causal) SNVs ------------------------
b = coloc.merge(d, left_on="best_snp", right_on="rsid", how="left")
s4b = b[["locus", "best_snp", "chr", "pos", "a1", "a2", "MAF_MDD", "MAF_PTSD", "OR_MDD", "ORL_MDD", "ORU_MDD", "p_mdd",
         "OR_PTSD", "ORL_PTSD", "ORU_PTSD", "p_ptsd", "same_direction", "PP.H4", "best_snp_PP.H4", "n_snps"]]
s4b.columns = ["Locus", "SharedSNV", "CHR", "BP", "A1", "A2", "MAF_MDD", "MAF_PTSD", "OR_MDD", "OR_low", "OR_up", "P_MDD",
               "OR_PTSD", "OR_low", "OR_up", "P_PTSD", "SameDirection", "PP.H4", "SNP_PP.H4", "nSNPs"]
s4b.to_csv(os.path.join(OUT, "S4_draft_sharedSNV_effects.tsv"), sep="\t", index=False, float_format="%.4g")
print("\nbest shared SNVs: found", s4b["OR_MDD"].notna().sum(), "/", len(s4b),
      "| same direction:", int(s4b["SameDirection"].sum()))

# ---- independent significant SNPs (S3 companion) ----------------------------
ind_d = d[d["rsid"].isin(ind)].copy()
ind_d = ind_d.merge(tab.assign(start=tab["start"].astype(int))[["start", "rsID"]].rename(columns={"rsID": "rsid", "start": "LocusStart"}),
                    on="rsid", how="left")
print("\nindependent significant SNPs found:", len(ind_d), "/", len(ind), "| not assigned to a locus:", int(ind_d["LocusStart"].isna().sum()))
print("sum of nSNPs over 30 loci:", int(pd.to_numeric(tab["nSNPs"]).sum()), "| significant SNVs:", len(placo_sig),
      "| independent sig SNPs total:", len(ind))
ind_d.to_csv(os.path.join(OUT, "S3_draft_indSigSNPs.tsv"), sep="\t", index=False, float_format="%.4g")
print("\nwritten to", OUT)
