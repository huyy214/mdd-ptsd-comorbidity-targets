# NEW in the repository: no single original counterpart. The supplementary tables were
# written into a Word file by C:/gpa_run/suppl_audit/write_S4.py, write_S5.py and
# write_S6.py; this script applies the same selection and rounding rules and writes the
# tables as TSV (English labels, plain numbers). It reads a file downloaded from FUMA:
# run it with "python -I".
#
#   Table S4  30 FUMA loci with annotation and colocalization call   (05_build_loci_table.py)
#   Table S5A effect sizes of the 30 lead SNVs in the two GWAS        (04_build_effect_tables.py)
#   Table S5B effect sizes of the candidate shared SNVs of the 22 colocalized loci
#   Table S6  PP.H4 under wider windows / tighter prior                (07_coloc_sens.R)
#
# Input : OUT/S4_loci.json, OUT/S4_draft_leadSNP_effects.tsv, OUT/S4_draft_sharedSNV_effects.tsv,
#         OUT/coloc_sensitivity_matrix.tsv, OUT/coloc_sensitivity_all.tsv,
#         <scratch>/05_fuma/job<fuma_locus_job>/GenomicRiskLoci.txt
# Output: OUT/Table_S4_FUMA_loci.tsv, OUT/Table_S5A_lead_snv_effects.tsv,
#         OUT/Table_S5B_shared_snv_effects.tsv, OUT/Table_S6_coloc_sensitivity.tsv
#
# Run from this folder:  <python_ana> -I 09_make_supplementary_tables.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import json
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")

FUMA_LOCI_FULL = os.path.join(P("scratch"), "05_fuma", "job" + P("fuma_locus_job"), "GenomicRiskLoci.txt")
STATUS_EN = {"colocalized": "Colocalized", "distinct causal variants": "Distinct causal variants", "insufficient evidence": "Insufficient evidence"}

# ---- Table S4: 30 loci ---------------------------------------------------------------
with open(os.path.join(OUT, "S4_loci.json"), encoding="utf-8") as fh:
    ROWS = json.load(fh)
with open(os.path.join(OUT, "Table_S4_FUMA_loci.tsv"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("No\tCHR\tLocusBoundary\tCytoband\tLeadSNV\tP\tAllele\tMAF_MDD\tFunction\tCADD\tRDB\tPP.H4\tCall\n")
    for r in ROWS:
        rdb = "-" if r["rdb"] == "nan" else r["rdb"]
        cadd = "-" if r["cadd"] == "nan" else r["cadd"]
        vals = [str(r["No."]), str(r["CHR"]), r["boundary"].replace(",", ""), r["band"], r["lead"], r["P"],
                r["allele"], r["maf"], r["func"].replace("_", " "), cadd, rdb, r["h4"], STATUS_EN[r["status"]]]
        fo.write("\t".join(vals) + "\n")
calls = pd.Series([STATUS_EN[r["status"]] for r in ROWS]).value_counts().to_dict()
print("Table S4: %d loci | calls: %s" % (len(ROWS), calls))

# ---- Table S5: effect sizes ----------------------------------------------------------
D_LEAD = pd.read_csv(os.path.join(OUT, "S4_draft_leadSNP_effects.tsv"), sep="\t")
D_SHR = pd.read_csv(os.path.join(OUT, "S4_draft_sharedSNV_effects.tsv"), sep="\t")
LOC = pd.read_csv(FUMA_LOCI_FULL, sep="\t")
locno = {f"{int(r.chr)}:{int(r.start)}-{int(r.end)}": int(r.GenomicLocus) for r in LOC.itertuples()}
D_SHR["No."] = D_SHR["Locus"].map(locno)
assert D_SHR["No."].notna().all()
D_SHR = D_SHR.sort_values("No.")
# pandas dedupes duplicated CI names on read: OR_low, OR_up, OR_low.1, OR_up.1
D_SHR = D_SHR.rename(columns={"OR_low": "OR_MDD_low95", "OR_up": "OR_MDD_up95",
                              "OR_low.1": "OR_PTSD_low95", "OR_up.1": "OR_PTSD_up95"})
assert {"OR_MDD_low95", "OR_MDD_up95", "OR_PTSD_low95", "OR_PTSD_up95"} <= set(D_SHR.columns)


def ptxt(p):
    """P-value as printed in the paper, in plain notation (2.1e-07 instead of 2.1x10^-7)."""
    if p == 0: return "<1e-300"  # source underflow
    if p >= 1e-3: return "%.3f" % p
    m = "%.1e" % p
    man, ex = m.split("e")
    return man + "e" + str(int(ex))


HEAD = ["No.", "SNV", "Allele", "OR_MDD", "OR_MDD_low95", "OR_MDD_up95", "P_MDD",
        "OR_PTSD", "OR_PTSD_low95", "OR_PTSD_up95", "P_PTSD", "SameDirection"]


def write_panel(path, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as fo:
        fo.write("\t".join(HEAD) + "\n")
        for r in rows:
            vals = [str(r[0]), r[1], r[2], "%.3f" % r[3], "%.3f" % r[4], "%.3f" % r[5], ptxt(r[6]),
                    "%.3f" % r[7], "%.3f" % r[8], "%.3f" % r[9], ptxt(r[10]), "yes" if r[11] else "no"]
            fo.write("\t".join(vals) + "\n")


def get_rows(d):
    return [(int(r["No."]), r["LeadSNV"] if "LeadSNV" in d.columns else r["SharedSNV"], "%s>%s" % (r["A1"], r["A2"]),
             r["OR_MDD"], r["OR_MDD_low95"], r["OR_MDD_up95"], r["P_MDD"],
             r["OR_PTSD"], r["OR_PTSD_low95"], r["OR_PTSD_up95"], r["P_PTSD"], r["SameDirection"])
            for _, r in d.iterrows()]


rowsA = get_rows(D_LEAD.sort_values("No."))
write_panel(os.path.join(OUT, "Table_S5A_lead_snv_effects.tsv"), rowsA)
shr = D_SHR[D_SHR["PP.H4"] > 0.7]
rowsB = get_rows(shr)
write_panel(os.path.join(OUT, "Table_S5B_shared_snv_effects.tsv"), rowsB)
sameA = sum(1 for r in rowsA if r[11]); sameB = sum(1 for r in rowsB if r[11])
print("Table S5A: %d lead SNVs, same effect direction in %d | Table S5B: %d candidate shared SNVs, same direction in %d" % (
    len(rowsA), sameA, len(rowsB), sameB))
print("   distinct variants in the two panels: %d" % len({r[1] for r in rowsA} | {r[1] for r in rowsB}))

# ---- Table S6: sensitivity -----------------------------------------------------------
M = pd.read_csv(os.path.join(OUT, "coloc_sensitivity_matrix.tsv"), sep="\t")
M = M.merge(D_LEAD[["No.", "LeadSNV"]], left_on="lead", right_on="LeadSNV").sort_values("No.")
M = M.rename(columns={"H4_default": "h4_0", "H4_+/-50kb": "h4_50", "H4_+/-100kb": "h4_100",
                      "H4_+/-250kb": "h4_250", "H4_p12=1e-6": "h4_p12", "No.": "no"})
cnt = {c: int((M[c] > 0.7).sum()) for c in ["h4_0", "h4_50", "h4_100", "h4_250", "h4_p12"]}
assert cnt == {"h4_0": 22, "h4_50": 21, "h4_100": 20, "h4_250": 20, "h4_p12": 4}, cnt
rob4 = sorted(M[M["h4_p12"] > 0.7]["no"].tolist())
with open(os.path.join(OUT, "Table_S6_coloc_sensitivity.tsv"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("No\tLeadSNV\tPP.H4_main\tPP.H4_pad50kb\tPP.H4_pad100kb\tPP.H4_pad250kb\tPP.H4_p12_1e-6\n")
    for r0 in M.itertuples():
        fo.write("\t".join([str(int(r0.no)), r0.lead, "%.3f" % r0.h4_0, "%.3f" % r0.h4_50, "%.3f" % r0.h4_100,
                            "%.3f" % r0.h4_250, "%.3f" % r0.h4_p12]) + "\n")
print("Table S6: PP.H4 > 0.7 per scenario:", cnt, "| loci with PP.H4 > 0.7 under p12 = 1e-6: No.", rob4)

# best-SNP agreement between the main analysis and every scenario (note of Table S6)
A = pd.read_csv(os.path.join(OUT, "coloc_sensitivity_all.tsv"), sep="\t")
base = A[A["scen"] == "S0_original (0 kb, p12=1e-5)"].set_index("lead")["best"]
for tag, g in A.groupby("scen", sort=False):
    g2 = g.set_index("lead")["best"]
    both = base.index.intersection(g2.index)
    print("   best SNP identical to the main analysis in %d/%d loci  [%s]" % (int((base[both] == g2[both]).sum()), len(both), tag))
print("written 4 tables ->", OUT)
