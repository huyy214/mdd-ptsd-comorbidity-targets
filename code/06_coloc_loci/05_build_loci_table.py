# Ported from C:/gpa_run/suppl_audit/prep_S4_data.py (2026-11-29). Only paths changed.
# The script reads files downloaded from FUMA and a third-party reference file: run it
# with "python -I".
#
# Builds Table S4 (30 FUMA loci: boundary, cytoband, lead SNV annotation, colocalization
# verdict) as a JSON table.
# Sources: FUMA locus job (GenomicRiskLoci.txt, snps.txt), UCSC hg19 cytoBand,
#          per-locus colocalization results (02_run_coloc.R), lead-SNP alleles/MAF from
#          the effect table (04_build_effect_tables.py).
#
# Input : <scratch>/05_fuma/job<fuma_locus_job>/GenomicRiskLoci.txt, snps.txt
#         <cytoband_hg19>, OUT/coloc_results.tsv, OUT/S4_draft_leadSNP_effects.tsv
# Output: OUT/S4_loci.json
#
# Run from this folder:  <python_ana> -I 05_build_loci_table.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import gzip, json, os, sys
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")

FJ = os.path.join(P("scratch"), "05_fuma", "job" + P("fuma_locus_job"))
LOC = pd.read_csv(os.path.join(FJ, "GenomicRiskLoci.txt"), sep="\t")
SNP = pd.read_csv(os.path.join(FJ, "snps.txt"), sep="\t", dtype={"rsID": str})
COLOC = pd.read_csv(os.path.join(OUT, "coloc_results.tsv"), sep="\t")
DRAFT = pd.read_csv(os.path.join(OUT, "S4_draft_leadSNP_effects.tsv"), sep="\t")

# cytoband lookup
bands = []
with gzip.open(P("cytoband_hg19"), "rt") as f:
    for ln in f:
        v = ln.split()
        c = v[0].replace("chr", "")
        if not c.isdigit():
            continue
        bands.append((int(c), int(v[1]), int(v[2]), v[3]))
def band(chrom, pos):
    for c, s, e, name in bands:
        if c == chrom and s <= pos < e:
            return name
    return "NA"

rows = []
for _, L in LOC.iterrows():
    lead = L["rsID"]
    s = SNP[SNP["rsID"] == lead]
    if len(s) == 0:
        print("MISSING lead in snps.txt:", lead); continue
    s = s.iloc[0]
    cl = COLOC[COLOC["locus"] == f"{L['chr']}:{L['start']}-{L['end']}"]
    h3 = float(cl["PP.H3"].iloc[0]); h4 = float(cl["PP.H4"].iloc[0])
    status = "colocalized" if h4 > 0.7 else ("distinct causal variants" if h3 > 0.7 else "insufficient evidence")
    d = DRAFT[DRAFT["LeadSNV"] == lead].iloc[0]
    rows.append({
        "No.": int(L["GenomicLocus"]),
        "CHR": int(L["chr"]),
        "boundary": f"{L['start']:,}-{L['end']:,}",
        "band": band(int(L["chr"]), int(L["pos"])),
        "lead": lead, "bp": int(L["pos"]),
        "P": "%.2e" % float(L["p"]),
        "allele": f"{d['A1']}>{d['A2']}",
        "maf": "%.3f" % float(d["MAF_MDD"]),
        "gene": s["nearestGene"], "dist": str(s["dist"]),
        "func": str(s["func"]), "cadd": str(s["CADD"]), "rdb": str(s["RDB"]),
        "h4": "%.3f" % h4, "status": status,
        "nsnp": int(L["nSNPs"]), "nIndSig": int(L["nIndSigSNPs"]),
    })

df = pd.DataFrame(rows).sort_values("No.")
print("loci:", len(df), "| status:", df.status.value_counts().to_dict())
print("CADD NA:", (df.cadd == "NA").sum(), "| RDB NA:", (df.rdb == "NA").sum())
print("gene NA:", (df.gene == "NA").sum())
print(df[["No.", "CHR", "band", "lead", "gene", "func", "cadd", "rdb", "h4", "status"]].to_string(index=False))
df.to_json(os.path.join(OUT, "S4_loci.json"), orient="records", force_ascii=False, indent=1)
print("written S4_loci.json")
