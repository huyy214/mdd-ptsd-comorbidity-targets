# 08_eqtl_mr, script 07: instrument strength (F statistics) for the eQTL-MR analysis.
# Added for the reviewer response (2026-12-09): per-instrument F = (beta/se)^2 of the
# cis-eQTL effect and per-pair mean F over the instruments actually used in MR.
# The instrument set is the PLINK --clump index SNPs of script 02 minus the variants that
# TwoSampleMR's harmonise_data step drops; for these data the only drops are variants absent
# from the merged MDD x PTSD outcome table (verified below: nSNP of eqtl_mr_full_results.tsv
# is reproduced for every pair and direction, and no instrument is palindromic), so
# "used in MR" == "index SNP present in the merged outcome table".
# Outputs: results/08_eqtl_mr/instrument_f_stats.tsv (one row per instrument)
#          results/08_eqtl_mr/instrument_f_summary.tsv (one row per pair; the mean F column
#          of main-text/SI S9 Table comes from this file).
import csv
import glob
import json
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

CLUMP_DIR = os.path.join(SCRATCH, "clump")            # written by script 02
FULL = os.path.join(OUT, "eqtl_mr_full_results.tsv")  # written by script 03
EXP = os.path.join(OUT, "exposure_all.tsv")           # written by script 01

# merged outcome table path: same key the 03 R script resolves via in_path()
_extra07 = os.path.join(REPO, "config", "extra", "07_eqtl_coloc.json")
MERGED = json.load(open(_extra07, encoding="utf-8"))["mdd_ptsd_merged"].replace(
    "{project_dir}", CFG["project_dir"])

exp = {}
with open(EXP, newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        exp[(r["pair"], r["SNP"])] = r

full_n = {}
with open(FULL, newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        full_n[(r["pair"], r["outcome"])] = int(r["nSNP"])

in_outcome = set()
with open(MERGED, newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        in_outcome.add(r["rsid"])

rows, summary = [], []
for cl in sorted(glob.glob(os.path.join(CLUMP_DIR, "*.clumped"))):
    pair = os.path.splitext(os.path.basename(cl))[0]
    snps = [line.split()[2] for line in open(cl)
            if line.strip() and not line.startswith(("#", " CHR"))]
    used = []
    for s in snps:
        r = exp[(pair, s)]
        ea, oa = r["EA"].upper(), r["OA"].upper()
        assert (ea, oa) not in (("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")), (pair, s, ea, oa)
        F = (float(r["beta"]) / float(r["se"])) ** 2
        ok = s in in_outcome  # harmonise_data drops variants missing from the outcome
        rows.append({"pair": pair, "gene": r["gene"], "region": r["region"], "SNP": s,
                     "EA": ea, "OA": oa, "beta": r["beta"], "se": r["se"],
                     "F": "%.2f" % F, "used_in_mr": str(bool(ok)).upper()})
        if ok:
            used.append(F)
    for oc in ("MDD", "PTSD"):
        assert full_n.get((pair, oc), len(used)) == len(used), (pair, oc, full_n.get((pair, oc)), len(used))
    summary.append({"pair": pair, "gene": rows[-1]["gene"], "region": rows[-1]["region"],
                    "n_clumped": len(snps), "n_used": len(used),
                    "F_min_used": "%.2f" % min(used), "F_max_used": "%.2f" % max(used),
                    "mean_F_used": "%.2f" % (sum(used) / len(used))})

for name, data, fields in (
        ("instrument_f_stats.tsv", rows, ["pair", "gene", "region", "SNP", "EA", "OA",
                                           "beta", "se", "F", "used_in_mr"]),
        ("instrument_f_summary.tsv", summary, ["pair", "gene", "region", "n_clumped", "n_used",
                                               "F_min_used", "F_max_used", "mean_F_used"])):
    with open(os.path.join(OUT, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    print(name, len(data), "rows")

allF = [float(r["F"]) for r in rows if r["used_in_mr"] == "TRUE"]
print("used instruments: %d, F range %.1f-%.1f (all > 10: %s)" % (
    len(allF), min(allF), max(allF), all(f > 10 for f in allF)))
