# 07_eqtl_coloc, script 04: summary table of the supported genes (PP.H4 > 0.7 in at least one
# brain region). Ported from _make_summary11.py (2026-11-16). Origin and changes: see README.md.
# Build the final 11-gene conviction summary table
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import csv
from collections import defaultdict

rows = list(csv.DictReader(open(os.path.join(OUT, "step2_eqtl_coloc_results.tsv"), encoding="utf-8"), delimiter="\t"))
cand = {r["symbol"]: r for r in csv.DictReader(open(os.path.join(OUT, "step1_candidate_genes.tsv"), encoding="utf-8"), delimiter="\t")}

byg = defaultdict(list)
for r in rows:
    if float(r["PP.H4"]) > 0.7:
        byg[r["symbol"]].append(r)

out = []
for sym, hits in byg.items():
    hits.sort(key=lambda r: -float(r["PP.H4"]))
    c = cand.get(sym, {})
    out.append(dict(
        symbol=sym,
        entrez=c.get("entrez", ""),
        locus=c.get("locus", ""),
        n_brain_regions=len(hits),
        brain_regions="; ".join(h["tissue"].replace("Brain_", "").replace("_basal_ganglia", "") for h in hits),
        max_PP_H4=max(float(h["PP.H4"]) for h in hits),
        best_snps="; ".join(sorted({h["best_snp"] for h in hits})),
        eqtl_map_evidence=c.get("eqtl_snps", ""),
        mapping=c.get("mapping", ""),
    ))
out.sort(key=lambda r: -r["n_brain_regions"])
OUT_FILE = os.path.join(OUT, "convicted11_genes_summary.tsv")
with open(OUT_FILE, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(out)
for r in out:
    print(f"{r['symbol']:12s} {r['n_brain_regions']:2d} regions  maxH4={r['max_PP_H4']:.3f}  {r['brain_regions'][:70]}")
