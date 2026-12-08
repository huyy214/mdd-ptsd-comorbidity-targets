# =====================================================================
# Fig S3-S9, step 1: split the combined Enrichr table of the seven STRING
# communities into the per-community tables that the figure script reads.
#
# Ported from C:/gpa_run/string_net_v2/gen_comm_annotations.py (version of
# 2026-11-30).  Changes to the original: the input and output locations
# come from the repository configuration, and the one-off backup of the
# earlier tables (*.bak_20261130) that the original script made is not
# reproduced.  The rows are copied unchanged.  The output keeps the original
# encoding (UTF-8 with BOM, CRLF line ends), so the files are byte-identical
# to the ones the figures of the paper were made from.
#
# Input : figS.enrichr_all_tsv  combined table
#                                community, size, library, term, overlap_n,
#                                overlap_genes, p, p_BH
# Output: results/figures/figS/annotation/comm{cid}_annotation_full.tsv
#                                library, term, overlap_n, overlap_genes, p, p_BH
#
# The Enrichr query itself (gene lists, userListId, download, BH adjustment
# inside each library) belongs to the enrichment / STRING network step.
#
# Run: cd code/figures/figS && python 01_split_annotation_tables.py
# =====================================================================
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, OUT, P, REPO, SCRATCH, STEP  # noqa: E402

import csv  # noqa: E402
import json  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

# The shared Python loader reports STEP = "figures" for scripts in nested
# folders, whereas the R loader reports the figure folder itself.  Use the
# figure folder as the step name so that config/extra/figS.json is read here
# in the same way as in the R scripts.
FIG = os.path.basename(os.path.dirname(os.path.abspath(__file__)))
if STEP != FIG:
    _extra = os.path.join(REPO, "config", "extra", FIG + ".json")
    if os.path.exists(_extra):
        with open(_extra, encoding="utf-8") as _fh:
            CFG.update(json.load(_fh))
    STEP = FIG


def repo_path(value):
    """Config values are absolute paths or relative to the repository root."""
    return value if os.path.isabs(value) else os.path.join(REPO, value)


# Figure scripts keep their outputs under results/figures/<figure>
# (the shared loader points OUT to results/<STEP>).
OUT = os.path.join(REPO, "results", "figures", STEP)

SRC = repo_path(P("figS.enrichr_all_tsv"))
DST = os.path.join(OUT, "annotation")
os.makedirs(DST, exist_ok=True)

FIELDS = ["library", "term", "overlap_n", "overlap_genes", "p", "p_BH"]

rows_by_comm = {}
with open(SRC, encoding="utf-8-sig", newline="") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        cid = int(r["community"])
        rows_by_comm.setdefault(cid, []).append(r)

for cid, rows in rows_by_comm.items():
    path = os.path.join(DST, "comm%d_annotation_full.tsv" % cid)
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in FIELDS})
    print("comm%d: %d rows -> %s" % (cid, len(rows), path))
print("done")
