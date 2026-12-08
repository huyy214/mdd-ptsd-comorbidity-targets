# =====================================================================
# 09_enrichment / 04: per-community annotation tables behind Fig S3 to S9
#
# Ported from C:\gpa_run\string_net_v2\gen_comm_annotations.py (2026-11-30).
# Changes to the original: input and output folders come from the repository
# configuration; the original wrote into C:\gpa_run\md\fig\data_comm and kept
# .bak copies of earlier files (not reproduced).
#
# Input : OUT/enrichr_7comm_all.tsv   (03_enrichr_communities.py)
# Output: OUT/comm{1..7}_annotation_full.tsv   library, term, overlap_n,
#         overlap_genes, p, p_BH   (all terms of the four libraries)
# =====================================================================
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, OUT, P, REPO, SCRATCH, STEP  # noqa: E402,F401

import csv  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

SRC = os.path.join(OUT, 'enrichr_7comm_all.tsv')

rows_by_comm = {}
with open(SRC, encoding='utf-8-sig') as fh:
    rd = csv.DictReader(fh, delimiter='\t')
    for r in rd:
        cid = int(r['community'])
        rows_by_comm.setdefault(cid, []).append(r)

for cid, rows in rows_by_comm.items():
    path = os.path.join(OUT, 'comm%d_annotation_full.tsv' % cid)
    with open(path, 'w', newline='', encoding='utf-8-sig') as fh:
        w = csv.DictWriter(fh, fieldnames=['library', 'term', 'overlap_n', 'overlap_genes', 'p', 'p_BH'],
                           delimiter='\t')
        w.writeheader()
        for r in rows:
            w.writerow({'library': r['library'], 'term': r['term'],
                        'overlap_n': r['overlap_n'], 'overlap_genes': r['overlap_genes'],
                        'p': r['p'], 'p_BH': r['p_BH']})
    print('comm%d: %d rows -> %s' % (cid, len(rows), path))
print('done')
