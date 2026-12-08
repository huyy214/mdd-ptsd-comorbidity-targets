# =====================================================================
# 10_string_network / 03: Table S10 (89 genes with community, degree, betweenness)
#
# Ported from the S10 part of C:\gpa_run\string_net_v2\gen_s10_s11.py
# (2026-11-30); its S11 part is code/09_enrichment/05_build_s11.py.
# Changes to the original: input and output folders come from the repository
# configuration. Sorting and number formatting are unchanged (betweenness is
# rounded to 4 decimals and printed as <0.0001 below 0.0001).
#
# Input : OUT/communities.tsv, OUT/rank_metrics_89.csv   (02_network_analysis.R)
# Output: OUT/S10_new_89genes.tsv   gene, community, degree, betweenness
#         (UTF-8 with BOM, as the original; the supplementary table is a
#         translated copy of this file)
# =====================================================================
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import OUT, P, REPO, SCRATCH, STEP  # noqa: E402,F401

import csv  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

# ===== S10: 89 genes with community + degree + betweenness =====
# read communities.tsv
comm_map = {}
with open(os.path.join(OUT, 'communities.tsv')) as fh:
    rd = csv.DictReader(fh)
    for r in rd:
        comm_map[r['node']] = int(r['community'])

# read rank_metrics (degree + betweenness)
metrics = {}
with open(os.path.join(OUT, 'rank_metrics_89.csv')) as fh:
    rd = csv.DictReader(fh)
    for r in rd:
        metrics[r['node']] = {
            'deg': int(r['deg']),
            'bt': float(r['bt']),
            'is_target': r['is_target'] in ('True', 'TRUE', 'true')
        }

# build the S10 rows
s10_rows = []
for node in sorted(comm_map.keys(), key=lambda n: (comm_map[n], -metrics.get(n, {}).get('bt', 0))):
    m = metrics.get(node, {'deg': 0, 'bt': 0, 'is_target': False})
    s10_rows.append({
        'gene': node,
        'community': comm_map[node],
        'degree': m['deg'],
        'betweenness': '%.4f' % m['bt'] if m['bt'] >= 0.0001 else '<0.0001'
    })

with open(os.path.join(OUT, 'S10_new_89genes.tsv'), 'w', newline='', encoding='utf-8-sig') as fh:
    w = csv.DictWriter(fh, fieldnames=['gene', 'community', 'degree', 'betweenness'], delimiter='\t')
    w.writeheader()
    for r in s10_rows:
        w.writerow(r)
print('S10: %d genes saved' % len(s10_rows))
