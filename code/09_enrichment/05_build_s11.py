# =====================================================================
# 09_enrichment / 05: Table S11 (GO and KEGG annotation summary of the 7
# Louvain communities)
#
# Ported from the S11 part of C:\gpa_run\string_net_v2\gen_s10_s11.py
# (2026-11-30); its S10 part is code/10_string_network/03_build_s10.py.
# Changes to the original: input and output folders come from the repository
# configuration. Counting and formatting are unchanged.
#
# Input : OUT/enrichr_7comm_all.tsv   (03_enrichr_communities.py)
# Output: OUT/S11_new_7comm.tsv   community, library, tested, significant,
#         top_term   (28 rows; the supplementary table is a translated copy)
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

# ===== S11: 7-community enrichment summary =====
LIBS = ['GO BP', 'GO CC', 'GO MF', 'KEGG']
SIZES = {1: 9, 2: 16, 3: 17, 4: 26, 5: 9, 6: 9, 7: 3}

# read the full table
all_rows = []
with open(os.path.join(OUT, 'enrichr_7comm_all.tsv'), encoding='utf-8-sig') as fh:
    rd = csv.DictReader(fh, delimiter='\t')
    for r in rd:
        all_rows.append(r)

s11_rows = []
for cid in sorted(SIZES.keys()):
    for lib in LIBS:
        rows = [r for r in all_rows if int(r['community']) == cid and r['library'] == lib]
        sig = sum(1 for r in rows if float(r['p_BH']) < 0.05)
        if rows:
            best = min(rows, key=lambda r: float(r['p_BH']))
            top_term = best['term']
        else:
            top_term = ''
        s11_rows.append({
            'community': '%d (%d genes)' % (cid, SIZES[cid]),
            'library': {'GO BP': 'GO Biological Process', 'GO CC': 'GO Cellular Component',
                        'GO MF': 'GO Molecular Function', 'KEGG': 'KEGG Pathway'}[lib],
            'tested': len(rows),
            'significant': sig,
            'top_term': top_term
        })

with open(os.path.join(OUT, 'S11_new_7comm.tsv'), 'w', newline='', encoding='utf-8-sig') as fh:
    w = csv.DictWriter(fh, fieldnames=['community', 'library', 'tested', 'significant', 'top_term'], delimiter='\t')
    w.writeheader()
    for r in s11_rows:
        w.writerow(r)
print('S11: %d rows saved' % len(s11_rows))

# ===== print S11 for inspection =====
print('\n===== S11 Preview =====')
for r in s11_rows:
    print('%-16s %-26s %5s %5s  %s' % (r['community'], r['library'],
          r['tested'], r['significant'], r['top_term'][:55]))
