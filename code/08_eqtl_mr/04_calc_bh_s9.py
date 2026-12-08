# -*- coding: utf-8 -*-
# 08_eqtl_mr, script 04: Benjamini-Hochberg adjusted IVW P values of Table S9 (20 tests in the
# representative regions) and of the 46-test variant (all pairs except AC110781.3).
# Ported from calc_bh_s9.py (2026-12-08, added to Table S9 on that day).
# Origin and changes: see README.md.
# BH adjusted P for the 20 tests shown in S9 (representative region per gene), full precision
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import csv, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')

RESULTS = os.path.join(OUT, "eqtl_mr_full_results.tsv")          # script 03
OUT_FILE = os.path.join(OUT, "s9_bh.json")

rows = list(csv.DictReader(open(RESULTS, encoding='utf-8'), delimiter='\t'))
full = {}
for r in rows:
    full[(r['symbol'], r['outcome'], r['region'])] = float(r['IVW_p'])

# S9 rows (same in both SI versions): gene, direction, results-file region
S9 = [
    ('B3GALTL', 'MDD', 'Cortex'), ('B3GALTL', 'PTSD', 'Cortex'),
    ('BAG5', 'MDD', 'Cerebellum'), ('BAG5', 'PTSD', 'Cerebellum'),
    ('CD40', 'MDD', 'Cortex'), ('CD40', 'PTSD', 'Cortex'),
    ('CNTF', 'MDD', 'Cortex'), ('CNTF', 'PTSD', 'Cortex'),
    ('LRFN5', 'MDD', 'Cerebellar_Hemisphere'), ('LRFN5', 'PTSD', 'Cerebellar_Hemisphere'),
    ('SLC12A5', 'MDD', 'Putamen_basal_ganglia'), ('SLC12A5', 'PTSD', 'Putamen_basal_ganglia'),
    ('TMEM106B', 'MDD', 'Cerebellum'), ('TMEM106B', 'PTSD', 'Cerebellum'),
    ('TRAF3', 'MDD', 'Spinal_cord_cervical_c-1'), ('TRAF3', 'PTSD', 'Spinal_cord_cervical_c-1'),
    ('DRD2', 'MDD', 'Cerebellar_Hemisphere'), ('DRD2', 'PTSD', 'Cerebellar_Hemisphere'),
    ('MED19', 'MDD', 'Cerebellar_Hemisphere'), ('MED19', 'PTSD', 'Cerebellar_Hemisphere'),
]
print('all regions in results file:', sorted(set(r['region'] for r in rows)))
print('all symbols:', sorted(set(r['symbol'] for r in rows)))
print()

def bh(pvals):
    """Benjamini-Hochberg adjusted P (step-up), returns dict index -> adj p."""
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    adj = [0.0] * n
    running = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        running = min(running, pvals[i] * n / rank)
        adj[i] = running
    return adj

keys, p = [], []
for g, o, reg in S9:
    k = (g, o, reg)
    if k not in full:
        print('MISSING in results file:', k)
        continue
    keys.append(k); p.append(full[k])
adj20 = bh(p)

# reference: BH over all non-AC110781.3 combinations (46 tests)
allp = [float(r['IVW_p']) for r in rows if r['symbol'] != 'AC110781.3']
adj_all = bh(allp)
idx46 = {}
j = 0
for r in rows:
    if r['symbol'] == 'AC110781.3':
        continue
    idx46[(r['symbol'], r['outcome'], r['region'])] = adj_all[j]; j += 1

def fmt(x):
    if x < 0.001:
        m, e = ('%.1e' % x).split('e')
        return '%s×10−%d' % (m, int(e))
    return '%.3f' % x

print('%-9s %-5s %-28s %-11s %-11s %-11s | %-11s' % ('gene', 'dir', 'region', 'P raw', 'P raw tbl', 'adjP(20)', 'adjP(46)'))
out = []
for k, pv, a in zip(keys, p, adj20):
    print('%-9s %-5s %-28s %-11.3g %-11s %-11s | %-11.3g' % (k[0], k[1], k[2], pv, fmt(pv), fmt(a), idx46[k]))
    out.append((k, pv, a, idx46[k]))
print()
g8 = ['LRFN5', 'SLC12A5', 'TMEM106B', 'BAG5', 'TRAF3', 'CD40', 'CNTF', 'B3GALTL']
for fam, col in (('adjP(20)', 2), ('adjP(46)', 3)):
    both = [g for g in g8 if all(x[col] < 0.05 for x in out if x[0][0] == g)]
    print('%s: genes with both directions < 0.05 -> %d %s' % (fam, len(both), both))
print('max adjP(20) among the 8 genes:', max(x[2] for x in out if x[0][0] in g8))
print('max adjP(46) among the 8 genes:', max(x[3] for x in out if x[0][0] in g8))

json.dump([(k[0], k[1], k[2], pv, a, b) for k, pv, a, b in out],
          open(OUT_FILE, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print('saved', OUT_FILE)
