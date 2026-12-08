# =====================================================================
# 09_enrichment / 03: Enrichr on the 7 Louvain communities of the STRING
# network (Table S11, Fig S3 to S9)
#
# Port of C:\gpa_run\string_net_v2\enrichr_submit.py and
# fetch_all_enrichr.py (2026-11-30). Changes to the originals: submission and
# retrieval are one script (the original fetch script carried hard-coded
# userListIds), the list is sent by the shared client one gene per line (see
# _enrichr_api.py), paths come from the repository configuration, and the
# gene lists are compared with the community table of step 10_string_network
# (a warning only). Gene lists, libraries, parsing and the Benjamini-Hochberg
# correction are unchanged. The adjusted P (p_BH) is recomputed here over all
# returned terms of each library, as in the original; it is therefore not the
# "adjusted p" column of the Enrichr response.
#
# Input : none (web query); the 7 gene lists are those of the original script
# Output: OUT/enrichr_7comm_all.tsv   community, size, library, term, overlap_n,
#                                      overlap_genes, p, p_BH  (2344 rows)
#         OUT/enrichr_7comm_raw.json  raw rows, key "<community>_<library>"
#         OUT/enrichr_7comm_ids.json  userListId of every submitted list
# =====================================================================
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, OUT, P, REPO, SCRATCH, STEP  # noqa: E402,F401
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _enrichr_api  # noqa: E402

import csv  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

BASE = P('enrichr.base_url')
PROXY = P('enrichr.proxy')
TIMEOUT = int(P('enrichr.timeout'))

LIBS = {
    'GO_Biological_Process_2023': 'GO BP',
    'GO_Cellular_Component_2023': 'GO CC',
    'GO_Molecular_Function_2023': 'GO MF',
    'KEGG_2021_Human': 'KEGG',
}
SIZES = {1: 9, 2: 16, 3: 17, 4: 26, 5: 9, 6: 9, 7: 3}

# Louvain communities of the paper (results/10_string_network/communities.tsv)
COMMUNITIES = {
    1: 'GRN TARDBP CHMP2B TMEM192 BTNL8 LMAN2L TMEM106B C9orf72 TMEM106C',
    2: 'OSM LIF IL11 CTF1 IL13 CLCF1 IL27 CNTF IL6R IL31 CNTFR IL6ST IL6 BDNF LIFR CRLF1',
    3: 'STUB1 DNAJB1 LRRK2 HSPA4 BAG5 MAPT BAG2 DNAJB4 HSPA1B HSPA1A LRRK1 HSPA2 DNAJC7 HSPA8 BAG1 ABL2 MAD1L1',
    4: 'LTBR TRAF2 TICAM1 HTRA2 TANK TRAF5 BIRC3 CD80 TNFRSF13C RNF31 TBK1 CD86 TRAF3IP2 CHUK CD40LG CD40 TRAF1 TRAF3 EDA2R TNF MAVS IKBKB TRAF6 IKBKE BIRC2 MAP3K14',
    5: 'WNK4 DGUOK WNK1 WNK3 STK39 NUFIP1 SLC12A5 SLC12A4 GABRA1',
    6: 'CFP THBS1 ADAMTS18 RXFP2 POFUT2 B3GLCT ADAMTSL1 SPON1 ADAMTS9',
    7: 'LRFN5 DLG4 PTPRS',
}


def bh_adjust(pvals):
    n = len(pvals)
    if n == 0:
        return []
    indexed = sorted(range(n), key=lambda i: pvals[i])
    q = [0] * n
    q[indexed[-1]] = pvals[indexed[-1]]
    for k in range(n - 2, -1, -1):
        i = indexed[k]
        q[i] = min(q[indexed[k + 1]], pvals[i] * n / (k + 1))
    return [min(1, v) for v in q]


# ===== optional consistency check against the community table of step 10 =====
comm_file = os.path.join(REPO, 'results', '10_string_network', 'communities.tsv')
mine = {cid: set(g.upper() for g in genes.split()) for cid, genes in COMMUNITIES.items()}
if os.path.exists(comm_file):
    with open(comm_file) as fh:
        table = {}
        for r in csv.DictReader(fh):
            table.setdefault(int(r['community']), set()).add(r['node'].upper())
    same = sorted(map(sorted, table.values())) == sorted(map(sorted, mine.values()))
    print('Gene lists vs %s: %s' % (comm_file, 'same communities' if same else
                                    'DIFFERENT COMMUNITIES (the archived lists are used)'))
    if not same:
        for cid in sorted(mine):
            best = max(table, key=lambda k: len(table[k] & mine[cid]))
            print('   community %d vs step 10 community %d: only in this script %s, only in step 10 %s' % (
                cid, best, sorted(mine[cid] - table[best]), sorted(table[best] - mine[cid])))
else:
    print('No community table of step 10 found (%s); the archived gene lists are used.' % comm_file)

# ===== 1) submit the 7 lists (original enrichr_submit.py) =====
user_list_ids = {}
for cid, genes in COMMUNITIES.items():
    desc = 'repo_string_community_%d' % cid
    res, how = _enrichr_api.add_list(BASE, genes.split(), desc, PROXY, TIMEOUT)
    user_list_ids[cid] = res['userListId']
    print('Community %d: submitted OK via %s, userListId=%s' % (cid, how, res['userListId']))
    time.sleep(1)

# ===== 2) fetch and process (original fetch_all_enrichr.py) =====
print('\n=== All submitted, fetching results ===')
all_rows = []
raw_data = {}
fetched = []
for cid in sorted(user_list_ids.keys()):
    lid = user_list_ids[cid]
    for lib_api, lib_label in LIBS.items():
        rows_raw, how = _enrichr_api.enrich(BASE, lid, lib_api, PROXY, TIMEOUT)
        raw_data['%d_%s' % (cid, lib_label)] = rows_raw
        fetched.append(rows_raw)

        # parse: [rank, term, p, odds ratio, combined score, [genes], adjP, oldP, oldAdjP]
        parsed = []
        for r in rows_raw:
            if len(r) < 6:
                continue
            term = r[1]
            p = float(r[2])
            genes = next((x for x in r if isinstance(x, list)), [])
            parsed.append({
                'term': term, 'p': p, 'overlap_n': len(genes),
                'overlap_genes': ';'.join(sorted(genes))
            })

        # BH within the library
        pvals = [x['p'] for x in parsed]
        qs = bh_adjust(pvals)
        for i, x in enumerate(parsed):
            x['p_BH'] = qs[i]

        for x in parsed:
            all_rows.append({
                'community': cid, 'size': SIZES[cid], 'library': lib_label,
                'term': x['term'], 'overlap_n': x['overlap_n'],
                'overlap_genes': x['overlap_genes'],
                'p': x['p'], 'p_BH': x['p_BH']
            })

        print('Comm%d %-6s: %d terms, sig(BH<0.05)=%d' % (cid, lib_label, len(parsed),
              sum(1 for x in parsed if x['p_BH'] < 0.05)))

seen = _enrichr_api.check_result_genes(fetched, [g for v in COMMUNITIES.values() for g in v.split()])
print('genes appearing in the results:', len(seen))

# ===== 3) save =====
with open(os.path.join(OUT, 'enrichr_7comm_all.tsv'), 'w', newline='', encoding='utf-8-sig') as fh:
    w = csv.DictWriter(fh, fieldnames=['community', 'size', 'library', 'term',
                                        'overlap_n', 'overlap_genes', 'p', 'p_BH'], delimiter='\t')
    w.writeheader()
    for r in all_rows:
        w.writerow(r)
with open(os.path.join(OUT, 'enrichr_7comm_raw.json'), 'w') as fh:
    json.dump(raw_data, fh)
with open(os.path.join(OUT, 'enrichr_7comm_ids.json'), 'w') as fh:
    json.dump(user_list_ids, fh)

# ===== S11 summary as printed by the original =====
print('\n===== S11 summary =====')
print('Comm | Library | Tested | Significant | Top term (lowest BH)')
for cid in sorted(user_list_ids.keys()):
    for lib_label in LIBS.values():
        rows = [r for r in all_rows if r['community'] == cid and r['library'] == lib_label]
        sig = sum(1 for r in rows if r['p_BH'] < 0.05)
        if rows:
            best = min(rows, key=lambda r: r['p_BH'])
            print('%d(%d) | %s | %d | %d | %s' % (cid, SIZES[cid], lib_label,
                  len(rows), sig, best['term'][:60]))

print('saved: enrichr_7comm_all.tsv, enrichr_7comm_raw.json, enrichr_7comm_ids.json')
