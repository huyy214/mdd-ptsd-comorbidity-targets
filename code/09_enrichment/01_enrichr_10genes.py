# =====================================================================
# 09_enrichment / 01: Enrichr on the 10 protein-coding target genes
# (Results 3.3, Fig 4D and 4E)
#
# Reconstructed port of the Enrichr run of 2026-11-25 that produced
# C:\gpa_run\enrichr_10_all.tsv, the data file of Fig 4D/4E (read by
# fig/<project>/Fig4_D_10.R as E <- fread("C:/gpa_run/enrichr_10_all.tsv")).
# The script that built that file was not kept; the request route, the
# libraries and the row parsing are those of C:\gpa_run\_enrichr_check.py
# (same day), and the table layout was taken from the archived file:
#   ont, term, n, genes, p, adjP, query
#   blocks in the order BP, MF, CC, KEGG; rows in the order returned by Enrichr;
#   n and genes = number and names of the overlapping genes (order of Enrichr,
#   joined with ';'); p = Enrichr P value (row[2]); adjP = Enrichr adjusted
#   P value (row[6]; equals a Benjamini-Hochberg correction over the returned
#   terms of the library); query = size of the gene list.
# The archived file is reproduced row for row (344 rows).
#
# Input : none (web query); gene list and libraries are those of the paper
# Output: OUT/enrichr_10_all.tsv    data of Fig 4D and 4E
#         OUT/enrichr_10_raw.json   raw Enrichr responses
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

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

BASE = P('enrichr.base_url')
PROXY = P('enrichr.proxy')
TIMEOUT = int(P('enrichr.timeout'))

# The 10 protein-coding genes supported by eQTL colocalization (Table 1); the
# order is that of the original submit script (_enrichr10_submit.py).
GENES = ['CD40', 'SLC12A5', 'DRD2', 'TRAF3', 'LRFN5', 'TMEM106B', 'BAG5', 'B3GLCT', 'CNTF', 'MED19']
DESCRIPTION = 'repo_10_protein_coding_targets'
# Enrichr libraries of the archived file: GO 2023 and KEGG 2021 Human.
LIBS = [('BP', 'GO_Biological_Process_2023'),
        ('MF', 'GO_Molecular_Function_2023'),
        ('CC', 'GO_Cellular_Component_2023'),
        ('KEGG', 'KEGG_2021_Human')]

# ===== 1) submit the gene list =====
res, how = _enrichr_api.add_list(BASE, GENES, DESCRIPTION, PROXY, TIMEOUT)
lid = res['userListId']
print('addList via %s: userListId = %s, shortId = %s, %d genes submitted' % (
    how, lid, res.get('shortId'), len(GENES)))

# ===== 2) enrich in the four libraries =====
all_rows, raw, fetched = [], {}, []
for ont, lib in LIBS:
    rows, how = _enrichr_api.enrich(BASE, lid, lib, PROXY, TIMEOUT)
    raw[lib] = {lib: rows}
    fetched.append(rows)
    print('  %-32s via %-6s rows=%d  adjP<0.05: %d' % (
        lib, how, len(rows), sum(1 for r in rows if len(r) > 6 and r[6] < 0.05)))
    for r in rows:
        if len(r) < 6:
            continue
        genes = next((x for x in r if isinstance(x, list)), [])
        all_rows.append({
            'ont': ont,
            'term': r[1],
            'n': len(genes),
            'genes': ';'.join(genes),
            'p': float(r[2]),
            'adjP': float(r[6]),
            'query': len(GENES),
        })

# integrity check: every overlapping gene must come from the submitted list
seen = _enrichr_api.check_result_genes(fetched, GENES)
print('  genes appearing in the results: %d of %d' % (len(seen), len(GENES)))

with open(os.path.join(OUT, 'enrichr_10_raw.json'), 'w', encoding='utf-8') as fh:
    json.dump({'userListId': lid, 'results': raw}, fh, ensure_ascii=False)
with open(os.path.join(OUT, 'enrichr_10_all.tsv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=['ont', 'term', 'n', 'genes', 'p', 'adjP', 'query'], delimiter='\t')
    w.writeheader()
    w.writerows(all_rows)
print('Saved: enrichr_10_all.tsv (%d rows: %s) and enrichr_10_raw.json' % (
    len(all_rows), ', '.join('%s %d' % (o, sum(1 for r in all_rows if r['ont'] == o)) for o, _ in LIBS)))
