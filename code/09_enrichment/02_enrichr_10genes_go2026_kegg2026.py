# =====================================================================
# 09_enrichment / 02: Enrichr on the 10 target genes with the GO 2026 and
# KEGG 2026 libraries (top 10 terms per library, Enrichr adjusted P values)
#
# Port of C:\gpa_run\_enrichr10_submit.py, _enrichr10_fetch.py and
# _enrichr10_build.py (2026-11-16). Their output,
# gwas/gene_attribution/enrichment_enrichr/enrichr10_calibrated_*_table.tsv,
# is the source of the adjusted P quoted in Results 3.3 for the CD40 receptor
# complex (3.3e-4); Fig 4D/4E were drawn from the GO 2023 / KEGG 2021 run of
# script 01 instead.
# Changes to the originals: paths come from the repository configuration; the
# list is submitted by the shared client (the original POST was refused and the
# list was submitted through the browser); the libraries are fixed to the names
# of the original fetch script instead of being searched; the xlsx copy and the
# comparison with the superseded 11-gene result are not reproduced.
#
# Input : none (web query)
# Output: OUT/enrichr10_calibrated_{GO_BP,GO_CC,GO_MF,KEGG}_table.tsv
#         OUT/enrichr10_calibrated_raw.json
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
import math  # noqa: E402
import re  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

BASE = P('enrichr.base_url')
PROXY = P('enrichr.proxy')
TIMEOUT = int(P('enrichr.timeout'))

# The 10 protein-coding target genes (order of the original submit script)
GENES = ['CD40', 'SLC12A5', 'DRD2', 'TRAF3', 'LRFN5', 'TMEM106B', 'BAG5', 'B3GLCT', 'CNTF', 'MED19']
DESCRIPTION = 'convicted10_calibrated_20261116'
LIB2SHEET = [
    ('GO_Biological_Process_2026', 'GO_BP', 'enrichr10_calibrated_GO_BP_table.tsv'),
    ('GO_Cellular_Component_2026', 'GO_CC', 'enrichr10_calibrated_GO_CC_table.tsv'),
    ('GO_Molecular_Function_2026', 'GO_MF', 'enrichr10_calibrated_GO_MF_table.tsv'),
    ('KEGG_2026', 'KEGG', 'enrichr10_calibrated_KEGG_table.tsv'),
]

# ===== library statistics as served today (recorded for the log) =====
try:
    stats, _ = _enrichr_api.get_json(BASE + '/datasetStatistics', PROXY, TIMEOUT)
    for s in stats.get('statistics', []):
        if s.get('libraryName') in [x[0] for x in LIB2SHEET]:
            print('  %-30s terms=%s genes=%s' % (s['libraryName'], s.get('numTerms'), s.get('geneCoverage')))
except Exception as e:
    print('  datasetStatistics not available:', repr(e)[:100])

# ===== 1) submit the gene list =====
res, how = _enrichr_api.add_list(BASE, GENES, DESCRIPTION, PROXY, TIMEOUT)
lid = res['userListId']
print('addList via %s: userListId = %s, shortId = %s' % (how, lid, res.get('shortId')))

# ===== 2) enrich in the four libraries =====
out, fetched = {}, []
for lib, sheet, tsv in LIB2SHEET:
    rows, how = _enrichr_api.enrich(BASE, lid, lib, PROXY, TIMEOUT)
    out[lib] = {lib: rows}
    fetched.append(rows)
    print('  %-32s via %-6s rows=%d' % (lib, how, len(rows)))
seen = _enrichr_api.check_result_genes(fetched, GENES)
print('  genes appearing in the results: %d of %d' % (len(seen), len(GENES)))
with open(os.path.join(OUT, 'enrichr10_calibrated_raw.json'), 'w', encoding='utf-8') as fh:
    json.dump({'userListId': lid, 'results': out}, fh, ensure_ascii=False)


def parse_rows(lib):
    rows = []
    for r in out[lib][lib]:
        # API layout: [rank, term, p, odds ratio, combined score, genes, adjP, oldP, oldAdjP]
        term = r[1]
        p = float(r[2])
        genes = next((x for x in r if isinstance(x, list)), [])
        nums = [x for x in r[3:] if isinstance(x, (int, float))]
        a, b = nums[0], nums[1]
        # check combined = odds ratio * (-ln p)
        expect = a * (-math.log(p))
        is_or_combined = abs(b - expect) / max(b, 1e-12) < 0.02
        adjp = None
        for x in nums[2:]:
            if 0 < x <= 1 and x >= p:
                adjp = x
                break
        rows.append({'term': term, 'p': p, 'adjp': adjp, 'or': a, 'combined': b,
                     'genes': genes, 'layout_ok': is_or_combined})
    return rows


# ===== 3) top 10 per library (original _enrichr10_build.py) =====
print('== layout check + top 10 ==')
tables = {}
for lib, sheet, tsv in LIB2SHEET:
    rows = parse_rows(lib)
    ok = sum(1 for r in rows if r['layout_ok'])
    print('%-30s rows=%d  combined=OR*(-lnP) holds for %d/%d  first adjp=%s' % (
        lib, len(rows), ok, len(rows), ('%.4g' % rows[0]['adjp']) if rows[0]['adjp'] else 'NA'))
    assert all(r['adjp'] is not None for r in rows), 'adjp not parsed'
    rows.sort(key=lambda r: (r['adjp'], r['p']))
    tables[sheet] = rows[:10]

for lib, sheet, tsv in LIB2SHEET:
    with open(os.path.join(OUT, tsv), 'w', newline='', encoding='utf-8-sig') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['Index', 'Name', 'P-value', 'Adjusted p-value', 'Odds Ratio',
                    'Combined score', 'Overlap', 'Genes'])
        for i, r in enumerate(tables[sheet], 1):
            w.writerow([i, r['term'], r['p'], r['adjp'], r['or'], r['combined'],
                        len(r['genes']), ';'.join(sorted(r['genes']))])
    print('TSV written:', tsv)
