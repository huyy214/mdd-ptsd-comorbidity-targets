# =====================================================================
# 09_enrichment / 06: compare a re-run with the archived Enrichr tables
#
# New verification script (not part of the original analysis). Enrichr
# libraries are updated by their providers, so a later re-run may return
# other terms or P values. The script compares results/09_enrichment with the
# archived tables in data/09_enrichment term by term and prints the numbers
# quoted in Results 3.3 and Table S11.
#
# Input : OUT/* (01 to 05) and REPO/data/09_enrichment/* (reference)
# Output: OUT/comparison_with_reference.tsv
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

REF = os.path.join(REPO, 'data', STEP)
rows_out = []


def rec(item, reference, rerun, status):
    rows_out.append((item, str(reference), str(rerun), status))
    print('%-46s | %-30s | %-62s | %s' % (item[:46], str(reference)[:30], str(rerun)[:62], status))


def read(path):
    with open(path, encoding='utf-8-sig', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def drift(name, run, ref, key, pads, genes, sigcol=None):
    """Compare two term tables: same rows (by key), overlapping genes, P values."""
    if not (run and ref):
        rec(name, 'archived table', 'file missing', 'NOT RUN')
        return
    r_run = {key(r): r for r in run}
    r_ref = {key(r): r for r in ref}
    only_run, only_ref = sorted(set(r_run) - set(r_ref)), sorted(set(r_ref) - set(r_run))
    common = sorted(set(r_run) & set(r_ref))
    g_bad = sum(1 for k in common if genes(r_run[k]) != genes(r_ref[k]))
    d_p = max((abs(float(r_run[k][pads[0]]) - float(r_ref[k][pads[0]])) / max(float(r_ref[k][pads[0]]), 1e-300)
               for k in common), default=0.0)
    d_a = max((abs(float(r_run[k][pads[1]]) - float(r_ref[k][pads[1]])) / max(float(r_ref[k][pads[1]]), 1e-300)
               for k in common), default=0.0)
    rec('%s: terms archived / re-run / shared' % name,
        '%d terms' % len(r_ref), '%d / %d / %d' % (len(r_ref), len(r_run), len(common)),
        'MATCH' if not only_run and not only_ref else 'MISMATCH')
    rec('%s: overlapping genes differing' % name, 0, g_bad, 'MATCH' if g_bad == 0 else 'MISMATCH')
    rec('%s: max relative difference P / adjusted P' % name, '0 / 0', '%.2g / %.2g' % (d_p, d_a),
        'MATCH' if max(d_p, d_a) <= 1e-9 else 'DRIFT')
    if sigcol is not None:
        ns_run = sum(1 for r in run if float(r[sigcol]) < 0.05)
        ns_ref = sum(1 for r in ref if float(r[sigcol]) < 0.05)
        flips = sum(1 for k in common if (float(r_run[k][sigcol]) < 0.05) != (float(r_ref[k][sigcol]) < 0.05))
        rec('%s: significant terms (adjP < 0.05)' % name, ns_ref, '%d (%d changed)' % (ns_run, flips),
            'MATCH' if ns_run == ns_ref and flips == 0 else 'MISMATCH')
    if only_run or only_ref:
        print('   terms only in re-run:', only_run[:8], '| only in archived:', only_ref[:8])


def by_ont(r):
    return (r['ont'], r['term'])


def by_lib(r):
    return (r['library'], r['term'])


def g10(r):
    return r['genes']


# ---- 1. the 10 target genes, GO 2023 / KEGG 2021 Human (Fig 4D, 4E) --------
f = 'enrichr_10_all.tsv'
run10 = read(os.path.join(OUT, f)) if os.path.exists(os.path.join(OUT, f)) else None
ref10 = read(os.path.join(REF, f)) if os.path.exists(os.path.join(REF, f)) else None
if run10 and ref10:
    same = sum(1 for a, b in zip(run10, ref10) if a != b) + abs(len(run10) - len(ref10))
    rec('Fig 4D/4E data file: rows differing', 0, same, 'MATCH' if same == 0 else 'MISMATCH')
for ont in ('BP', 'MF', 'CC', 'KEGG'):
    drift('10 genes %s' % ont, [r for r in run10 or [] if r['ont'] == ont],
          [r for r in ref10 or [] if r['ont'] == ont], by_ont, ('p', 'adjP'), g10, 'adjP')

# ---- 2. the 10 target genes, GO 2026 / KEGG 2026 (source of the text's 3.3e-4)
for tag in ('GO_BP', 'GO_CC', 'GO_MF', 'KEGG'):
    f = 'enrichr10_calibrated_%s_table.tsv' % tag
    a = read(os.path.join(OUT, f)) if os.path.exists(os.path.join(OUT, f)) else None
    b = read(os.path.join(REF, f)) if os.path.exists(os.path.join(REF, f)) else None
    if a and b:
        same = sum(1 for x, y in zip(a, b) if x != y) + abs(len(a) - len(b))
        rec('GO/KEGG 2026 top-10 table %s: rows differing' % tag, 0, same, 'MATCH' if same == 0 else 'MISMATCH')
    else:
        rec('GO/KEGG 2026 top-10 table %s' % tag, 'archived table', 'file missing (run 02)', 'NOT RUN')

# ---- 3. the 7 communities (Table S11, Fig S3 to S9) ----------------------
f = 'enrichr_7comm_all.tsv'
run7 = read(os.path.join(OUT, f)) if os.path.exists(os.path.join(OUT, f)) else None
ref7 = read(os.path.join(REF, f)) if os.path.exists(os.path.join(REF, f)) else None
for cid in range(1, 8):
    for lib in ('GO BP', 'GO CC', 'GO MF', 'KEGG'):
        sel = lambda rows: [r for r in (rows or []) if int(r['community']) == cid and r['library'] == lib]  # noqa: E731
        drift('community %d %s' % (cid, lib), sel(run7), sel(ref7), by_lib, ('p', 'p_BH'),
              lambda r: r['overlap_genes'], 'p_BH')
for cid in range(1, 8):
    f = 'comm%d_annotation_full.tsv' % cid
    a = read(os.path.join(OUT, f)) if os.path.exists(os.path.join(OUT, f)) else None
    b = read(os.path.join(REF, f)) if os.path.exists(os.path.join(REF, f)) else None
    if a and b:
        same = sum(1 for x, y in zip(a, b) if x != y) + abs(len(a) - len(b))
        rec('Fig S%d annotation table: rows differing' % (cid + 2), 0, same, 'MATCH' if same == 0 else 'MISMATCH')
    else:
        rec('Fig S%d annotation table' % (cid + 2), 'archived table', 'file missing (run 04)', 'NOT RUN')
f = 'S11_new_7comm.tsv'
a = read(os.path.join(OUT, f)) if os.path.exists(os.path.join(OUT, f)) else None
b = read(os.path.join(REF, f)) if os.path.exists(os.path.join(REF, f)) else None
if a and b:
    same = sum(1 for x, y in zip(a, b) if x != y) + abs(len(a) - len(b))
    rec('Table S11: rows differing', 0, same, 'MATCH' if same == 0 else 'MISMATCH')
else:
    rec('Table S11', 'archived table', 'file missing (run 05)', 'NOT RUN')

# ---- 4. numbers quoted in Table S11 -----------------------------------------
if run7:
    print('\nTable S11 (re-run): community | library | tested | significant | top term')
    for cid in range(1, 8):
        for lib in ('GO BP', 'GO CC', 'GO MF', 'KEGG'):
            rows = [r for r in run7 if int(r['community']) == cid and r['library'] == lib]
            if rows:
                best = min(rows, key=lambda r: float(r['p_BH']))
                print('  %d | %-6s | %3d | %3d | %s' % (cid, lib, len(rows),
                      sum(1 for r in rows if float(r['p_BH']) < 0.05), best['term'][:60]))

# ---- 5. numbers quoted in Results 3.3 (paragraph P57) ---------------------
print('\nResults 3.3 (re-run values; "figure data" = GO 2023 / KEGG 2021 run, "text" = main text)')
TEXT = {  # (ontology, term) -> (what the main text says, value quoted in the main text or None)
    ('KEGG', 'NF-kappa B signaling pathway'): ('CD40 and TRAF3 enriched (KEGG)', None),
    ('KEGG', 'Toll-like receptor signaling pathway'): ('CD40 and TRAF3 enriched (KEGG)', None),
    ('CC', 'CD40 Receptor Complex (GO:0035631)'): ('most significant GO CC term', 3.3e-4),
    ('CC', 'Glutamatergic Synapse (GO:0098978)'): ('LRFN5, DRD2 (glutamatergic synapse)', None),
    ('CC', 'Neuron Projection (GO:0043005)'): ('neuron projection', None),
    ('BP', 'Neuron Projection Morphogenesis (GO:0048812)'): ('TMEM106B, DRD2 (neuron projection)', None),
    ('BP', 'Chemical Synaptic Transmission (GO:0007268)'): ('synaptic transmission', None),
    ('BP', 'Chloride Transmembrane Transport (GO:1902476)'): ('SLC12A5 chloride transmembrane transport', None),
    ('BP', 'Chloride Ion Homeostasis (GO:0055064)'): ('SLC12A5 chloride ion homeostasis', None),
    ('MF', 'Potassium:Chloride Symporter Activity (GO:0015379)'): ('SLC12A5 K-Cl symporter activity', None),
}
lookup = {(r['ont'], r['term']): r for r in (run10 or [])}
for (ont, term), (what, quoted) in TEXT.items():
    r = lookup.get((ont, term))
    val = float(r['adjP']) if r else None
    if val is None:
        rec('P57 %s' % what, term, 'term not returned', 'MISMATCH')
        continue
    if quoted is None:
        rec('P57 %s' % what, term, '%s: adjP = %.3g, genes %s, %s' % (
            term, val, r['genes'], 'adjP < 0.05' if val < 0.05 else 'NOT significant'), 'INFO')
    else:
        rec('P57 %s (figure data file)' % what, 'text: %.1e' % quoted, '%.2e' % val,
            'MATCH' if abs(val - quoted) <= 0.05 * quoted else 'MISMATCH')
f26 = os.path.join(OUT, 'enrichr10_calibrated_GO_CC_table.tsv')
if os.path.exists(f26):
    r = next((x for x in read(f26) if x['Name'].startswith('CD40 Receptor Complex')), None)
    if r:
        val = float(r['Adjusted p-value'])
        rec('P57 CD40 receptor complex (GO CC 2026 run)', 'text: 3.3e-04', '%.2e' % val,
            'MATCH' if abs(val - 3.3e-4) <= 0.05 * 3.3e-4 else 'MISMATCH')

with open(os.path.join(OUT, 'comparison_with_reference.tsv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['item', 'reference', 'rerun', 'status'])
    w.writerows(rows_out)
n_bad = sum(1 for r in rows_out if r[3] in ('MISMATCH', 'DRIFT'))
print('\n%d items compared, %d mismatch / drift.' % (len(rows_out), n_bad))
