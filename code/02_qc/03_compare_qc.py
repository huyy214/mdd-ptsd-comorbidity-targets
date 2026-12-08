# -*- coding: utf-8 -*-
# =====================================================================
# Step 02_qc: verification script (new in the repository port, 2026-12-08).
# Compares the re-run QC outputs of 01_qc_pipeline.py with
#   (a) the archived original QC outputs of the project and
#   (b) the variant counts of Table S1 (raw -> after QC; the third number
#       of the table, "HapMap3 non-missing variants", is produced by the
#       munge step and is checked in code/03_ldsc/08_check_tables.py).
# For every trait: number of rows, header, first rows and the MD5 of the
# decompressed content of both files.
# Output: <OUT>/qc_comparison.tsv, <OUT>/tableS1_qc_counts.tsv
# =====================================================================
import gzip
import hashlib
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

RERUN_DIR = CFG["qc"].get("out_dir") or SCRATCH
ORIG_DIR = CFG["qc"].get("original_dir") or P("gwas.qc")
TRAITS = ['MDD', 'AMD', 'Cataract', 'PTSD']
N_FIRST = 10          # number of first data rows compared line by line

# Table S1, variant counts column: raw -> after QC (the third number comes from munge)
PAPER = {
    'MDD':      (8483301, 7756526),
    'PTSD':     (6545577, 6545577),
    'AMD':      (11412094, 8608313),
    'Cataract': (23493552, 10256654),
}


def md5_decompressed(path):
    h = hashlib.md5()
    with gzip.open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()


def head(path, n):
    """header + first n data rows of a gzipped TSV"""
    with gzip.open(path, 'rt', encoding='utf-8') as f:
        rows = [f.readline().rstrip('\n') for _ in range(n + 1)]
    return rows[0], rows[1:]


def count_rows(path):
    with gzip.open(path, 'rt', encoding='utf-8') as f:
        f.readline()
        return sum(1 for _ in f)


rows = []
for t in TRAITS:
    fn = t + '.qc.tsv.gz'
    rerun, orig = os.path.join(RERUN_DIR, fn), os.path.join(ORIG_DIR, fn)
    r = {'trait': t, 'file': fn}
    if not (os.path.exists(rerun) and os.path.exists(orig)):
        r['status'] = 'MISSING INPUT: ' + ('; '.join(p for p in (rerun, orig) if not os.path.exists(p)))
        rows.append(r)
        continue
    h_new, d_new = head(rerun, N_FIRST)
    h_old, d_old = head(orig, N_FIRST)
    r['rows_rerun'] = count_rows(rerun)
    r['rows_original'] = count_rows(orig)
    r['header_identical'] = (h_new == h_old)
    r['first_rows_identical'] = (d_new == d_old)
    r['md5_rerun'] = md5_decompressed(rerun)
    r['md5_original'] = md5_decompressed(orig)
    r['content_identical'] = (r['md5_rerun'] == r['md5_original'])
    r['first_row'] = d_new[0] if d_new else ''
    ok = (r['rows_rerun'] == r['rows_original'] and r['header_identical']
          and r['first_rows_identical'] and r['content_identical'])
    r['status'] = 'IDENTICAL' if ok else 'DIFFERENT'
    rows.append(r)

cols = ['trait', 'file', 'rows_rerun', 'rows_original', 'header_identical', 'first_rows_identical',
        'content_identical', 'md5_rerun', 'md5_original', 'status', 'first_row']
with open(os.path.join(OUT, 'qc_comparison.tsv'), 'w', encoding='utf-8', newline='') as fo:
    fo.write('\t'.join(cols) + '\n')
    for r in rows:
        fo.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')

# ---- Table S1: raw -> after QC, from the counters written by 01_qc_pipeline.py
# (keyed by the output file name: the pipeline labels the cataract job "CATARACT")
summ = {}
with open(os.path.join(OUT, 'qc_summary.tsv'), encoding='utf-8') as f:
    hdr = f.readline().rstrip('\n').split('\t')
    for ln in f:
        v = ln.rstrip('\n').split('\t')
        r = dict(zip(hdr, v))
        summ[os.path.basename(r['output']).split('.')[0]] = r

t1 = []
for t in TRAITS:
    s = summ.get(t)
    if s is None:
        t1.append((t, '', '', PAPER[t][0], PAPER[t][1], 'NOT RE-RUN'))
        continue
    raw, kept = int(s['total']), int(s['kept'])
    m_raw = 'MATCH' if raw == PAPER[t][0] else 'MISMATCH'
    m_qc = 'MATCH' if kept == PAPER[t][1] else 'MISMATCH'
    t1.append((t, raw, kept, PAPER[t][0], PAPER[t][1], m_raw + ' / ' + m_qc))
with open(os.path.join(OUT, 'tableS1_qc_counts.tsv'), 'w', encoding='utf-8', newline='') as fo:
    fo.write('trait\traw_rerun\tafter_qc_rerun\traw_paper\tafter_qc_paper\tstatus(raw / after QC)\n')
    for x in t1:
        fo.write('\t'.join(str(v) for v in x) + '\n')

print('== re-run vs archived original QC outputs')
for r in rows:
    print(r['trait'], '|', r['status'], '| rows rerun/original:', r.get('rows_rerun'), '/',
          r.get('rows_original'), '| header', r.get('header_identical'), '| first rows',
          r.get('first_rows_identical'), '| content', r.get('content_identical'))
    print('   first row:', r.get('first_row', ''))
print('== Table S1 variant counts (raw -> after QC)')
for x in t1:
    print(*x, sep=' | ')
