# -*- coding: utf-8 -*-
# =====================================================================
# Step 03_ldsc: verification script (new in the repository port, 2026-12-08).
# Compares the re-run outputs with
#   (1) Table S1, variant counts raw -> after QC -> HapMap3 non-missing
#       (raw and after QC from results/02_qc/qc_summary.tsv, HapMap3 from the
#       re-run munge logs),
#   (2) Table S2 A (univariate estimates) and S2 B (six pairs),
#   (3) the values quoted in the manuscript (Results 3.1),
#   (4) the archived outputs of the original run (munged files: MD5 of the
#       decompressed content; munge and rg logs: all lines except paths and
#       time stamps), if config/extra/03_ldsc.json gives their folders.
# Formatting of the re-run values = code/03_ldsc/07_make_table_s2.py.
# Output: <OUT>/paper_check.tsv
# =====================================================================
import csv
import gzip
import hashlib
import os
import re
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

WORK = CFG["ldsc"].get("work_dir") or SCRATCH
ORIG_MUNGED = CFG["ldsc"].get("original_munged_dir") or ""
ORIG_RG = CFG["ldsc"].get("original_rg_log_dir") or ""

# ---------------- paper values (Table S1, S2; Results 3.1) ----------------
S1 = {'MDD': (8483301, 7756526, 1163383), 'PTSD': (6545577, 6545577, 1079630),
      'AMD': (11412094, 8608313, 1183166), 'Cataract': (23493552, 10256654, 1192951)}
S2A = {'MDD': ('0.062', '0.002', '0.997', '0.010', '1.609', '1.467'),
       'PTSD': ('0.020', '0.001', '1.030', '0.009', '1.525', '1.432'),
       'AMD': ('0.039', '0.017', '0.987', '0.014', '1.068', '1.028'),
       'Cataract': ('0.015', '0.001', '1.009', '0.008', '1.160', '1.121')}
S2A_COLS = ['h2_obs', 'h2_obs_se', 'intercept', 'intercept_se', 'mean_chi2', 'lambda_GC']
S2B = {'MDD x PTSD': ('0.847', '0.020', '43.29', '<1e-300', '<1e-300', '0.088', '0.008', '5.8e-28'),
       'MDD x AMD': ('-0.035', '0.018', '-1.93', '0.053', '0.080', '0.006', '0.003', '0.029'),
       'MDD x Cataract': ('0.100', '0.032', '3.14', '0.002', '0.003', '0.017', '0.005', '0.001'),
       'PTSD x AMD': ('-0.023', '0.018', '-1.26', '0.206', '0.247', '0.003', '0.003', '0.352'),
       'PTSD x Cataract': ('0.171', '0.034', '5.01', '5.3e-07', '1.6e-06', '0.004', '0.005', '0.360'),
       'AMD x Cataract': ('0.016', '0.025', '0.62', '0.534', '0.534', '-0.004', '0.003', '0.155')}
S2B_COLS = ['rg', 'rg_se', 'Z', 'P', 'BH_q', 'gcov_intercept', 'gcov_intercept_se', 'intercept_P']
# manuscript, Results 3.1: rg, SE (main pair only), P
TEXT = {'MDD x PTSD': ('0.847', '0.020', '<1e-300'), 'MDD x AMD': ('-0.035', None, '0.053'),
        'PTSD x AMD': ('-0.023', None, '0.206'), 'AMD x Cataract': ('0.016', None, '0.534'),
        'MDD x Cataract': ('0.100', None, '0.002'), 'PTSD x Cataract': ('0.171', None, '5.3e-07')}
TEXT_H2 = {'MDD': '0.062', 'PTSD': '0.020'}

checks = []      # (table, item, paper, rerun, status)


def add(table, item, paper, rerun):
    if rerun is None:
        st = 'NOT RE-RUN'
    else:
        st = 'MATCH' if str(paper) == str(rerun) else 'MISMATCH'
    checks.append((table, item, paper, '' if rerun is None else rerun, st))


def read_tsv(path):
    if not os.path.exists(path):
        return None
    with open(path, encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


# ---------------- (1) Table S1 variant counts ----------------
summ = {}
s = read_tsv(os.path.join(REPO, 'results', '02_qc', 'qc_summary.tsv'))
if s:
    for r in s:
        # keyed by the output file name (the pipeline labels the cataract job "CATARACT")
        summ[os.path.basename(r['output']).split('.')[0]] = r
for trait, key in (('MDD', 'MDD'), ('PTSD', 'PTSD'), ('AMD', 'AMD'), ('Cataract', 'CATARACT')):
    log = os.path.join(WORK, 'munged', key + '.log')
    hm3 = None
    if os.path.exists(log):
        m = re.findall(r'(\d+) SNPs remain', open(log, encoding='utf-8', errors='replace').read())
        hm3 = int(m[-1]) if m else None
    raw = int(summ[trait]['total']) if trait in summ else None
    qc = int(summ[trait]['kept']) if trait in summ else None
    add('Table S1', trait + ' raw', S1[trait][0], raw)
    add('Table S1', trait + ' after QC', S1[trait][1], qc)
    add('Table S1', trait + ' HapMap3 non-missing', S1[trait][2], hm3)
    add('Table S1', trait + ' raw->QC->HapMap3', '%d->%d->%d' % S1[trait],
        None if None in (raw, qc, hm3) else '%d->%d->%d' % (raw, qc, hm3))

# ---------------- (2) Table S2 ----------------
A = read_tsv(os.path.join(OUT, 'Table_S2A_univariate_rerun.tsv'))
if A:
    for r in A:
        for col, paper in zip(S2A_COLS, S2A[r['trait']]):
            add('Table S2A', '%s %s' % (r['trait'], col), paper, r[col])
else:
    for t, vals in S2A.items():
        for col, paper in zip(S2A_COLS, vals):
            add('Table S2A', '%s %s' % (t, col), paper, None)
B = read_tsv(os.path.join(OUT, 'Table_S2B_bivariate_rerun.tsv'))
if B:
    for r in B:
        for col, paper in zip(S2B_COLS, S2B[r['pair']]):
            add('Table S2B', '%s %s' % (r['pair'], col), paper, r[col])
else:
    for pr, vals in S2B.items():
        for col, paper in zip(S2B_COLS, vals):
            add('Table S2B', '%s %s' % (pr, col), paper, None)

# ---------------- (3) manuscript text (Results 3.1) ----------------
if B:
    bmap = {r['pair']: r for r in B}
    for pr, (rg, se, p) in TEXT.items():
        add('Manuscript 3.1', pr + ' rg', rg, bmap[pr]['rg'])
        if se is not None:
            add('Manuscript 3.1', pr + ' SE', se, bmap[pr]['rg_se'])
        add('Manuscript 3.1', pr + ' P', p, bmap[pr]['P'])
if A:
    amap = {r['trait']: r for r in A}
    for t, v in TEXT_H2.items():
        add('Manuscript 3.1', t + ' h2 observed scale', v, amap[t]['h2_obs'])

# ---------------- (4) archived outputs of the original run ----------------
def md5_decompressed(path):
    h = hashlib.md5()
    with gzip.open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()


def strip_paths_and_times(path):
    """lines of an LDSC log without paths, the Call block and time stamps"""
    out, skip = [], 0
    for ln in open(path, encoding='utf-8', errors='replace').read().splitlines():
        if ln.startswith('Call:'):
            skip = 3
        if skip > 0:
            skip -= 1
            continue
        if re.match(r'(Beginning analysis|Analysis finished|Total time elapsed|Conversion finished)', ln):
            continue
        out.append(re.sub(r'\S*[\\/]\S*', '<path>', ln).rstrip())
    return out


if ORIG_MUNGED:
    for tag in ('MDD', 'PTSD', 'AMD', 'CATARACT'):
        new, old = os.path.join(WORK, 'munged', tag + '.sumstats.gz'), os.path.join(ORIG_MUNGED, tag + '.sumstats.gz')
        if os.path.exists(new) and os.path.exists(old):
            add('Original run', tag + ' munged file (MD5 of content)', md5_decompressed(old), md5_decompressed(new))
            add('Original run', tag + ' munge log (lines without paths/times)', 'identical',
                'identical' if strip_paths_and_times(os.path.join(WORK, 'munged', tag + '.log'))
                == strip_paths_and_times(os.path.join(os.path.dirname(old), tag + '.log')) else 'DIFFERENT'
                if os.path.exists(os.path.join(os.path.dirname(old), tag + '.log')) else 'original log not found')
        else:
            add('Original run', tag + ' munged file', old, None)
if ORIG_RG:
    for pr in S2B:
        tag = 'rg_' + pr.replace(' x ', '_x_')
        new, old = os.path.join(WORK, 'rg', tag + '.log'), os.path.join(ORIG_RG, tag + '.log')
        if os.path.exists(new) and os.path.exists(old):
            a, b = strip_paths_and_times(new), strip_paths_and_times(old)
            diff = ['%s | %s' % (x, y) for x, y in zip(a, b) if x != y] if len(a) == len(b) else ['line count %d vs %d' % (len(a), len(b))]
            add('Original run', tag + ' log (lines without paths/times)', 'identical', 'identical' if not diff else 'DIFFERENT: ' + '; '.join(diff))
        else:
            add('Original run', tag + ' log', old, None)

with open(os.path.join(OUT, 'paper_check.tsv'), 'w', encoding='utf-8', newline='') as fo:
    fo.write('table\titem\tpaper\tre-run\tstatus\n')
    for c in checks:
        fo.write('\t'.join(c) + '\n')

n = {}
for c in checks:
    n[c[4].split(':')[0]] = n.get(c[4].split(':')[0], 0) + 1
    if c[4] != 'MATCH':
        print('%-13s | %-45s | paper %-14s | re-run %s | %s' % c)
print('---- totals:', n)
