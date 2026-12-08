# -*- coding: utf-8 -*-
# =====================================================================
# Step 02_qc (repository port, 2026-12-08)
# Ported from the original script folder of the project (step 01, QC):
#   qc_pipeline.py, sha256 f718cd7472411dff65d95c3213991a63d08777f91bfa7fbc7c8c756154acdc42
# Changes: input folder, input file names and output folder come from the
# JSON config (config.json "gwas.raw", config/extra/02_qc.json "qc.inputs");
# outputs go to the scratch folder instead of <project>/gwas/qc; a summary
# table of the per-trait counters is written at the end. Filters unchanged.
# Output: <SCRATCH>/{MDD,AMD,Cataract,PTSD}.qc.tsv.gz, <OUT>/qc_summary.tsv
# Paper: Methods 2.1, Table S1 (variant counts raw -> after QC -> HapMap3)
# =====================================================================
"""
Unified quality-control pipeline.
Brings the four GWAS summary files (different formats) to: rsid chr pos a1 a2 freq beta se p (tsv.gz).
Filters: biallelic (A/C/G/T) | valid freq and MAF >= 0.01 | se > 0 | p in [0,1] | rsid deduplicated.
Note: the MHC exclusion and the 1000 Genomes intersection are deferred to the downstream steps
(MDD has no coordinates, so the exclusion happens after alignment to the reference panel).
"""
import gzip
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

# raw summary statistics: config.json "gwas.raw" + config/extra/02_qc.json "qc.inputs"
BASE = P("gwas.raw")
INPUTS = CFG["qc"]["inputs"]
# the original wrote to <project>/gwas/qc; the port writes the large files to scratch
QC_DIR = SCRATCH
os.makedirs(QC_DIR, exist_ok=True)
SUMMARY = []

VALID = {'A', 'C', 'G', 'T'}

def opengz(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, encoding='utf-8', errors='replace')

def split_line(ln):
    """Adaptive separator: tab if present, otherwise whitespace."""
    ln = ln.rstrip('\n').rstrip('\r')
    return ln.split('\t') if '\t' in ln else ln.split()

def qc(reader, idx, label, outname):
    """idx: column indices mapped to the unified fields; None = field absent."""
    stats = {'total': 0, 'kept': 0, 'bad_allele': 0, 'bad_maf': 0, 'bad_stat': 0, 'dup': 0, 'no_rsid': 0}
    seen = set()
    outp = os.path.join(QC_DIR, outname)
    with gzip.open(outp, 'wt', encoding='utf-8', newline='') as fo:
        fo.write('rsid\tchr\tpos\ta1\ta2\tfreq\tbeta\tse\tp\n')
        for ln in reader:
            stats['total'] += 1
            v = split_line(ln)
            try:
                rsid = v[idx['rsid']]
                a1 = v[idx['a1']].upper()
                a2 = v[idx['a2']].upper()
                freq = float(v[idx['freq']])
                beta = float(v[idx['beta']])
                se = float(v[idx['se']])
                p = float(v[idx['p']])
                chr_ = v[idx['chr']] if idx.get('chr') is not None else 'NA'
                pos = v[idx['pos']] if idx.get('pos') is not None else 'NA'
            except (ValueError, IndexError):
                stats['bad_stat'] += 1
                continue
            if not rsid or not rsid.startswith('rs') or rsid == 'NA':
                stats['no_rsid'] += 1
                continue
            if a1 not in VALID or a2 not in VALID or a1 == a2:
                stats['bad_allele'] += 1
                continue
            if not (0.0 < freq < 1.0) or min(freq, 1 - freq) < 0.01:
                stats['bad_maf'] += 1
                continue
            if se <= 0 or not (0.0 <= p <= 1.0):
                stats['bad_stat'] += 1
                continue
            if rsid in seen:
                stats['dup'] += 1
                continue
            seen.add(rsid)
            fo.write(f'{rsid}\t{chr_}\t{pos}\t{a1}\t{a2}\t{freq:.6g}\t{beta:.6g}\t{se:.6g}\t{p:.6g}\n')
            stats['kept'] += 1
            if stats['total'] % 4000000 == 0:
                print(f'  [{label}] {stats["total"]:,} read, {stats["kept"]:,} kept', flush=True)
    print(f'[{label}] done: {stats}', flush=True)
    SUMMARY.append((label, outname, stats))
    return stats

def run_mdd():
    f = opengz(os.path.join(BASE, INPUTS['MDD']))
    header = f.readline()
    cols = split_line(header)
    # MarkerName A1 A2 Freq LogOR StdErrLogOR P
    idx = {'rsid': cols.index('MarkerName'), 'a1': cols.index('A1'), 'a2': cols.index('A2'),
           'freq': cols.index('Freq'), 'beta': cols.index('LogOR'), 'se': cols.index('StdErrLogOR'),
           'p': cols.index('P')}
    qc(f, idx, 'MDD', 'MDD.qc.tsv.gz')

def _gc_hm(cols):
    """Locate the GWAS Catalog harmonised columns."""
    def find(*names):
        for n in names:
            if n in cols:
                return cols.index(n)
        return None
    return {'rsid': find('hm_rsid', 'rsid'), 'chr': find('hm_chrom', 'chromosome'),
            'pos': find('hm_pos', 'base_pair_location'),
            'a1': find('hm_effect_allele', 'effect_allele'), 'a2': find('hm_other_allele', 'other_allele'),
            'freq': find('hm_effect_allele_frequency', 'effect_allele_frequency'),
            'beta': find('beta'), 'se': find('standard_error'), 'p': find('p_value')}

def run_amd():
    f = opengz(os.path.join(BASE, INPUTS['AMD']))
    cols = split_line(f.readline())
    idx = _gc_hm(cols)
    print('AMD column mapping:', idx, flush=True)
    assert None not in idx.values()
    qc(f, idx, 'AMD', 'AMD.qc.tsv.gz')

def run_cat():
    f = opengz(os.path.join(BASE, INPUTS['Cataract']))
    cols = split_line(f.readline())
    idx = _gc_hm(cols)
    print('Cataract column mapping:', idx, flush=True)
    assert None not in idx.values()
    qc(f, idx, 'CATARACT', 'Cataract.qc.tsv.gz')

def run_ptsd():
    """PTSD Freeze 3 EUR case-control (PGC column-style sumstats: #CHROM ID POS A1 A2 FREQ BETA SE P ...)"""
    src = os.path.join(BASE, INPUTS['PTSD'])
    if not os.path.exists(src):
        print('PTSD file not ready yet:', src)
        return
    f = opengz(src)
    header = ''
    for ln in f:
        if ln.startswith('##'):
            continue
        header = ln
        break
    cols = split_line(header)
    cols[0] = cols[0].lstrip('#')
    idx = {'rsid': cols.index('ID'), 'chr': cols.index('CHROM'), 'pos': cols.index('POS'),
           'a1': cols.index('A1'), 'a2': cols.index('A2'), 'freq': cols.index('FREQ'),
           'beta': cols.index('BETA'), 'se': cols.index('SE'), 'p': cols.index('P')}
    print('PTSD column mapping:', idx, flush=True)
    qc(f, idx, 'PTSD', 'PTSD.qc.tsv.gz')

if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if which in ('mdd', 'all'): run_mdd()
    if which in ('amd', 'all'): run_amd()
    if which in ('cat', 'all'): run_cat()
    if which in ('ptsd', 'all'): run_ptsd()
    # counters of this run -> <OUT>/qc_summary.tsv (the original only printed them)
    if SUMMARY:
        cols = ['total', 'kept', 'bad_allele', 'bad_maf', 'bad_stat', 'dup', 'no_rsid']
        with open(os.path.join(OUT, 'qc_summary.tsv'), 'w', encoding='utf-8', newline='') as fo:
            fo.write('trait\toutput\t' + '\t'.join(cols) + '\n')
            for label, outname, st in SUMMARY:
                fo.write(label + '\t' + outname + '\t' + '\t'.join(str(st[c]) for c in cols) + '\n')
