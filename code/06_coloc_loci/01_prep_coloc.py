# Ported from <project_dir>/gwas/_prep_coloc.py (2026-11-13). Only paths and the output
# location changed: the output goes to SCRATCH instead of <project_dir>/gwas/coloc_input.
#
# COLOC input: intersection of the MDD and PTSD QC tables with all fields, beta/se/freq
# harmonised to the MDD effect allele (the merged table has GRCh37 coordinates from the
# PTSD summary statistics; the MDD file has none).
#
# NOTE: like the original, this script holds both QC tables in memory (about 9 GB of RAM).
#
# Input : <gwas.qc>/MDD.qc.tsv.gz, PTSD.qc.tsv.gz   (rsid chr pos a1 a2 freq beta se p)
# Output: SCRATCH/mdd_ptsd_merged.tsv   (about 530 MB; rsid chr pos a1 a2 + 4 MDD + 4 PTSD fields)
#
# Run from this folder:  <python> 01_prep_coloc.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import gzip

QCDIR = P("gwas_qc")
OUTDIR = SCRATCH
os.makedirs(OUTDIR, exist_ok=True)


def load(path):
    d = {}
    with gzip.open(path, 'rt', encoding='utf-8') as f:
        f.readline()
        for ln in f:
            v = ln.rstrip('\n').split('\t')
            # rsid chr pos a1 a2 freq beta se p
            d[v[0]] = (v[1], v[2], v[3].upper(), v[4].upper(), v[5], v[6], v[7], v[8])
    return d


mdd = load(os.path.join(QCDIR, 'MDD.qc.tsv.gz'))
ptsd = load(os.path.join(QCDIR, 'PTSD.qc.tsv.gz'))
common = sorted(set(mdd) & set(ptsd))
print('intersection:', len(common))

outp = os.path.join(OUTDIR, 'mdd_ptsd_merged.tsv')
kept = flip = 0
with open(outp, 'w', encoding='utf-8', newline='\n') as fo:
    fo.write('rsid\tchr\tpos\ta1\ta2\tfreq_mdd\tbeta_mdd\tse_mdd\tp_mdd\tfreq_ptsd\tbeta_ptsd\tse_ptsd\tp_ptsd\n')
    for rs in common:
        c1, p1c, a1m, a2m, fm, bm, sm, pm = mdd[rs]
        c2, p2c, a1p, a2p, fp_, bp, sp, pp_ = ptsd[rs]
        if a1m == a1p and a2m == a2p:
            pass
        elif a1m == a2p and a2m == a1p:
            # PTSD side flipped to the A1 direction of MDD
            fp_ = str(1 - float(fp_)) if fp_ != 'NA' else fp_
            bp = str(-float(bp)) if bp != 'NA' else bp
            a1p, a2p = a2p, a1p
            flip += 1
        else:
            continue
        fo.write(f'{rs}\t{c2}\t{p2c}\t{a1m}\t{a2m}\t{fm}\t{bm}\t{sm}\t{pm}\t{fp_}\t{bp}\t{sp}\t{pp_}\n')
        kept += 1
print(f'kept={kept} flipped={flip} -> {outp}')
