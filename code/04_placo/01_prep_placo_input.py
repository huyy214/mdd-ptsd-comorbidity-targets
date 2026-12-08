# -*- coding: utf-8 -*-
# =====================================================================
# Step 04_placo (repository port, 2026-12-08)
# Ported from the original script folder of the project (step 05, PLACO):
#   prep_placo_input.py, sha256 602d235493fdef0b9f01f611d07e685856762c1f2c56601b82198d77c7036e82
# Changes: the folder with the QC outputs comes from the JSON config
# (config/extra/04_placo.json "placo.qc_dir" = QC outputs of step 02_qc) and
# the two output files are written to the scratch folder of this step
# instead of <project>/gwas/placo_input. Logic unchanged:
#   rsID intersection of the two QC files, MHC (chr6:25-35 Mb) excluded,
#   allele harmonisation (z2 sign flipped if the alleles are swapped,
#   allele mismatches dropped), palindromic variants with 0.42 <= freq <= 0.58
#   dropped, variants with Z^2 > 80 written to a separate list.
# Output: <SCRATCH>/placo_input_main.tsv, <SCRATCH>/placo_input_extreme_excluded.tsv
# =====================================================================
"""
PLACO+输入准备：MDD×PTSD
- rsID交集 + 等位基因harmonize（a1互换则z取反；palindromic且freq近0.5剔除）
- 剔除 Z^2>80 的变异（README建议）→ 单独存清单供2-step naive法补充
- 输出: rsid chr pos z1(MDD) z2(PTSD) p1 p2
"""
import gzip, os, sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

BASE = CFG["placo"].get("qc_dir") or os.path.join(P("scratch"), "02_qc")   # folder with *.qc.tsv.gz
OUTDIR = SCRATCH
os.makedirs(OUTDIR, exist_ok=True)

PALI = {('A', 'T'), ('T', 'A'), ('C', 'G'), ('G', 'C')}

def load(path):
    d = {}
    with gzip.open(path, 'rt', encoding='utf-8') as f:
        f.readline()
        for ln in f:
            v = ln.rstrip('\n').split('\t')
            # rsid chr pos a1 a2 freq beta se p
            d[v[0]] = (v[1], v[2], v[3].upper(), v[4].upper(), float(v[5]), float(v[6]), float(v[7]), float(v[8]))
    return d

mdd = load(os.path.join(BASE, 'MDD.qc.tsv.gz'))
ptsd = load(os.path.join(BASE, 'PTSD.qc.tsv.gz'))
common = sorted(set(mdd) & set(ptsd))
print('intersection:', len(common))

kept, flipped, pali_rm, extreme = 0, 0, 0, 0
out_main = os.path.join(OUTDIR, 'placo_input_main.tsv')
out_ext = os.path.join(OUTDIR, 'placo_input_extreme_excluded.tsv')

fo = open(out_main, 'w', encoding='utf-8', newline='\n')
fe = open(out_ext, 'w', encoding='utf-8', newline='\n')
fo.write('rsid\tchr\tpos\tz1\tz2\tp1\tp2\n')
fe.write('rsid\tchr\tpos\tz1\tz2\tp1\tp2\n')

for rs in common:
    (c1, p1c, a1m, a2m, fm, bm, sm, pm) = mdd[rs]
    (c2, p2c, a1p, a2p, fp, bp, sp, pp_) = ptsd[rs]
    # 排除MHC区（chr6:25-35Mb，LD结构复杂，原文与路线图均要求排除）
    if c2 == '6' and 25000000 <= int(p2c) <= 35000000:
        continue
    z1 = bm / sm
    z2 = bp / sp
    # 等位对齐
    if a1m == a1p and a2m == a2p:
        pass
    elif a1m == a2p and a2m == a1p:
        z2 = -z2
        flipped += 1
    else:
        continue  # 等位不匹配
    # palindromic 且 freq 接近0.5 → 剔除（方向不可判）
    if ((a1m, a2m) in PALI) and (0.42 <= fm <= 0.58):
        pali_rm += 1
        continue
    row = f'{rs}\t{c2}\t{p2c}\t{z1:.6g}\t{z2:.6g}\t{pm:.6g}\t{pp_:.6g}\n'
    # Z^2 > 80 剔除（任一性状）
    if z1 * z1 > 80 or z2 * z2 > 80:
        fe.write(row)
        extreme += 1
        continue
    fo.write(row)
    kept += 1

fo.close()
fe.close()
print(f'kept={kept} flipped_z2={flipped} palindromic_removed={pali_rm} extreme(Z2>80)={extreme}')
print('main ->', out_main)
print('extreme ->', out_ext)
