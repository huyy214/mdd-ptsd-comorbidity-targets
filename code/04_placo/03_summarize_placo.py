# -*- coding: utf-8 -*-
# =====================================================================
# Step 04_placo (repository port, 2026-12-08)
# Ported from the original script folder of the project (step 05, PLACO):
#   summarize_placo.py, sha256 17e5b6db1c6e4a276facfa03ca1de83ce22fa0f35269199e1065561965369e27
# Changes: the result file is read from the scratch folder of this step and
# the list of significant variants is written to results/04_placo instead of
# <project>/gwas/placo_input; the counts per chromosome are additionally
# written to a table. Thresholds unchanged (P < 5e-8).
# Input : <SCRATCH>/placo_results_full.tsv   (02_run_PLACO.R)
# Output: <OUT>/placo_significant_snvs.tsv, <OUT>/placo_by_chr.tsv
# =====================================================================
"""First look at the PLACO+ results: significant SNVs per chromosome + top signals."""
import gzip, os, sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

p = os.path.join(SCRATCH, 'placo_results_full.tsv')

sig = []
by_chr = {}
with open(p, encoding='utf-8') as f:
    header = f.readline().rstrip('\n').split('\t')
    ci = {c: i for i, c in enumerate(header)}
    for ln in f:
        v = ln.rstrip('\n').split('\t')
        try:
            pv = float(v[ci['p_placo']])
        except ValueError:
            continue
        if pv < 5e-8:
            sig.append((v[ci['rsid']], v[ci['chr']], v[ci['pos']], pv))
            by_chr[v[ci['chr']]] = by_chr.get(v[ci['chr']], 0) + 1

print('significant SNVs (P<5e-8):', len(sig))
print('\nby chromosome:')
chr_order = sorted(by_chr, key=lambda x: int(x) if x.isdigit() else 99)
for c in chr_order:
    print(f'  chr{c}: {by_chr[c]}')
with open(os.path.join(OUT, 'placo_by_chr.tsv'), 'w', encoding='utf-8', newline='') as fo:
    fo.write('chr\tn_significant\n')
    for c in chr_order:
        fo.write(f'{c}\t{by_chr[c]}\n')
    fo.write(f'total\t{len(sig)}\n')

sig.sort(key=lambda x: x[3])
print('\ntop 20:')
for rs, c, pos, pv in sig[:20]:
    print(f'  {rs}  chr{c}:{pos}  p={pv:.3e}')

# write the significant list
out = os.path.join(OUT, 'placo_significant_snvs.tsv')
with open(out, 'w', encoding='utf-8', newline='\n') as fo:
    fo.write('rsid\tchr\tpos\tp_placo\n')
    for rs, c, pos, pv in sig:
        fo.write(f'{rs}\t{c}\t{pos}\t{pv:.6e}\n')
print('\nsaved:', out)
