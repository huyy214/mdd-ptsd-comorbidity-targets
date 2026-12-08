# Ported from <project_dir>/gwas/_make_key_snvs.py (2026-11-13). Only paths and the
# output location changed.
#
# Key shared SNV list of the colocalizing loci (PP.H4 > 0.7), sorted by PP.H4, from the
# per-locus COLOC results. This list is the input of the candidate-gene step (08).
#
# Input : OUT/coloc_results.tsv   (from 02_run_coloc.R)
# Output: OUT/key_shared_snvs.tsv (locus, PP.H4, best_shared_snp, SNP.PP.H4, n_snps)
#
# Run from this folder:  <python> 03_make_key_snvs.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import csv

src = os.path.join(OUT, 'coloc_results.tsv')
dst = os.path.join(OUT, 'key_shared_snvs.tsv')

rows = list(csv.DictReader(open(src, encoding='utf-8'), delimiter='\t'))
coloc = [r for r in rows if float(r['PP.H4']) > 0.7]
coloc.sort(key=lambda r: -float(r['PP.H4']))

with open(dst, 'w', encoding='utf-8', newline='\n') as fo:
    fo.write('locus\tPP.H4\tbest_shared_snp\tSNP.PP.H4\tn_snps\n')
    for r in coloc:
        fo.write(f"{r['locus']}\t{float(r['PP.H4']):.3f}\t{r['best_snp']}\t{float(r['best_snp_PP.H4']):.3f}\t{r['n_snps']}\n")

print(f'colocalized loci: {len(coloc)}/{len(rows)}')
print(f'single-SNP locks (SNP.PP.H4>0.5): {sum(1 for r in coloc if float(r["best_snp_PP.H4"])>0.5)}')
for r in coloc[:10]:
    print(f"  {r['locus']}  PP.H4={float(r['PP.H4']):.3f}  {r['best_snp']}  SNP.PP.H4={float(r['best_snp_PP.H4']):.3f}")
print('saved:', dst)
