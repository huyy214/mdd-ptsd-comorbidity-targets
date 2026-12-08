# Ported from <project_dir>/gwas/_make_fuma_input.py (2026-11-13). Only paths and the
# output location changed: the output goes to SCRATCH instead of the input folder.
#
# Builds the first variant of the FUMA SNP2GENE input (rsID and P, tab separated, no
# header) from the PLACO+ significant SNVs. NOTE: the FUMA jobs of the paper were
# submitted with the second variant (02_make_fuma_input2.py, CHR/BP/SNP/P with header);
# this variant is kept for completeness.
#
# Input : <gwas_placo_input>/placo_significant_snvs.tsv  (rsid chr pos p_placo)
# Output: SCRATCH/FUMA_input_snps.txt
#
# Run from this folder:  <python> 01_make_fuma_input.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

src = os.path.join(P("gwas_placo_input"), 'placo_significant_snvs.tsv')
dst = os.path.join(SCRATCH, 'FUMA_input_snps.txt')

n = 0
with open(src, encoding='utf-8') as fi, open(dst, 'w', encoding='utf-8', newline='\n') as fo:
    fi.readline()
    for ln in fi:
        v = ln.rstrip('\n').split('\t')
        fo.write(f'{v[0]}\t{v[3]}\n')
        n += 1
print('written', n, 'SNPs ->', dst)
