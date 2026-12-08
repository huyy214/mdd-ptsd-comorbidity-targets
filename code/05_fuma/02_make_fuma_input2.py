# Ported from <project_dir>/gwas/_make_fuma_input2.py (2026-11-13). Only paths and the
# output location changed: the output goes to SCRATCH instead of the input folder.
#
# Builds the FUMA SNP2GENE input used by both FUMA jobs of the paper (787036 and 787148):
# the 1,985 PLACO+ significant SNVs with a header CHR / BP / SNP / P, GRCh37 coordinates
# taken from the PTSD summary statistics (see step 02_qc).
#
# Input : <gwas_placo_input>/placo_significant_snvs.tsv  (rsid chr pos p_placo)
# Output: SCRATCH/FUMA_input_placo_MDDxPTSD.txt
#
# Run from this folder:  <python> 02_make_fuma_input2.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

src = os.path.join(P("gwas_placo_input"), 'placo_significant_snvs.tsv')
dst = os.path.join(SCRATCH, 'FUMA_input_placo_MDDxPTSD.txt')

n = 0
with open(src, encoding='utf-8') as fi, open(dst, 'w', encoding='utf-8', newline='\n') as fo:
    fi.readline()  # rsid chr pos p_placo
    fo.write('CHR\tBP\tSNP\tP\n')
    for ln in fi:
        v = ln.rstrip('\n').split('\t')
        # rsid chr pos p -> CHR BP SNP P
        fo.write(f'{v[1]}\t{v[2]}\t{v[0]}\t{v[3]}\n')
        n += 1
print('written', n, 'SNPs ->', dst)
