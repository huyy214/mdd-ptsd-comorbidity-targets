# -*- coding: utf-8 -*-
# =====================================================================
# Step 03_ldsc (repository port, 2026-12-08)
# Ported from the original script folder of the project (step 02, munge
# format conversion):
#   prep_munge.py, sha256 5e8622d96120c09d2793874239f6bbb3372cb308b4688ce347e1a73853d82d4d
# Changes: input and output folders come from the JSON config
# (config/extra/03_ldsc.json "ldsc.qc_dir" = QC outputs of step 02_qc,
# "ldsc.work_dir" = ASCII work folder of this step). The four JOBS
# (file names and the sample size N of each GWAS) are unchanged.
# Output: <work_dir>/munge_in/{MDD,PTSD,AMD,CATARACT}_forMunge.sumstats
# =====================================================================
"""QC files -> the format required by munge_sumstats.py (SNP A1 A2 BETA SE P N), streamed."""
import gzip, os, sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

BASE = CFG["ldsc"].get("qc_dir") or os.path.join(P("scratch"), "02_qc")   # folder with *.qc.tsv.gz
WORK = CFG["ldsc"].get("work_dir") or SCRATCH
OUT = os.path.join(WORK, 'munge_in')
os.makedirs(OUT, exist_ok=True)

JOBS = [
    ('qc/MDD.qc.tsv.gz', 'MDD_forMunge.sumstats', 500190),      # Howard 2019 excl 23andMe, total N
    ('qc/PTSD.qc.tsv.gz', 'PTSD_forMunge.sumstats', 1235102),   # Freeze3 EUR case-control NTOT
    ('qc/AMD.qc.tsv.gz', 'AMD_forMunge.sumstats', 105248),      # 14034+91214
    ('qc/Cataract.qc.tsv.gz', 'CATARACT_forMunge.sumstats', 491877),  # 39519+452358
]

for src, dst, N in JOBS:
    s = os.path.join(BASE, os.path.basename(src))
    d = os.path.join(OUT, dst)
    n = 0
    with gzip.open(s, 'rt', encoding='utf-8') as fi, open(d, 'w', encoding='utf-8', newline='') as fo:
        fo.write('SNP\tA1\tA2\tBETA\tSE\tP\tN\n')
        header = fi.readline()
        for ln in fi:
            v = ln.rstrip('\n').split('\t')
            # rsid chr pos a1 a2 freq beta se p
            fo.write(f'{v[0]}\t{v[3]}\t{v[4]}\t{v[6]}\t{v[7]}\t{v[8]}\t{N}\n')
            n += 1
    print(dst, n, 'rows, N =', N)
print('DONE')
