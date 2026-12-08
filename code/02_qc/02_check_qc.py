# -*- coding: utf-8 -*-
# =====================================================================
# Step 02_qc (repository port, 2026-12-08)
# Ported from the original script folder of the project (step 01, QC):
#   check_qc.py, sha256 d5b1ea413a9b62e4b649d40138814a175150ad627ce745e905ab7be0b96dba10
# Change: the folder with the QC outputs comes from the config
# (config/extra/02_qc.json "qc.out_dir"; default = the scratch folder of
# this step, where 01_qc_pipeline.py writes).
# The original checks three files only (MDD, AMD, Cataract); this list is
# kept unchanged. 03_compare_qc.py checks all four traits against the
# Table S1 counts.
# =====================================================================
import gzip
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

out = CFG["qc"].get("out_dir") or SCRATCH
for fn in ['MDD.qc.tsv.gz', 'AMD.qc.tsv.gz', 'Cataract.qc.tsv.gz']:
    p = os.path.join(out, fn)
    with gzip.open(p, 'rt', encoding='utf-8') as f:
        h = f.readline().strip()
        r1 = f.readline().strip()
        n = 1 + sum(1 for _ in f)
    print(f'{fn}: {n:,} rows | {h}')
    print('   ', r1)
