# -*- coding: utf-8 -*-
# =====================================================================
# Step 03_ldsc (repository port, 2026-12-08)
# Ported from the original script folder of the project (step 03, LDSC):
#   parse_ldsc_results.py, sha256 04e94f26e4f0bf59d5ee6d02e881e3a41af123b33457f0eabd48c3404fc4b943
# Change: the folder with the six rg logs is read from the JSON config
# (config/extra/03_ldsc.json "ldsc.work_dir"/rg, i.e. the output of 03_run_rg.py)
# and the JSON is written to results/03_ldsc instead of next to the logs.
# Needs pandas-free Python 3. Output: <OUT>/_ldsc_parsed.json
# =====================================================================
"""Extract all exact numbers from the six LDSC logs into a structured result."""
import re, os, json, sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

WORK = CFG["ldsc"].get("work_dir") or SCRATCH
LOGDIR = os.path.join(WORK, "rg")
PAIRS = ['rg_MDD_x_PTSD', 'rg_MDD_x_AMD', 'rg_MDD_x_CATARACT',
         'rg_PTSD_x_AMD', 'rg_PTSD_x_CATARACT', 'rg_AMD_x_CATARACT']

def grab(pat, txt, cast=float, default=None):
    m = re.search(pat, txt)
    return cast(m.group(1)) if m else default

results = {}
for tag in PAIRS:
    p = os.path.join(LOGDIR, tag + '.log')
    txt = open(p, encoding='utf-8', errors='replace').read()
    d = {}
    # rg block
    d['rg'] = grab(r'Genetic Correlation: ([\-\d.]+) \(([\d.]+)\)', txt)
    m = re.search(r'Genetic Correlation: ([\-\d.]+) \(([\d.]+)\)', txt)
    d['rg'], d['rg_se'] = float(m.group(1)), float(m.group(2))
    d['z'] = grab(r'Z-score: ([\-\d.]+)', txt)
    d['p'] = grab(r'P: ([\d.e\-]+)', txt)
    d['p_str'] = re.search(r'P: ([\d.e\-]+)', txt).group(1)
    # gencov block (last "Genetic Covariance" section)
    gc = txt.rsplit('Genetic Covariance', 1)[-1]
    d['gencov'] = grab(r'Total Observed scale gencov: ([\-\d.e]+)', gc)
    m2 = re.search(r'Total Observed scale gencov: ([\-\d.e]+) \(([\d.e]+)\)', gc)
    if m2:
        d['gencov'], d['gencov_se'] = float(m2.group(1)), float(m2.group(2))
    d['gencov_int'] = grab(r'Intercept: ([\-\d.]+) \(([\d.]+)\)', gc)
    m3 = re.search(r'Intercept: ([\-\d.]+) \(([\d.]+)\)', gc)
    if m3:
        d['gencov_int'], d['gencov_int_se'] = float(m3.group(1)), float(m3.group(2))
    d['mean_z1z2'] = grab(r'Mean z1\*z2: ([\-\d.]+)', gc)
    # per-phenotype blocks
    pheno_blocks = re.split(r'Heritability of phenotype \d+/?\d*', txt)
    d['pheno'] = []
    for b in pheno_blocks[1:3]:
        pd = {}
        pd['h2'] = grab(r'Total Observed scale h2: ([\-\d.]+)', b)
        m4 = re.search(r'Total Observed scale h2: ([\-\d.]+) \(([\d.]+)\)', b)
        if m4:
            pd['h2'], pd['h2_se'] = float(m4.group(1)), float(m4.group(2))
        m5 = re.search(r'Intercept: ([\-\d.]+) \(([\d.]+)\)', b)
        if m5:
            pd['int'], pd['int_se'] = float(m5.group(1)), float(m5.group(2))
        pd['lambda'] = grab(r'Lambda GC: ([\d.]+)', b)
        pd['chi2'] = grab(r'Mean Chi\^?2: ([\d.]+)', b)
        d['pheno'].append(pd)
    # final SNP counts
    m6 = re.search(r'(\d+) SNPs with valid alleles', txt)
    d['n_valid'] = int(m6.group(1)) if m6 else None
    results[tag] = d

print(json.dumps(results, indent=1, ensure_ascii=False))
json.dump(results, open(os.path.join(OUT, '_ldsc_parsed.json'), 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
