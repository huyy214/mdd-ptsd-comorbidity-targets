# -*- coding: utf-8 -*-
# =====================================================================
# Step 03_ldsc (repository port, 2026-12-08)
# Port of the original batch file of the project (step 03, LDSC):
#   run_rg_all.bat, sha256 80c89317ff1659ae87392f8bcacc8e2719e8dca3ac951b80b6d42296532221ad
# The six bivariate LDSC runs (rg) are run one after another, exactly as in
# the batch file and with the same options:
#   ldsc.py --ref-ld-chr <ld_ref>\\ --w-ld-chr <ld_ref>\\
#           --rg <munged>/<A>.sumstats.gz,<munged>/<B>.sumstats.gz --out <rg>/rg_<A>_x_<B>
# (<ld_ref> followed by two backslashes on Windows, as in the batch file:
# ldsc appends the chromosome number; a single backslash was swallowed by cmd.
# On other systems a forward slash is used.) LD scores: 1000 Genomes phase 3
# EUR, intercept unconstrained (ldsc defaults).
# Paths come from the JSON config (config.json "tools.*", config/extra/03_ldsc.json
# "ldsc.work_dir"); all of them must be ASCII (Python 2 ldsc).
# Output: <work_dir>/rg/rg_<A>_x_<B>.log, copies in results/03_ldsc/logs
# =====================================================================
import os
import shutil
import subprocess
import sys
import time

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

PY27 = P("tools.ldsc_python")
LDSC = os.path.join(P("tools.ldsc_dir"), "ldsc.py")
WORK = CFG["ldsc"].get("work_dir") or SCRATCH
MUNGE_OUT = os.path.join(WORK, "munged")
RG_OUT = os.path.join(WORK, "rg")
LOGS = os.path.join(OUT, "logs")
for d in (RG_OUT, LOGS):
    os.makedirs(d, exist_ok=True)
for name, path in (("work_dir", WORK), ("ldsc_python", PY27), ("ldsc_dir", P("tools.ldsc_dir")),
                   ("ld_ref", P("tools.ld_ref"))):
    if not all(ord(c) < 128 for c in path):
        sys.exit("ERROR: config path '%s' is not ASCII (Python 2 ldsc needs ASCII paths): %s" % (name, path))

# LD-score prefix: "<ld_ref>\\" on Windows (two trailing backslashes, as in run_rg_all.bat)
REF = P("tools.ld_ref").rstrip('/\\') + ('\\\\' if os.name == 'nt' else '/')

PAIRS = [('MDD', 'PTSD'), ('MDD', 'AMD'), ('MDD', 'CATARACT'),
         ('PTSD', 'AMD'), ('PTSD', 'CATARACT'), ('AMD', 'CATARACT')]

# the Python 2 interpreter must not inherit PYTHONHOME / PYTHONPATH of the
# Python 3 launcher (otherwise it starts with the Python 3 standard library)
ENV = {k: v for k, v in os.environ.items() if not k.upper().startswith("PYTHON")}

rows = []
bad = []
for a, b in PAIRS:
    tag = 'rg_%s_x_%s' % (a, b)
    fa = os.path.join(MUNGE_OUT, a + '.sumstats.gz')
    fb = os.path.join(MUNGE_OUT, b + '.sumstats.gz')
    for f in (fa, fb):
        if not os.path.exists(f):
            sys.exit("ERROR: missing munged file %s (run 02_run_munge.py first)" % f)
    cmd = [PY27, LDSC,
           '--ref-ld-chr', REF,
           '--w-ld-chr', REF,
           '--rg', fa + ',' + fb,
           '--out', os.path.join(RG_OUT, tag)]
    print('>>', tag, flush=True)
    print('   ' + ' '.join(cmd), flush=True)
    con = os.path.join(LOGS, tag + '.console.log')
    t0 = time.time()
    with open(con, 'wb') as fh:
        rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT, env=ENV)
    secs = round(time.time() - t0, 1)
    log = os.path.join(RG_OUT, tag + '.log')
    ok = os.path.exists(log)
    txt = open(log, encoding='utf-8', errors='replace').read() if ok else ''
    fin = 'Analysis finished' in txt
    if ok:
        shutil.copy2(log, os.path.join(LOGS, tag + '.log'))
    print('<< %s exit=%s finished=%s wall=%ss' % (tag, rc, fin, secs), flush=True)
    rows.append((tag, rc, fin, secs, ' '.join(cmd)))
    if rc != 0 or not fin:
        bad.append(tag)

with open(os.path.join(OUT, 'rg_run_times.tsv'), 'w', encoding='utf-8', newline='') as fo:
    fo.write('pair\texit_code\tanalysis_finished\twall_seconds\tcommand\n')
    for r in rows:
        fo.write('\t'.join(str(x) for x in r) + '\n')
print('ALL_RG_DONE' if not bad else 'RG_FAILED: ' + ','.join(bad), flush=True)
sys.exit(1 if bad else 0)
