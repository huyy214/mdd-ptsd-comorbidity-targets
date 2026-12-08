# -*- coding: utf-8 -*-
# =====================================================================
# Step 03_ldsc (repository port, 2026-12-08)
# Port of the original batch file of the project (step 03, LDSC):
#   run_munge_all.bat, sha256 a9b2e3f5ddfc030659983826a150b29cb5d48511d0e5a6bc3ccaec540344b804
# The four munge commands and all their options are exactly those of the
# batch file:
#   munge_sumstats.py --sumstats <work>/munge_in/<X>_forMunge.sumstats
#                     --merge-alleles <ld_ref>/w_hm3.no_hla.snplist
#                     --out <work>/munged/<X>  --chunksize 500000
# Only the paths come from the JSON config (config.json "tools.ldsc_python",
# "tools.ldsc_dir", "tools.ld_ref"; config/extra/03_ldsc.json "ldsc.work_dir"),
# and at most "ldsc.max_parallel_munge" processes run at the same time
# (the batch file ran the four jobs one after another; 2 = default).
# Python 2 ldsc cannot write to non-ASCII paths: work_dir must be ASCII.
# The work folder of the original run (config.json "tools.ldsc_run_dir") is
# not touched.
# Output: <work_dir>/munged/{MDD,PTSD,AMD,CATARACT}.sumstats.gz and .log,
#         console logs and a copy of the ldsc logs in results/03_ldsc/logs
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
MUNGE = os.path.join(P("tools.ldsc_dir"), "munge_sumstats.py")
REF = os.path.join(P("tools.ld_ref"), "w_hm3.no_hla.snplist")
WORK = CFG["ldsc"].get("work_dir") or SCRATCH
MAX_PAR = int(CFG["ldsc"].get("max_parallel_munge", 2))
MUNGE_IN = os.path.join(WORK, "munge_in")
MUNGE_OUT = os.path.join(WORK, "munged")
LOGS = os.path.join(OUT, "logs")
for d in (MUNGE_OUT, LOGS):
    os.makedirs(d, exist_ok=True)
# Python 2 ldsc: every path on its command line must be ASCII
for name, path in (("work_dir", WORK), ("ldsc_python", PY27), ("ldsc_dir", P("tools.ldsc_dir")),
                   ("ld_ref", P("tools.ld_ref"))):
    if not all(ord(c) < 128 for c in path):
        sys.exit("ERROR: config path '%s' is not ASCII (Python 2 ldsc needs ASCII paths): %s" % (name, path))
if not os.path.exists(PY27) or not os.path.exists(MUNGE) or not os.path.exists(REF):
    sys.exit("ERROR: missing LDSC environment: python=%s munge=%s snplist=%s" % (PY27, MUNGE, REF))

JOBS = [('MDD_forMunge.sumstats', 'MDD'), ('PTSD_forMunge.sumstats', 'PTSD'),
        ('AMD_forMunge.sumstats', 'AMD'), ('CATARACT_forMunge.sumstats', 'CATARACT')]

# the Python 2 interpreter must not inherit PYTHONHOME / PYTHONPATH of the
# Python 3 launcher (otherwise it starts with the Python 3 standard library)
ENV = {k: v for k, v in os.environ.items() if not k.upper().startswith("PYTHON")}


def command(src, tag):
    return [PY27, MUNGE,
            '--sumstats', os.path.join(MUNGE_IN, src),
            '--merge-alleles', REF,
            '--out', os.path.join(MUNGE_OUT, tag),
            '--chunksize', '500000']


def start(src, tag):
    if not os.path.exists(os.path.join(MUNGE_IN, src)):
        sys.exit("ERROR: missing input %s (run 01_prep_munge.py first)" % os.path.join(MUNGE_IN, src))
    cmd = command(src, tag)
    con = os.path.join(LOGS, 'munge_%s.console.log' % tag)
    print('>>', tag, flush=True)
    print('   ' + ' '.join(cmd), flush=True)
    fh = open(con, 'wb')
    t0 = time.time()
    p = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, env=ENV)
    return {'tag': tag, 'cmd': cmd, 'p': p, 'fh': fh, 'con': con, 't0': t0}


pending = list(JOBS)
running = []
done = []
while pending or running:
    while pending and len(running) < MAX_PAR:
        running.append(start(*pending.pop(0)))
    time.sleep(1)
    still = []
    for j in running:
        rc = j['p'].poll()
        if rc is None:
            still.append(j)
            continue
        j['fh'].close()
        j['rc'] = rc
        j['secs'] = round(time.time() - j['t0'], 1)
        # ldsc writes its own log next to the output; keep a copy with the results
        ldsc_log = os.path.join(MUNGE_OUT, j['tag'] + '.log')
        j['ldsc_log'] = os.path.exists(ldsc_log)
        if j['ldsc_log']:
            shutil.copy2(ldsc_log, os.path.join(LOGS, 'munge_%s.log' % j['tag']))
        txt = open(ldsc_log, encoding='utf-8', errors='replace').read() if j['ldsc_log'] else ''
        j['finished'] = 'Conversion finished' in txt
        j['output'] = os.path.exists(os.path.join(MUNGE_OUT, j['tag'] + '.sumstats.gz'))
        print('<< %s exit=%s finished=%s output=%s wall=%ss' % (j['tag'], rc, j['finished'], j['output'], j['secs']),
              flush=True)
        done.append(j)
    running = still

with open(os.path.join(OUT, 'munge_run_times.tsv'), 'w', encoding='utf-8', newline='') as fo:
    fo.write('trait\texit_code\tconversion_finished\toutput_written\twall_seconds\tcommand\n')
    for j in done:
        fo.write('%s\t%s\t%s\t%s\t%s\t%s\n' % (j['tag'], j['rc'], j['finished'], j['output'], j['secs'],
                                                ' '.join(j['cmd'])))
bad = [j['tag'] for j in done if j['rc'] != 0 or not j['finished'] or not j['output']]
print('ALL_MUNGE_DONE' if not bad else 'MUNGE_FAILED: ' + ','.join(bad), flush=True)
sys.exit(1 if bad else 0)
