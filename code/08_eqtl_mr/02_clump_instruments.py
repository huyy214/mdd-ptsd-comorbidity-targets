# 08_eqtl_mr, script 02: clumping of the significant cis-eQTLs of each supported gene x brain
# region against the 1000 Genomes phase 3 EUR panel (PLINK 1.9 --clump).
# The original run started PLINK from the command line; no script was archived. The command and
# its parameters are taken from the "Options in effect" block of the PLINK log files of that run
# (plink_win64_20250819, v1.9.0-b.7.11: --clump-field P --clump-kb 500 --clump-p1 1 --clump-r2 0.1
# --clump-snp-field SNP). See README.md.
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import glob, subprocess, sys, time

PLINK = P("plink")
BFILE = P("ld_panel_prefix")
CLUMP_DIR = os.path.join(SCRATCH, "clump")      # written by script 01
# numeric settings are read from the configuration dictionary (P() only accepts text values)
KB, R2, P1 = (str(CFG[k]) for k in ("clump_kb", "clump_r2", "clump_p1"))

if not os.path.exists(PLINK):
    sys.exit("PLINK executable not found (config: plink): " + PLINK)
if not os.path.exists(BFILE + ".bim"):
    sys.exit("LD reference panel not found (config: ld_panel_prefix): " + BFILE)

inputs = sorted(glob.glob(os.path.join(CLUMP_DIR, "*.tsv")))
if not inputs:
    sys.exit("no clumping input files in " + CLUMP_DIR + " (run 01_eqtl_mr_prep.py first)")

console = open(os.path.join(SCRATCH, "plink_console.log"), "w")
t0 = time.time()
n_ok = 0
failed = []
for f in inputs:
    base = os.path.splitext(os.path.basename(f))[0]
    cmd = [PLINK, "--bfile", BFILE,
           "--clump", base + ".tsv",
           "--clump-snp-field", "SNP",
           "--clump-field", "P",
           "--clump-p1", P1,
           "--clump-r2", R2,
           "--clump-kb", KB,
           "--out", base]
    # PLINK writes <base>.clumped / .log / .nosex next to --out: the command runs inside the
    # clumping folder with a bare file name, exactly like the original run.
    r = subprocess.run(cmd, cwd=CLUMP_DIR, stdout=console, stderr=subprocess.STDOUT)
    ok = (r.returncode == 0) and os.path.exists(os.path.join(CLUMP_DIR, base + ".clumped"))
    n_ok += ok
    if not ok:
        failed.append(base)
    print(f"{base:45s} exit={r.returncode} clumped_file={'yes' if ok else 'NO'}")
console.close()
print(f"clumped {n_ok} of {len(inputs)} inputs in {time.time() - t0:.0f} s -> {CLUMP_DIR}")
if failed:
    sys.exit("PLINK failed for: " + ", ".join(failed))
