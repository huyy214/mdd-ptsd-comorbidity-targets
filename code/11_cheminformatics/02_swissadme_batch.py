# =====================================================================
# Step 11_cheminformatics (repository port, 2026-12-08)
# Batch query of SwissADME (https://www.swissadme.ch) by POSTing the SMILES
# field, the only interface that works from this network (the browser
# automation does not submit). Parses WLOGP, TPSA, BBB and P-glycoprotein
# rows from the returned HTML, one block per molecule.
# Ported from the ad-hoc workflow of 2026-11-28 (project memory note).
# The archived web result of 2026-11-28 is committed in
# data/11_cheminformatics/swissadme_web_result_20261128.tsv; re-running this
# script is optional and slow (about 1 min per molecule).
# Usage, from this folder:   python 02_swissadme_batch.py [proxy_host:port]
# Paper: Methods 2.9, Results 3.6, Table S13
# =====================================================================
import os
import re
import subprocess
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, '_common', 'repo_config.py')):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, '_common'))
from repo_config import REPO, OUT, STEP

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

S13 = os.path.join(REPO, 'data', '11_cheminformatics', 'S13_compound_properties_bbb.tsv')
rows = [ln.split('\t') for ln in open(S13, encoding='utf-8').read().splitlines() if ln.strip()]
hdr, data = rows[0], rows[1:]
smiles = '\n'.join(r[hdr.index('SMILES')] for r in data)
smi_file = os.path.join(OUT, 'swissadme_smiles.txt')
os.makedirs(OUT, exist_ok=True)
open(smi_file, 'w', encoding='utf-8', newline='\n').write(smiles + '\n')

proxy = sys.argv[1] if len(sys.argv) > 1 else None
cmd = ['curl', '-s', '-m', '900', '-A', 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)',
       '--data-urlencode', 'smiles@' + smi_file, 'https://www.swissadme.ch/index.php']
if proxy:
    cmd = ['curl', '-s', '-m', '900', '-x', proxy, '-A', 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)',
           '--data-urlencode', 'smiles@' + smi_file, 'https://www.swissadme.ch/index.php']
html = subprocess.run(cmd, capture_output=True).stdout.decode('utf-8', errors='replace')
open(os.path.join(OUT, 'swissadme_raw.html'), 'w', encoding='utf-8').write(html)
print('response %d bytes' % len(html))

# the result table repeats one <tr> per property and one column per molecule,
# framed by the row holding the submitted SMILES
blocks = re.split(r'<tr[^>]*>\s*<td[^>]*>SMILES', html)
molecules = blocks[1:] if len(blocks) > 1 else []
out = ['compound\tWLOGP\tTPSA\tBBB\tPgp']


def row_values(block, label):
    m = re.search(r'<tr[^>]*>\s*<td[^>]*>([^<]*%s[^<]*)</td>(.*?)</tr>' % re.escape(label), block, re.S)
    if not m:
        return []
    vals = re.findall(r'<td[^>]*>\s*([^<]*?)\s*</td>', m.group(2))
    return vals


for r, block in zip(data, molecules):
    name = r[0]
    wlogp = row_values(block, 'WLOGP')
    tpsa = row_values(block, 'TPSA')
    bbb = row_values(block, 'BBB permeation')
    pgp = row_values(block, 'P-glycoprotein')
    vals = [wlogp[0] if wlogp else '', tpsa[0] if tpsa else '', bbb[0] if bbb else '', pgp[0] if pgp else '']
    out.append(name + '\t' + '\t'.join(v.replace('\u00c5', 'A') for v in vals))

dst = os.path.join(OUT, 'swissadme_web_result_rerun.tsv')
open(dst, 'w', encoding='utf-8', newline='\n').write('\n'.join(out) + '\n')
print('written', dst)
