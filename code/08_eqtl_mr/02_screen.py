# -*- coding: utf-8 -*-
"""
MR redo, step 2 (2026-12-18): risk-factor screening of every candidate instrument (Methods 2.6).
For each candidate: LD proxies with r2 >= 0.8 in the 1000 Genomes EUR panel within 500 kb (PLINK 1.9), then all
GWAS Catalog associations of the candidate and of its proxies (REST API v2). A candidate is excluded when the
candidate itself or any proxy has a genome-wide significant association (P < 5e-8) with a risk factor.
Risk factors (as listed in the Methods): smoking; alcohol and cannabis use; body mass index and body shape;
sleep and insomnia; educational attainment.
Inputs : candidates.tsv (01_preprocess.py)
Outputs: proxies.tsv, gwascat_associations.tsv, screening.tsv, instruments_final.tsv
Usage: "D:/ana/python.exe" 02_screen.py
"""
import collections
import csv
import datetime
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import requests

import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP


def in_path(key):
    """Value of an extra-config key; relative paths resolve against the repository root; '' stays ''."""
    v = CFG.get(key, '')
    if not v:
        return ''
    return v if os.path.isabs(v) else os.path.normpath(os.path.join(REPO, v))

import requests

sys.stdout.reconfigure(encoding='utf-8', errors='replace')
HERE = OUT                                   # results/08_eqtl_mr
PLINK = CFG["plink"]                         # extra/08_eqtl_mr.json
PANEL = P("ld_panel_prefix")
OLD_DL = in_path("gwascat_old_dl")           # optional: downloads of 2026-12-17, reused for variants fetched then
if not OLD_DL or not os.path.isdir(OLD_DL):
    OLD_DL = os.path.join(HERE, '_no_old_downloads')     # nothing to reuse -> everything is fetched
DL = os.path.join(HERE, 'gwascat')
os.makedirs(DL, exist_ok=True)
URL = 'https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=%s&page=0&size=500'
P_GWS = 5e-8
RISK = {                                               # EFO trait -> risk-factor category of the Methods
    'smoking': r'smok|cigarette|tobacco|nicotine',
    'alcohol and cannabis': r'alcohol|drink|cannabis',
    'body mass index and body shape': r'body mass|body weight|body shape|waist|hip |anthropometric',
    'sleep and insomnia': r'insomnia|sleep',
    'educational attainment': r'educational attainment|years of education',
}
LOG = open(os.path.join(HERE, '02_screen.out.txt'), 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    LOG.write(s + '\n')
    LOG.flush()


# ---------------------------------------------------------------- candidates and proxies
cand_all = list(csv.DictReader(open(os.path.join(HERE, 'candidates.tsv'), encoding='utf-8'), delimiter='\t'))
cand = [r for r in cand_all if r['outcome'] == 'MDD']        # one row per candidate instrument (screening is per instrument)
by_chr = collections.defaultdict(list)
for r in cand:
    by_chr[r['chr']].append(r['panel_id'])
proxies = []                                               # (instrument, proxy, r2)
for chr_, ids in by_chr.items():
    out = os.path.join(HERE, 'proxies_chr%s' % chr_)
    r = subprocess.run([PLINK, '--bfile', PANEL, '--allow-no-sex', '--chr', chr_, '--ld-snps', ','.join(sorted(set(ids))),
                        '--r2', '--ld-window', '999999', '--ld-window-kb', '500', '--ld-window-r2', '0.8', '--out', out],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError('PLINK failed: ' + r.stdout[-400:])
    for line in open(out + '.ld'):
        f = line.split()
        if f and f[0].isdigit() and f[2] != f[5]:
            proxies.append((f[2], f[5], float(f[6])))
with open(os.path.join(HERE, 'proxies.tsv'), 'w', encoding='utf-8') as fh:
    fh.write('instrument\tproxy\tr2\n')
    for p in sorted(proxies):
        fh.write('%s\t%s\t%.4f\n' % p)
prox_of = collections.defaultdict(list)
for a, b, x in proxies:
    prox_of[a].append((b, x))
say('candidate instruments: %d | proxies with r2 >= 0.8 within 500 kb: %d pairs | per instrument: %s' % (
    len(cand), len(proxies), {r['rsid']: len(prox_of[r['panel_id']]) for r in cand}))

# ---------------------------------------------------------------- GWAS Catalog
snps = sorted({r['panel_id'] for r in cand} | {b for _, b, _ in proxies})
reused = sum(1 for s in snps if os.path.exists(os.path.join(OLD_DL, 'assoc_%s.json' % s))
             and os.path.getsize(os.path.join(OLD_DL, 'assoc_%s.json' % s)) > 20)
for s in snps:
    old = os.path.join(OLD_DL, 'assoc_%s.json' % s)
    if os.path.exists(old) and os.path.getsize(old) > 20 and not os.path.exists(os.path.join(DL, 'assoc_%s.json' % s)):
        with open(old, 'rb') as fi, open(os.path.join(DL, 'assoc_%s.json' % s), 'wb') as fo:
            fo.write(fi.read())
todo = [s for s in snps if not os.path.exists(os.path.join(DL, 'assoc_%s.json' % s))]
say('variants to look up: %d | catalogue files reused from 2026-12-17: %d | to download now: %d' % (len(snps), reused, len(todo)))


def fetch(rs):
    out = os.path.join(DL, 'assoc_%s.json' % rs)
    for k in range(4):
        try:
            r = requests.get(URL % rs, timeout=120)
            if r.status_code == 200 and len(r.content) > 20:
                with open(out, 'wb') as fh:
                    fh.write(r.content)
                return 'ok'
            code = r.status_code
        except Exception as e:                              # noqa: BLE001
            code = str(e)[:60]
        time.sleep(3 * (k + 1))
    return 'FAILED %s' % code


if todo:
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=6) as ex:
        res = list(ex.map(fetch, todo))
    say('downloaded now (%s): %d | failed: %d | %.0f s' % (
        datetime.date.today().isoformat(), sum(x == 'ok' for x in res), sum(x != 'ok' for x in res), time.time() - t0))
    bad = [s for s, x in zip(todo, res) if x != 'ok']
    if bad:
        say('FAILED variants:', bad)

ass = collections.defaultdict(list)                         # query rs -> association records
problems = []
for s in snps:
    f = os.path.join(DL, 'assoc_%s.json' % s)
    if not os.path.exists(f):
        problems.append((s, 'no file'))
        continue
    d = json.load(open(f, encoding='utf-8'))                # downloaded data: parsed as JSON only
    page = d.get('page') or {}
    if page.get('totalPages', 1) > 1:
        problems.append((s, 'more than one page: %s' % page))
    for a in (d.get('_embedded') or {}).get('associations') or []:
        m, e = a.get('pvalue_mantissa'), a.get('pvalue_exponent')
        pv = float(m) * 10.0 ** int(e) if (m is not None and e is not None) else None
        traits = '|'.join('%s:%s' % (t.get('efo_id'), t.get('efo_trait')) for t in (a.get('efo_traits') or []))
        ass[s].append({'query_rs': s, 'accession': a.get('accession_id'), 'pubmed': a.get('pubmed_id'),
                       'author': a.get('first_author'), 'pvalue': '' if pv is None else '%.3g' % pv, 'gws': int(pv is not None and pv < P_GWS),
                       'efo_traits': traits, 'reported_trait': '|'.join(a.get('reported_trait') or [])})
say('catalogue files: %d | variants with >=1 association: %d | association rows: %d | problems: %s' % (
    len(snps) - len(problems), sum(1 for s in snps if ass[s]), sum(len(v) for v in ass.values()), problems or 'none'))
with open(os.path.join(HERE, 'gwascat_associations.tsv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=['query_rs', 'accession', 'pubmed', 'author', 'pvalue', 'gws', 'efo_traits', 'reported_trait'],
                       delimiter='\t', lineterminator='\n')
    w.writeheader()
    for s in snps:
        w.writerows(ass[s])


def category(trait):
    hits = [k for k, pat in RISK.items() if re.search(pat, trait, re.I)]
    return hits[0] if hits else ''


# ---------------------------------------------------------------- screening
rows = []
for r in cand:
    ins = r['panel_id']
    trig, other = [], []
    for q, src in [(ins, 'itself')] + [(b, 'proxy r2=%.2f' % x) for b, x in prox_of[ins]]:
        for a in ass[q]:
            if not a['gws']:
                continue
            for t in a['efo_traits'].split('|'):
                trait = t.split(':', 1)[1] if ':' in t else t
                cat = category(trait)
                rec = {'trait': trait, 'category': cat, 'source': src, 'variant': q, 'p': a['pvalue'],
                       'accession': a['accession'], 'pubmed': a['pubmed'], 'author': a['author']}
                (trig if cat else other).append(rec)
    best = collections.OrderedDict()                        # per trait: from the instrument itself if possible, smallest P
    for x in sorted(trig, key=lambda x: (x['source'] != 'itself', float(x['p']))):
        best.setdefault((x['trait'], x['category']), x)
    rows.append({
        'unit': r['unit'], 'instrument': r['rsid'], 'group_size': r['group_size'], 'F': r['F'],
        'n_proxies_r2_0.8': len(prox_of[ins]),
        'risk_factor_hits': '; '.join('%s [%s; %s; P=%s; %s]' % (k[0], k[1], v['source'], v['p'], v['accession'])
                                      for k, v in best.items()),
        'n_risk_factor_traits': len(best),
        'other_GWS_traits_self': '; '.join(sorted({x['trait'] for x in other if x['source'] == 'itself'})),
        'decision': 'excluded' if best else 'kept',
    })
with open(os.path.join(HERE, 'screening.tsv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t', lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
excluded = {x['instrument'] for x in rows if x['decision'] == 'excluded'}
final = [r for r in cand_all if r['rsid'] not in excluded]  # both outcomes of every kept instrument
with open(os.path.join(HERE, 'instruments_final.tsv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=list(cand_all[0].keys()) + ['decision'], delimiter='\t', lineterminator='\n')
    w.writeheader()
    for r in cand_all:
        w.writerow(dict(r, decision='excluded' if r['rsid'] in excluded else 'kept'))
say('candidates screened: %d | excluded by a risk factor: %d | kept instrument x unit records: %d (%d distinct SNPs)' % (
    len(cand), len(excluded), len(final), len({r['rsid'] for r in final})))
say('kept instruments per unit: %s' % {u: len([r for r in final if r['unit'] == u]) for u in sorted({r['unit'] for r in cand})})
for x in rows:
    say('  %-30s %-12s %-8s %s' % (x['unit'][:30], x['instrument'], x['decision'], x['risk_factor_hits'] or '-'))
say('units with no instrument left: %s' % sorted({r['unit'] for r in cand} - {r['unit'] for r in final}))
LOG.close()
