# -*- coding: utf-8 -*-
"""
MR redo, step 4 (2026-12-18): statistical power, an independent recomputation of the main estimates, and a
comparison with the results of the earlier pipeline.

Power (Methods 2.6, Burgess): OR80 = exp( (z(0.975) + z(0.80)) / sqrt(N P (1-P) sum R2) ), N and P = size and
case proportion of the outcome GWAS, sum R2 = variance of expression explained by the instruments of the unit.
Independent check: Wald ratio / IVW with multiplicative random effects, Cochran Q and leave-one-out recomputed
from the harmonised SNP-level table written by 03_mr.R, without TwoSampleMR.
Inputs : mr_results.tsv, mr_harmonised.tsv, instruments_final.tsv, preprocess_summary.tsv, screening.tsv
Outputs: mr_power.tsv, check_main.tsv, comparison_with_previous.tsv, unit_report.tsv
Usage: "D:/ana/python.exe" 04_power_check_report.py
"""
import csv
import math
import os
import statistics
import sys

from scipy.stats import chi2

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

sys.stdout.reconfigure(encoding='utf-8', errors='replace')
HERE = OUT                                   # results/08_eqtl_mr
PREV = in_path("previous_2026-12")           # extra/08_eqtl_mr.json: superseded 2026-12-17 tables for comparison
ND = statistics.NormalDist()
Z975, Z80 = ND.inv_cdf(0.975), ND.inv_cdf(0.80)
GWAS = {'MDD': (500190, 118811), 'PTSD': (1222882, 137136)}      # (total, cases) as in Methods 2.1


def rd(name, base=HERE):
    return list(csv.DictReader(open(os.path.join(base, name), encoding='utf-8'), delimiter='\t'))


def wr(name, rows, base=HERE):
    with open(os.path.join(base, name), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


res = rd('mr_results.tsv')
harm = rd('mr_harmonised.tsv')
ins = {r['rsid']: r for r in rd('instruments_final.tsv') if r['outcome'] == 'MDD'}

# ---------------------------------------------------------------- independent recomputation
check = []
for r in res:
    d = [x for x in harm if x['unit'] == r['unit'] and x['disease'] == r['outcome']]
    assert len(d) == int(r['n_instruments']) and {x['SNP'] for x in d} == set(r['instruments'].split(';')), (r['unit'], r['outcome'])
    b, se = [float(x['beta.outcome']) / float(x['beta.exposure']) for x in d], [float(x['se.outcome']) / abs(float(x['beta.exposure'])) for x in d]
    if len(d) == 1:
        est, s, q = b[0], se[0], None
    else:
        w = [1 / x ** 2 for x in se]
        est = sum(a * c for a, c in zip(w, b)) / sum(w)
        q = sum(a * (c - est) ** 2 for a, c in zip(w, b))
        s = math.sqrt(1 / sum(w)) * math.sqrt(max(q, len(d) - 1) / (len(d) - 1))
    p = math.erfc(abs(est / s) / math.sqrt(2))
    qp = float(chi2.sf(q, len(d) - 1)) if q is not None else None   # Cochran Q has n - 1 degrees of freedom
    loo = []
    if len(d) >= 2:
        for i in range(len(d)):
            bb = [c for j, c in enumerate(b) if j != i]
            ss = [c for j, c in enumerate(se) if j != i]
            if len(bb) == 1:
                loo.append((bb[0], math.erfc(abs(bb[0] / ss[0]) / math.sqrt(2))))
            else:
                w = [1 / x ** 2 for x in ss]
                e2 = sum(a * c for a, c in zip(w, bb)) / sum(w)
                q2 = sum(a * (c - e2) ** 2 for a, c in zip(w, bb))
                s2 = math.sqrt(1 / sum(w)) * math.sqrt(max(q2, len(bb) - 1) / (len(bb) - 1))
                loo.append((e2, math.erfc(abs(e2 / s2) / math.sqrt(2))))
    check.append({
        'unit': r['unit'], 'outcome': r['outcome'], 'n': len(d),
        'OR_tsmr': r['OR'], 'OR_recomputed': '%.10g' % math.exp(est),
        'P_tsmr': '%.10g' % float(r['p']), 'P_recomputed': '%.10g' % p,
        'Q_tsmr': r['Q'], 'Q_recomputed': '' if q is None else '%.3f' % q,
        'Q_P_tsmr': r['Q_p'], 'Q_P_recomputed': '' if qp is None else '%.3g' % qp,
        'LOO_max_P_tsmr': r['LOO_max_p'], 'LOO_max_P_recomputed': '' if not loo else '%.3g' % max(x[1] for x in loo),
        'R2_exposure': r['R2_exposure'],
    })
bad = [c for c in check if abs(float(c['OR_tsmr']) / float(c['OR_recomputed']) - 1) > 1e-6
       or not (1 - 1e-6 < float(c['P_tsmr']) / float(c['P_recomputed']) < 1 + 1e-6)]
wr('check_main.tsv', check)
print('independent recomputation of Wald / IVW: %d of %d tests agree with TwoSampleMR to 6 significant digits%s' % (
    len(check) - len(bad), len(check), '' if not bad else ' | DISAGREE: %s' % [(c['unit'], c['outcome']) for c in bad]))
print('Cochran Q / leave-one-out recomputed: %s' % '; '.join(
    '%s Q=%s/%s LOOmaxP=%s/%s' % (c['unit'][:22], c['Q_tsmr'][:6], c['Q_recomputed'][:6], c['LOO_max_P_tsmr'][:6], c['LOO_max_P_recomputed'][:6])
    for c in check if c['n'] >= 2))

# ---------------------------------------------------------------- power
power = []
for r in res:
    N, ncase = GWAS[r['outcome']]
    P = ncase / N
    r2 = float(r['R2_exposure'])
    A = N * P * (1 - P) * r2
    power.append({
        'unit': r['unit'], 'outcome': r['outcome'], 'n_instruments': r['n_instruments'], 'N_eqtl': ins[r['instruments'].split(';')[0]]['N_eqtl'],
        'N_outcome': N, 'cases': ncase, 'case_fraction': '%.4f' % P, 'sum_R2': '%.4f' % r2,
        'OR80': '%.3f' % math.exp((Z975 + Z80) / math.sqrt(A)),
        'OR80_power_at_observed': '%.2f' % ND.cdf(math.sqrt(A) * abs(float(r['b'])) - Z975),
        'OR': r['OR'], 'P': r['p'], 'BH_P': r['adj_p'],
    })
wr('mr_power.tsv', power)

# ---------------------------------------------------------------- comparison with the earlier pipeline
old = {(x['pair'], x['outcome']): x for x in rd('eqtl_mr_main_riskfactor_BH.tsv', PREV)}
oldp = {(x['pair'], x['outcome']): x for x in rd('previous_mr_power.tsv', PREV)}
oldins = {(x['pair'], x['outcome']): x['snps_kept'] for x in rd('eqtl_mr_main_riskfactor.tsv', PREV)}
comp = []
for r in res:
    o = old[(r['unit'], r['outcome'])]
    same_ins = set(o['snps_kept'].split(';')) == set(r['instruments'].split(';'))
    comp.append({
        'unit': r['unit'], 'outcome': r['outcome'],
        'old_instruments': o['snps_kept'], 'new_instruments': r['instruments'], 'same_instruments': 'yes' if same_ins else 'no',
        'old_OR': '%.4f' % float(o['OR']), 'new_OR': r['OR'], 'old_P': o['pval'], 'new_P': r['p'],
        'old_BH_P': '%.4g' % float(o['adj_p']), 'new_BH_P': '%.4g' % float(r['adj_p']),
        'old_OR80': oldp[(r['unit'], r['outcome'])]['OR80_0.05'], 'new_OR80': [x for x in power if x['unit'] == r['unit'] and x['outcome'] == r['outcome']][0]['OR80'],
        'old_WM_P': '' if o['WM_p'] == 'NA' else o['WM_p'], 'new_WM_P': '' if r['WM_p'] == 'NA' else '%.3g' % float(r['WM_p']),
        'old_Egger_int_P': '' if o['Egger_int_p'] == 'NA' else o['Egger_int_p'], 'new_Egger_int_P': '' if r['Egger_int_p'] == 'NA' else '%.3g' % float(r['Egger_int_p']),
        'old_Q_P': '' if o['Q_p'] == 'NA' else o['Q_p'], 'new_Q_P': '' if r['Q_p'] == 'NA' else '%.3g' % float(r['Q_p']),
        'old_LOO_max_P': '' if o['LOO_min_p'] == 'NA' else '%.3g' % (1 - float(o['LOO_min_p'])), 'new_LOO_max_P': '' if r['LOO_max_p'] == 'NA' else '%.3g' % float(r['LOO_max_p']),
    })
wr('comparison_with_previous.tsv', comp)
chg = [c for c in comp if c['same_instruments'] == 'no']
same_p = [c for c in comp if c['same_instruments'] == 'yes' and abs(float(c['old_P']) / float(c['new_P']) - 1) < 1e-6]
print('comparison with the earlier pipeline: %d tests | same instruments: %d | of which P identical: %d | instruments changed: %s' % (
    len(comp), len(comp) - len(chg), len(same_p), [(c['unit'], c['outcome']) for c in chg]))
for c in chg:
    print('  %-22s %-4s old %s -> new %s | P %s -> %s | BH %s -> %s' % (c['unit'][:22], c['outcome'], c['old_instruments'], c['new_instruments'],
                                                                       c['old_P'], c['new_P'], c['old_BH_P'], c['new_BH_P']))
print('BH-adjusted P values that moved although the instruments are the same (the correction is over all 24 tests): %s' % [
    (c['unit'], c['outcome']) for c in comp if c['same_instruments'] == 'yes' and c['old_BH_P'] != c['new_BH_P']])

# ---------------------------------------------------------------- per-unit report
summ = rd('preprocess_summary.tsv')
scr = rd('screening.tsv')
res_by = {}
for r in res:
    res_by.setdefault(r['unit'], {})[r['outcome']] = r
units = []
for s in summ:
    u = s['unit']
    sc = [x for x in scr if x['unit'] == u]
    kept = [x['instrument'] for x in sc if x['decision'] == 'kept']
    rec = {
        'unit': u, 'gene': s['gene'], 'brain_region': s['tissue'].replace('_', ' '), 'N_eqtl': s['N_eqtl'],
        'n_eqtl_pairs': s['n_pairs'], 'n_palindromic': s['n_palindromic'], 'n_after_rs_and_palindrome_filter': s['n_after_step2'],
        'n_not_in_LD_panel': s['not_in_panel'], 'n_LD_groups': s['n_groups'],
        'representatives': s['representatives'], 'group_sizes': s['group_sizes'],
        'removed_missing_in_GWAS': s['missing_in_GWAS'], 'removed_F_below_10': s['F_below_10'],
        'n_candidates': s['n_candidates'],
        'removed_risk_factor': ';'.join('%s(%s)' % (x['instrument'], x['risk_factor_hits'].split(']')[0] + ']') for x in sc if x['decision'] == 'excluded'),
        'n_instruments': len(kept), 'instruments': ';'.join(kept),
        'MDD_OR': '', 'MDD_P': '', 'MDD_BH_P': '', 'PTSD_OR': '', 'PTSD_P': '', 'PTSD_BH_P': '', 'status': '',
    }
    if u in res_by:
        m, t = res_by[u]['MDD'], res_by[u]['PTSD']
        rec.update(MDD_OR='%.3f (%.3f-%.3f)' % (float(m['OR']), float(m['OR_lci']), float(m['OR_uci'])), MDD_P=m['p'], MDD_BH_P=m['adj_p'],
                   PTSD_OR='%.3f (%.3f-%.3f)' % (float(t['OR']), float(t['OR_lci']), float(t['OR_uci'])), PTSD_P=t['p'], PTSD_BH_P=t['adj_p'],
                   status='analysed (2 tests)')
    else:
        rec['status'] = 'not analysed: no instrument left'
    units.append(rec)
wr('unit_report.tsv', units)
print('units: %d | analysed: %d | not analysed: %d' % (len(units), sum(x['status'].startswith('analysed') for x in units),
                                                      sum(not x['status'].startswith('analysed') for x in units)))
