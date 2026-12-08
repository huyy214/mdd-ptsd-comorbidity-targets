# =====================================================================
# 10_string_network / 04: compare a re-run with the archived network of the paper
#
# New verification script (not part of the original analysis). It compares the
# files in results/10_string_network with the archived tables in
# data/10_string_network and prints the numbers quoted in Results 3.5.
# Community labels are compared label-invariantly (Louvain numbering is
# arbitrary); the label mapping is printed because Table S10, Table S11 and the
# figure use the archived numbering.
#
# Input : OUT/* (01 to 03) and REPO/data/10_string_network/* (reference)
# Output: OUT/comparison_with_reference.tsv
# =====================================================================
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import OUT, P, REPO, SCRATCH, STEP  # noqa: E402,F401

import csv  # noqa: E402
from collections import Counter, defaultdict  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

REF = os.path.join(REPO, 'data', STEP)
SEEDS = ['CD40', 'SLC12A5', 'TRAF3', 'LRFN5', 'TMEM106B', 'BAG5', 'B3GLCT', 'CNTF']
rows_out = []


def rec(item, reference, rerun, status):
    rows_out.append((item, str(reference), str(rerun), status))
    print('%-34s | %-40s | %-40s | %s' % (item, str(reference)[:40], str(rerun)[:40], status))


def read_tsv(path):
    with open(path, encoding='utf-8-sig') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def edges_of(path):
    return {frozenset((r['preferredName_A'], r['preferredName_B'])): float(r['score'])
            for r in read_tsv(path)}


def components(edge_pairs):
    adj = defaultdict(set)
    for p in edge_pairs:
        a, b = tuple(p)
        adj[a].add(b)
        adj[b].add(a)
    seen, comps = set(), []
    for n in adj:
        if n in seen:
            continue
        stack, comp = [n], []
        seen.add(n)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        comps.append(comp)
    return sorted(comps, key=len, reverse=True)


def exists(*names):
    return all(os.path.exists(os.path.join(d, n)) for d, n in zip(names[0::2], names[1::2]))


# ---- 1. STRING version -------------------------------------------------
v_run = v_ref = 'n/a'
if os.path.exists(os.path.join(OUT, 'string_version.tsv')):
    v_run = read_tsv(os.path.join(OUT, 'string_version.tsv'))[0]['string_version']
if os.path.exists(os.path.join(REF, 'string_version.tsv')):
    v_ref = read_tsv(os.path.join(REF, 'string_version.tsv'))[0]['string_version']
rec('STRING version', v_ref, v_run, 'MATCH' if v_run == v_ref else 'MISMATCH')

# ---- 2. network --------------------------------------------------------
e_run = edges_of(os.path.join(OUT, 'step2_induced.tsv'))
e_ref = edges_of(os.path.join(REF, 'step2_induced.tsv'))
n_run, n_ref = set().union(*e_run), set().union(*e_ref)
rec('nodes', len(n_ref), len(n_run), 'MATCH' if n_run == n_ref else 'MISMATCH')
if n_run != n_ref:
    print('   only in re-run:', sorted(n_run - n_ref), '| only in reference:', sorted(n_ref - n_run))
rec('edges', len(e_ref), len(e_run), 'MATCH' if set(e_run) == set(e_ref) else 'MISMATCH')
if set(e_run) != set(e_ref):
    print('   pairs only in re-run:', sorted(tuple(sorted(p)) for p in set(e_run) - set(e_ref)))
    print('   pairs only in reference:', sorted(tuple(sorted(p)) for p in set(e_ref) - set(e_run)))
common = set(e_run) & set(e_ref)
max_d = max((abs(e_run[p] - e_ref[p]) for p in common), default=0.0)
rec('max |score difference| (common edges)', 0, '%.4g' % max_d, 'MATCH' if max_d == 0 else 'MISMATCH')
deg_run = Counter()
for p in e_run:
    for x in p:
        deg_run[x] += 1
mean_deg_run = sum(deg_run.values()) / len(deg_run)
rec('mean degree', '9.5 (main text; %.4f archived)' % (
    2 * len(e_ref) / len(n_ref)), '%.4f' % mean_deg_run,
    'MATCH' if abs(mean_deg_run - 2 * len(e_ref) / len(n_ref)) < 5e-3 else 'MISMATCH')

# ---- 3. communities ----------------------------------------------------
c_run_path, c_ref_path = os.path.join(OUT, 'communities.tsv'), os.path.join(REF, 'communities.tsv')
c_run = {r['node']: int(r['community']) for r in csv.DictReader(open(c_run_path))}
c_ref = {r['node']: int(r['community']) for r in csv.DictReader(open(c_ref_path))}
s_run, s_ref = Counter(c_run.values()), Counter(c_ref.values())
rec('number of communities', len(s_ref), len(s_run), 'MATCH' if len(s_run) == len(s_ref) else 'MISMATCH')
rec('community sizes (descending)', sorted(s_ref.values(), reverse=True),
    sorted(s_run.values(), reverse=True),
    'MATCH' if sorted(s_run.values(), reverse=True) == sorted(s_ref.values(), reverse=True) else 'MISMATCH')
# label-invariant partition comparison
labels = defaultdict(set)
for node, lab in c_ref.items():
    labels[lab].add(c_run.get(node))
same_partition = (set(c_run) == set(c_ref) and all(len(v) == 1 for v in labels.values())
                  and len(set(next(iter(v)) for v in labels.values())) == len(labels))
mapping = {lab: sorted(v)[0] if len(v) == 1 else sorted(v) for lab, v in sorted(labels.items())}
rec('partition (label-invariant)', 'archived communities.tsv',
    'identical' if same_partition else 'different', 'MATCH' if same_partition else 'MISMATCH')
print('   label mapping reference -> re-run:', mapping)
rec('community labels', 'same numbering', 'same numbering' if mapping == {k: k for k in mapping} else mapping,
    'MATCH' if mapping == {k: k for k in mapping} else 'MISMATCH')


def shared_seeds(c):
    by = defaultdict(list)
    for s in SEEDS:
        by[c[s]].append(s)
    return sorted(tuple(v) for v in by.values() if len(v) > 1)


sh_run, sh_ref = shared_seeds(c_run), shared_seeds(c_ref)
rec('seeds sharing a community', sh_ref, sh_run, 'MATCH' if sh_run == sh_ref else 'MISMATCH')


def b3(c, edge_pairs):
    comp = next(x for x in components(edge_pairs) if 'B3GLCT' in x)
    comm = sorted(n for n, lab in c.items() if lab == c['B3GLCT'])
    return '%d nodes; equals community of B3GLCT: %s; main component %d nodes' % (
        len(comp), sorted(comp) == comm, len(components(edge_pairs)[0]))


b3_run, b3_ref = b3(c_run, set(e_run)), b3(c_ref, set(e_ref))
rec('component of B3GLCT', b3_ref, b3_run, 'MATCH' if b3_run == b3_ref else 'MISMATCH')

# ---- 4. betweenness ----------------------------------------------------
bt_run = {r['node']: float(r['bt']) for r in csv.DictReader(open(os.path.join(OUT, 'rank_metrics_89.csv')))}
bt_ref = {r['node']: float(r['bt']) for r in csv.DictReader(open(os.path.join(REF, 'rank_metrics_89.csv')))}
max_bt = max((abs(bt_run[n] - bt_ref[n]) for n in set(bt_run) & set(bt_ref)), default=float('nan'))
rec('max |betweenness difference| (all nodes)', 0, '%.3g' % max_bt,
    'MATCH' if max_bt <= 1e-9 else 'MISMATCH')
order_run = sorted(SEEDS, key=lambda s: -bt_run[s])
order_ref = sorted(SEEDS, key=lambda s: -bt_ref[s])
rec('target order by betweenness', order_ref, order_run, 'MATCH' if order_run == order_ref else 'MISMATCH')
for s in order_run:
    rec('betweenness %s' % s, '%.4f (rank %d)' % (bt_ref[s], order_ref.index(s) + 1),
        '%.4f (rank %d)' % (bt_run[s], order_run.index(s) + 1),
        'MATCH' if abs(bt_run[s] - bt_ref[s]) <= 5e-5 and order_run.index(s) == order_ref.index(s) else 'MISMATCH')
rec('SLC12A5 / TMEM106B ratio', '%.2f' % (bt_ref['SLC12A5'] / bt_ref['TMEM106B']),
    '%.2f' % (bt_run['SLC12A5'] / bt_run['TMEM106B']),
    'MATCH' if abs(bt_run['SLC12A5'] / bt_run['TMEM106B'] - bt_ref['SLC12A5'] / bt_ref['TMEM106B']) < 0.01
    else 'MISMATCH')

# ---- 5. Table S10 ------------------------------------------------------
s10_run, s10_ref = os.path.join(OUT, 'S10_new_89genes.tsv'), os.path.join(REF, 'S10_new_89genes.tsv')
if os.path.exists(s10_run) and os.path.exists(s10_ref):
    a, b = read_tsv(s10_run), read_tsv(s10_ref)
    ndiff = sum(1 for x, y in zip(a, b) if x != y) + abs(len(a) - len(b))
    rec('Table S10 rows differing', 0, ndiff, 'MATCH' if ndiff == 0 else 'MISMATCH')
else:
    rec('Table S10 rows differing', 'archived S10_new_89genes.tsv', 'file missing (run 03)', 'NOT RUN')

with open(os.path.join(OUT, 'comparison_with_reference.tsv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['item', 'reference', 'rerun', 'status'])
    w.writerows(rows_out)
n_bad = sum(1 for r in rows_out if r[3] == 'MISMATCH')
print('\n%d items compared, %d mismatch(es). Saved comparison_with_reference.tsv' % (len(rows_out), n_bad))
sys.exit(1 if n_bad else 0)
