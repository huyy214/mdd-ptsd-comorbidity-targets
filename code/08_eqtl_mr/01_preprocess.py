# -*- coding: utf-8 -*-
"""
MR redo, step 1 (2026-12-18): instrument selection for every "gene x brain region" unit, following Methods 2.6
step by step. One audit file per unit (units/<unit>.snps.tsv) records the fate of every variant.

Steps per unit, all on the eQTL data of that brain region only:
  1  significant cis-eQTLs of the gene in GTEx v8 (GTEx's own threshold)
  2  drop variants without an rs ID, then palindromic variants
  3  link every remaining variant to the 1000 Genomes EUR reference panel (by rs ID, else by lifted-over position
     and alleles); variants that cannot be linked cannot be evaluated for LD and are set aside (counted)
  4  LD grouping as written in the Methods: two variants within 500 kb with r2 >= 0.1 belong to one group, the
     lowest-P variant of a group is the representative. r2 comes from PLINK 1.9 (--r2 square). For comparison the
     representative set of PLINK --clump (what the earlier pipeline used) is recorded as well.
  5  drop representatives missing from the MDD or the PTSD GWAS
  6  drop representatives with F < 10 (F = beta^2 / se^2)
  7  allele frequency in the panel and R2 = 2 f (1-f) beta^2 (used later by Steiger and the power calculation)
Risk-factor screening is step 2 of the redo (02_screen.py).
Usage: "D:/ana/python.exe" 01_preprocess.py
"""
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

import collections
import csv
import gzip
import subprocess

from pyliftover import LiftOver

sys.stdout.reconfigure(encoding='utf-8', errors='replace')
HERE = OUT                                   # results/08_eqtl_mr (gitignored); curated tables are committed under data/
GTEX = P("gtex_eqtl_dir")
COLOC = in_path("eqtl_coloc_results")        # extra/08_eqtl_mr.json (step 07 output, or the archived table)
QC = {'MDD': os.path.join(P("scratch"), '02_qc', 'MDD.qc.tsv.gz'),
      'PTSD': os.path.join(P("scratch"), '02_qc', 'PTSD.qc.tsv.gz')}
PLINK = CFG["plink"]                         # extra/08_eqtl_mr.json
PANEL = P("ld_panel_prefix")
CHAIN = in_path("liftover_chain")            # extra/08_eqtl_mr.json
RS_MAP = in_path("variant_rsid_map") or os.path.join(P("scratch"), '07_eqtl_coloc', 'variant_rsid_map.tsv')
GENE_ORDER = ['CD40', 'SLC12A5', 'DRD2', 'TRAF3', 'LRFN5', 'TMEM106B', 'BAG5', 'B3GALTL', 'CNTF', 'MED19']
REG_N = {'Amygdala': 129, 'Anterior_cingulate_cortex_BA24': 147, 'Caudate_basal_ganglia': 194,
         'Cerebellar_Hemisphere': 175, 'Cerebellum': 209, 'Cortex': 205, 'Frontal_Cortex_BA9': 175,
         'Hippocampus': 165, 'Hypothalamus': 170, 'Nucleus_accumbens_basal_ganglia': 202,
         'Putamen_basal_ganglia': 184, 'Spinal_cord_cervical_c-1': 126, 'Substantia_nigra': 116}
R2_GROUP, KB_GROUP, F_MIN = 0.1, 500, 10.0
PALINDROME = {'AT', 'TA', 'CG', 'GC'}
COMP = str.maketrans('ACGT', 'TGCA')
SET_ASIDE = ('no_rs_id', 'palindromic', 'not_in_panel', 'duplicate_panel_variant')
UNITS_DIR = os.path.join(HERE, 'units')
LD_DIR = os.path.join(HERE, 'ld')
for d in (UNITS_DIR, LD_DIR):
    os.makedirs(d, exist_ok=True)
LOG = open(os.path.join(HERE, '01_preprocess.out.txt'), 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    LOG.write(s + '\n')
    LOG.flush()


def plink(args):
    r = subprocess.run([PLINK] + args, cwd=LD_DIR, capture_output=True, text=True)
    if r.returncode != 0:
        tail = [l for l in (r.stdout + '\n' + r.stderr).splitlines() if l.strip() and 'done.' not in l][-6:]
        raise RuntimeError('PLINK failed: %s\n%s' % (args, '\n'.join(tail)))


# ---------------------------------------------------------------- inputs
units = []
for r in csv.DictReader(open(COLOC, encoding='utf-8'), delimiter='\t'):
    if float(r['PP.H4']) > 0.7 and r['symbol'] != 'AC110781.3':
        units.append((r['symbol'], r['gene_id'].split('.')[0], r['tissue'], float(r['PP.H4'])))
assert len(units) == 23 and {u[0] for u in units} == set(GENE_ORDER), (len(units), {u[0] for u in units})
say('units (gene x brain region with PP.H4 > 0.7, 10 protein-coding genes): %d | genes: %d' % (
    len(units), len({u[0] for u in units})))


def unit_key(unit):
    gene, tissue = unit.split('_', 1)
    return GENE_ORDER.index(gene), tissue


RS = {}
for line in open(RS_MAP, encoding='utf-8'):
    v, x = line.rstrip('\n').split('\t')
    RS[v] = x

panel = collections.defaultdict(list)                  # (chr, pos37) -> [(rsid, a1, a2)]
panel_rs = {}                                         # rsid -> (chr, pos37, a1, a2)
for line in open(PANEL + '.bim', encoding='utf-8'):
    c, rs, _cm, pos, a1, a2 = line.split()[:6]
    panel[(c, int(pos))].append((rs, a1, a2))
    panel_rs.setdefault(rs, (c, int(pos), a1, a2))
say('LD panel (1000 Genomes EUR, GRCh37): %d variants' % len(panel_rs))
lo = LiftOver(CHAIN)


def lift(chr_, pos38):
    """GRCh38 position -> (GRCh37 chromosome, position, strand); None if the variant does not map uniquely."""
    out = lo.convert_coordinate('chr' + chr_, int(pos38))
    if not out or len(out) != 1:                       # None = chromosome not in the chain file (alt / random contigs)
        return None
    return out[0][0].replace('chr', ''), int(out[0][1]), out[0][2]


# ---------------------------------------------------------------- steps 1-3, one brain region at a time
rows_all = []
by_tissue = collections.defaultdict(list)
for u in units:
    by_tissue[u[2]].append(u)
for tissue, us in by_tissue.items():
    genes = {u[1]: u[0] for u in us}
    f = os.path.join(GTEX, 'Brain_%s.v8.signif_variant_gene_pairs.txt.gz' % tissue)
    with gzip.open(f, 'rt', errors='replace') as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        ix = {k: hdr.index(k) for k in ('variant_id', 'gene_id', 'tss_distance', 'maf', 'pval_nominal', 'slope',
                                        'slope_se', 'pval_nominal_threshold')}
        for line in fh:
            p = line.rstrip('\n').split('\t')
            g = p[ix['gene_id']].split('.')[0]
            if g not in genes:
                continue
            v = p[ix['variant_id']].split('_')
            sym = genes[g]
            rows_all.append({
                'unit': '%s_%s' % (sym, tissue), 'gene': sym, 'tissue': tissue, 'N_eqtl': REG_N[tissue],
                'variant_id': p[ix['variant_id']], 'chr': v[0].replace('chr', ''), 'pos38': int(v[1]), 'ref': v[2], 'alt': v[3],
                'rsid': RS.get(p[ix['variant_id']], ''),
                'maf_gtex': p[ix['maf']], 'pval': float(p[ix['pval_nominal']]), 'beta': float(p[ix['slope']]),
                'se': float(p[ix['slope_se']]), 'tss_distance': int(p[ix['tss_distance']]),
                'gtex_threshold': float(p[ix['pval_nominal_threshold']]),
            })
assert len({(r['unit'], r['variant_id']) for r in rows_all}) == len(rows_all), 'duplicate variant-gene pairs'
assert all(r['pval'] <= r['gtex_threshold'] for r in rows_all), 'variant above the GTEx threshold'
say('step 1: variant-gene pairs read: %d | every P at or below the GTEx threshold of its gene in that brain region | '
    '|distance to TSS| at most %d bp' % (len(rows_all), max(abs(r['tss_distance']) for r in rows_all)))

for r in rows_all:
    r.update(panel_id='', match='', pos37='', group='', group_size=0, representative=0, clump_index=0, status='',
             note='', in_mdd='', in_ptsd='', F='', eaf_eur='', r2_total='', drop_reason='')
    if not r['rsid']:
        r['status'] = 'no_rs_id'
        continue
    if r['ref'] + r['alt'] in PALINDROME:
        r['status'] = 'palindromic'
        continue
    hit = panel_rs.get(r['rsid'])
    if hit and {hit[2], hit[3]} == {r['ref'], r['alt']}:
        r['panel_id'], r['match'], r['pos37'] = r['rsid'], 'rs_id', hit[1]
        continue
    notes = ['rs_id_in_panel_with_other_alleles'] if hit else []
    lifted = lift(r['chr'], r['pos38'])
    if lifted is None:
        r['status'], r['note'] = 'not_in_panel', ';'.join(notes + ['position_not_lifted'])
        continue
    c37, p37, strand = lifted
    want = {r['ref'].translate(COMP), r['alt'].translate(COMP)} if strand == '-' else {r['ref'], r['alt']}
    cand = [x for x in panel.get((c37, p37), []) if {x[1], x[2]} == want]
    if len(cand) == 1:
        r['panel_id'], r['match'], r['pos37'] = cand[0][0], 'position', p37
        continue
    r['status'] = 'not_in_panel'
    r['note'] = ';'.join(notes + ['no_panel_variant_at_position' if not cand else 'ambiguous'])

say('steps 2-3 over all units: %s' % dict(collections.Counter(
    r['status'] or 'linked_by_' + r['match'] for r in rows_all)))
say('variants not in the panel by allele type: %s | reasons: %s' % (
    dict(collections.Counter('SNP' if len(r['ref']) == len(r['alt']) == 1 else 'indel' for r in rows_all if r['status'] == 'not_in_panel')),
    dict(collections.Counter(r['note'] for r in rows_all if r['status'] == 'not_in_panel'))))

# ---------------------------------------------------------------- step 4: LD grouping per unit
unit_list = sorted({r['unit'] for r in rows_all}, key=unit_key)
for unit in unit_list:
    rows = [r for r in rows_all if r['unit'] == unit]
    seen = {}                                           # two GTEx variants pointing at the same panel variant: keep the lower-P one
    for r in sorted(rows, key=lambda r: r['pval']):
        if r['panel_id']:
            if r['panel_id'] in seen:
                r['status'], r['note'], r['panel_id'] = 'duplicate_panel_variant', 'same panel variant as ' + seen[r['panel_id']], ''
            else:
                seen[r['panel_id']] = r['rsid']
    linked = [r for r in rows if r['panel_id']]
    if not linked:
        continue
    keys = sorted({r['panel_id'] for r in linked})
    with open(os.path.join(LD_DIR, unit + '.keys.txt'), 'w') as fh:
        fh.write('\n'.join(keys) + '\n')
    plink(['--bfile', PANEL, '--extract', unit + '.keys.txt', '--chr', panel_rs[keys[0]][0], '--write-snplist',
           '--r2', 'square', '--allow-no-sex', '--out', unit])
    order_ids = [l.strip() for l in open(os.path.join(LD_DIR, unit + '.snplist')) if l.strip()]
    assert sorted(order_ids) == sorted(keys), 'PLINK variant list differs from the input'
    assert len(order_ids) == len(rows) - sum(1 for r in rows if r['status'] in SET_ASIDE)
    r2 = {}
    with open(os.path.join(LD_DIR, unit + '.ld')) as fh:
        for i, line in enumerate(fh):
            for j, x in enumerate(line.split()):
                if j > i and x != 'NA':
                    r2[(order_ids[i], order_ids[j])] = r2[(order_ids[j], order_ids[i])] = float(x)
    pos = {k: panel_rs[k][1] for k in keys}
    # PLINK --clump with the parameters of the earlier pipeline: recorded for comparison, and used only to break ties
    # between variants that share the smallest P of a group (such variants are in perfect LD and interchangeable)
    with open(os.path.join(LD_DIR, unit + '.clump.tsv'), 'w') as fh:
        fh.write('SNP\tP\n')
        for r in linked:
            fh.write('%s\t%g\n' % (r['panel_id'], r['pval']))
    clumped = os.path.join(LD_DIR, unit + '.clumped')
    if os.path.exists(clumped):
        os.remove(clumped)
    plink(['--bfile', PANEL, '--clump', unit + '.clump.tsv', '--clump-snp-field', 'SNP', '--clump-field', 'P',
           '--clump-p1', '1', '--clump-r2', str(R2_GROUP), '--clump-kb', str(KB_GROUP), '--allow-no-sex', '--out', unit])
    clump_ids = set()
    if os.path.exists(clumped):
        clump_ids = {line.split()[2] for line in open(clumped) if not line.startswith('#') and line.strip()}
    for r in linked:
        r['clump_index'] = int(r['panel_id'] in clump_ids)
    by_p = sorted(linked, key=lambda r: (r['pval'], 0 if r['clump_index'] else 1, int(r['rsid'][2:]), r['rsid']))
    gid = 0
    for rep in by_p:                                    # the grouping rule of the Methods
        if rep['group']:
            continue
        gid += 1
        rep['group'], rep['representative'] = str(gid), 1
        for other in by_p:
            if not other['group'] and r2.get((rep['panel_id'], other['panel_id']), 0.0) >= R2_GROUP \
                    and abs(pos[rep['panel_id']] - pos[other['panel_id']]) <= KB_GROUP * 1000:
                other['group'] = str(gid)
    for r in linked:
        r['group_size'] = sum(1 for x in linked if x['group'] == r['group'])
        r['status'] = 'representative' if r['representative'] else 'in_group'
        if r['representative']:
            r['note'] = (r['note'] + ';' if r['note'] else '') + 'tied_at_smallest_P=%d' % sum(
                1 for x in linked if x['group'] == r['group'] and x['pval'] == r['pval'])
say('step 4: LD grouping finished for %d units' % len(unit_list))

# ---------------------------------------------------------------- steps 5-6: GWAS presence and F
reps = [r for r in rows_all if r['representative']]
wanted = {x for r in reps for x in (r['rsid'], r['panel_id']) if x}
gwas = {'MDD': {}, 'PTSD': {}}
for oc, path in QC.items():
    with gzip.open(path, 'rt', errors='replace') as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        for line in fh:
            p = line.rstrip('\n').split('\t')
            if p[0] in wanted:
                gwas[oc][p[0]] = dict(zip(hdr, p))
for r in reps:
    ids = [x for x in dict.fromkeys([r['rsid'], r['panel_id']]) if x]
    for oc in ('MDD', 'PTSD'):
        hit = [x for x in ids if x in gwas[oc]]
        r['in_' + oc.lower()] = hit[0] if hit else ''
        if len(hit) == 2 and gwas[oc][hit[0]]['beta'] != gwas[oc][hit[1]]['beta']:
            raise AssertionError('two different GWAS rows for %s / %s' % (r['rsid'], r['panel_id']))
    r['F'] = '%.2f' % (r['beta'] ** 2 / r['se'] ** 2)
    if not r['in_mdd'] or not r['in_ptsd']:
        r['drop_reason'] = 'missing_in_' + '_'.join(oc for oc in ('MDD', 'PTSD') if not r['in_' + oc.lower()]) + '_GWAS'
    elif float(r['F']) < F_MIN:
        r['drop_reason'] = 'F_below_10'

# ---------------------------------------------------------------- step 7: allele frequency, R2
cand = [r for r in reps if not r['drop_reason']]
with open(os.path.join(LD_DIR, 'candidates.keys.txt'), 'w') as fh:
    fh.write('\n'.join(sorted({r['panel_id'] for r in cand})) + '\n')
plink(['--bfile', PANEL, '--extract', 'candidates.keys.txt', '--freq', '--allow-no-sex', '--out', 'candidates'])
freq = {}
for line in open(os.path.join(LD_DIR, 'candidates.frq')):
    f = line.split()
    if f[0].isdigit():
        freq[f[1]] = (f[2], f[3], float(f[4]))             # A1, A2, frequency of A1
for r in cand:
    a1, a2, fa1 = freq[r['panel_id']]
    assert {a1, a2} == {r['ref'], r['alt']}
    f = fa1 if a1 == r['alt'] else 1.0 - fa1               # frequency of the effect (alt) allele
    r['eaf_eur'] = '%.4f' % f
    r['r2_total'] = '%.6f' % (2 * f * (1 - f) * r['beta'] ** 2)

# ---------------------------------------------------------------- outputs
FIELDS = ['unit', 'gene', 'tissue', 'N_eqtl', 'variant_id', 'rsid', 'chr', 'pos38', 'pos37', 'ref', 'alt', 'panel_id',
          'match', 'maf_gtex', 'pval', 'beta', 'se', 'tss_distance', 'gtex_threshold', 'status', 'group', 'group_size',
          'representative', 'clump_index', 'in_mdd', 'in_ptsd', 'F', 'eaf_eur', 'r2_total', 'drop_reason', 'note']
for unit in unit_list:
    rows = [r for r in rows_all if r['unit'] == unit]
    rows.sort(key=lambda r: (r['status'] not in ('representative', 'in_group'), int(r['group'] or 10 ** 6), r['pval']))
    with open(os.path.join(UNITS_DIR, unit + '.snps.tsv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
OUT_F = FIELDS + ['outcome', 'gwas_snp', 'a1', 'a2', 'freq_outcome', 'beta_outcome', 'se_outcome', 'p_outcome']
with open(os.path.join(HERE, 'candidates.tsv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=OUT_F, delimiter='\t', lineterminator='\n', extrasaction='ignore')
    w.writeheader()
    for r in sorted(cand, key=lambda r: (unit_key(r['unit']), r['pval'])):
        for oc in ('MDD', 'PTSD'):
            g = gwas[oc][r['in_' + oc.lower()]]
            w.writerow(dict(r, outcome=oc, gwas_snp=r['in_' + oc.lower()], a1=g['a1'], a2=g['a2'], freq_outcome=g['freq'],
                            beta_outcome=g['beta'], se_outcome=g['se'], p_outcome=g['p']))

SUM = ['unit', 'gene', 'tissue', 'N_eqtl', 'n_pairs', 'n_no_rs_id', 'n_palindromic', 'n_after_step2', 'linked_by_rs_id',
       'linked_by_position', 'not_in_panel', 'n_groups', 'group_sizes', 'n_representatives', 'n_plink_clump_index',
       'same_as_plink_clump', 'representatives', 'missing_in_GWAS', 'F_below_10', 'n_candidates', 'candidates']
tot = collections.Counter()
diff_units = []
with open(os.path.join(HERE, 'preprocess_summary.tsv'), 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=SUM, delimiter='\t', lineterminator='\n')
    w.writeheader()
    for unit in unit_list:
        rows = [r for r in rows_all if r['unit'] == unit]
        c = collections.Counter(r['status'] for r in rows)
        m = collections.Counter(r['match'] for r in rows if r['match'])
        reps_u = sorted([r for r in rows if r['representative']], key=lambda r: r['pval'])
        clump = sorted(r['panel_id'] for r in rows if r['clump_index'])
        same = clump == sorted(r['panel_id'] for r in reps_u)
        if not same:
            diff_units.append(unit)
        cands = [r for r in reps_u if not r['drop_reason']]
        groups = sorted({r['group'] for r in rows if r['group']}, key=int)
        rec = {
            'unit': unit, 'gene': rows[0]['gene'], 'tissue': rows[0]['tissue'], 'N_eqtl': rows[0]['N_eqtl'],
            'n_pairs': len(rows), 'n_no_rs_id': c['no_rs_id'], 'n_palindromic': c['palindromic'],
            'n_after_step2': len(rows) - c['no_rs_id'] - c['palindromic'],
            'linked_by_rs_id': m['rs_id'], 'linked_by_position': m['position'],
            'not_in_panel': c['not_in_panel'] + c['duplicate_panel_variant'],
            'n_groups': len(groups), 'group_sizes': ';'.join(str(sum(1 for r in rows if r['group'] == g)) for g in groups),
            'n_representatives': len(reps_u), 'n_plink_clump_index': len(clump), 'same_as_plink_clump': 'yes' if same else 'no',
            'representatives': ';'.join(r['rsid'] for r in reps_u),
            'missing_in_GWAS': ';'.join(r['rsid'] for r in reps_u if 'GWAS' in r['drop_reason']),
            'F_below_10': ';'.join(r['rsid'] for r in reps_u if r['drop_reason'] == 'F_below_10'),
            'n_candidates': len(cands), 'candidates': ';'.join(r['rsid'] for r in cands),
        }
        for k in ('n_pairs', 'n_no_rs_id', 'n_palindromic', 'n_after_step2', 'linked_by_rs_id', 'linked_by_position',
                  'not_in_panel', 'n_groups', 'n_representatives', 'n_candidates'):
            tot[k] += rec[k]
        w.writerow(rec)
say('totals over the 23 units: %s' % dict(tot))
say('units whose representatives differ from PLINK --clump: %s' % (diff_units or 'none'))
say('representatives dropped at steps 5-6: %s' % {r['rsid']: r['drop_reason'] for r in reps if r['drop_reason']})
say('written: preprocess_summary.tsv, candidates.tsv, units/<unit>.snps.tsv (%d units)' % len(unit_list))
LOG.close()
