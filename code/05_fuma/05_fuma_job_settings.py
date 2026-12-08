# NEW in the repository: no original counterpart.
#
# Reads the job settings that FUMA stored in params.config of the two result archives and
# writes them to a JSON file, so that the settings of the jobs behind the paper are on
# record (Methods 2.4 and 2.5; see README.md for the comparison). It also runs the
# consistency checks of step 05_fuma:
#   - the two jobs define the same 30 genomic risk loci, lead SNPs and independent
#     significant SNPs (only the gene mapping differs between the jobs);
#   - every input SNV lies in one of the loci;
#   - chromosome distribution of the 1,985 input SNVs (Table S3, panel B).
#
# The archives are downloaded files: run this script with "python -I".
#
# Input : SCRATCH/job<id>/params.config, GenomicRiskLoci.txt, leadSNPs.txt, IndSigSNPs.txt,
#         snps.txt, genes.txt   (both jobs)
#         SCRATCH/FUMA_input_placo_MDDxPTSD.txt   (from 02_make_fuma_input2.py)
# Output: OUT/fuma_job_params.json, OUT/fuma_summary.json
#
# Run from this folder:  <python> -I 05_fuma_job_settings.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import configparser
import csv
import json
from collections import Counter

JOBS = {'locus_job': P('fuma_locus_job'), 'mapping_job': P('fuma_mapping_job')}


def job_dir(job):
    return os.path.join(SCRATCH, 'job' + job)


def read_tsv(path):
    with open(path, encoding='utf-8', newline='') as fh:
        rows = list(csv.reader(fh, delimiter='\t'))
    return rows[0], rows[1:]


def read_params(job):
    cp = configparser.RawConfigParser(delimiters=('=',), strict=False, interpolation=None)
    cp.optionxform = str   # keep the key case of params.config
    with open(os.path.join(job_dir(job), 'params.config'), encoding='utf-8') as fh:
        cp.read_file(fh)
    return {s: dict(cp.items(s)) for s in cp.sections()}


params = {name: read_params(job) for name, job in JOBS.items()}
for name, job in JOBS.items():
    params[name]['_job_id'] = job
    params[name]['_title'] = params[name].get('jobinfo', {}).get('title', '')
with open(os.path.join(OUT, 'fuma_job_params.json'), 'w', encoding='utf-8', newline='\n') as fo:
    json.dump(params, fo, indent=1, ensure_ascii=False)
    fo.write('\n')

summary = {'jobs': {name: {'id': job, 'params': params[name]} for name, job in JOBS.items()}}

# ---- loci, lead SNPs, independent significant SNPs -------------------------------
files = {}
for name, job in JOBS.items():
    d = job_dir(job)
    files[name] = {}
    for fn in ('GenomicRiskLoci.txt', 'leadSNPs.txt', 'IndSigSNPs.txt', 'ld.txt', 'snps.txt',
               'annov.txt', 'annot.txt', 'genes.txt', 'eqtl.txt', 'ci.txt'):
        with open(os.path.join(d, fn), 'rb') as fh:
            files[name][fn] = fh.read()
identical = sorted(fn for fn in files['locus_job'] if files['locus_job'][fn] == files['mapping_job'][fn])
different = sorted(fn for fn in files['locus_job'] if files['locus_job'][fn] != files['mapping_job'][fn])
summary['files_identical_between_jobs'] = identical
summary['files_different_between_jobs'] = different

hl, loci = read_tsv(os.path.join(job_dir(JOBS['locus_job']), 'GenomicRiskLoci.txt'))
hlead, leads = read_tsv(os.path.join(job_dir(JOBS['locus_job']), 'leadSNPs.txt'))
hind, indsig = read_tsv(os.path.join(job_dir(JOBS['locus_job']), 'IndSigSNPs.txt'))
hs, snps = read_tsv(os.path.join(job_dir(JOBS['locus_job']), 'snps.txt'))
locus_summary = {
    'n_loci': len(loci),
    'n_lead_snps': len(leads),
    'n_lead_snps_sum_over_loci': sum(int(r[hl.index('nLeadSNPs')]) for r in loci),
    'n_independent_significant_snps': len(indsig),
    'n_independent_significant_snps_sum_over_loci': sum(int(r[hl.index('nIndSigSNPs')]) for r in loci),
    'n_candidate_snps': len(snps),
    'n_gwas_tagged_candidate_snps': sum(1 for r in snps if r[hs.index('gwasP')] != 'NA'),
    'n_reference_panel_only_snps': sum(1 for r in snps if r[hs.index('gwasP')] == 'NA'),
    'sum_nGWASSNPs': sum(int(r[hl.index('nGWASSNPs')]) for r in loci),
    'chromosomes_of_loci': sorted({r[hl.index('chr')] for r in loci}, key=int),
    'loci_with_more_than_one_lead_snp': [r[hl.index('GenomicLocus')] for r in loci if int(r[hl.index('nLeadSNPs')]) > 1],
}
summary['loci'] = locus_summary

# ---- genes by type per job ---------------------------------------------------------
hg, g_locus = read_tsv(os.path.join(job_dir(JOBS['locus_job']), 'genes.txt'))
_, g_map = read_tsv(os.path.join(job_dir(JOBS['mapping_job']), 'genes.txt'))
iT = hg.index('type')
summary['genes'] = {
    JOBS['locus_job']: {'n': len(g_locus), 'by_type': dict(Counter(r[iT] for r in g_locus).most_common()),
                        'genetype_param': params['locus_job']['params'].get('genetype')},
    JOBS['mapping_job']: {'n': len(g_map), 'by_type': dict(Counter(r[iT] for r in g_map).most_common()),
                          'genetype_param': params['mapping_job']['params'].get('genetype')},
}
protein_coding_in_locus_job = {r[hg.index('symbol')] for r in g_locus}
protein_coding_in_mapping_job = {r[hg.index('symbol')] for r in g_map if r[iT] == 'protein_coding'}
summary['genes'][JOBS['mapping_job']]['protein_coding_set_equals_locus_job_gene_set'] = (
    protein_coding_in_locus_job == protein_coding_in_mapping_job)

# ---- mapping options per job ---------------------------------------------------------
for name in JOBS:
    p = params[name]
    eq = p['eqtlMap'].get('eqtlMaptss', 'NA')
    tissues = [] if eq == 'NA' else eq.split(':')
    by_source = Counter(t.split('/')[0] for t in tissues)
    ci = p['ciMap'].get('ciMapBuiltin', 'NA')
    road = p['ciMap'].get('ciMapRoadmap', 'NA')
    anno = p['ciMap'].get('ciMapAnnoDs', 'NA')
    summary['jobs'][name]['eqtl_datasets'] = len(tissues)
    summary['jobs'][name]['eqtl_datasets_by_source'] = dict(by_source.most_common())
    summary['jobs'][name]['eqtl_datasets_in_gtex_v8_brain'] = sum(1 for t in tissues if t.startswith('GTEx_v8/Brain_'))
    summary['jobs'][name]['chromatin_interaction_datasets'] = 0 if ci == 'NA' else len(ci.split(':'))
    summary['jobs'][name]['roadmap_epigenomes'] = 0 if road == 'NA' else len(road.split(':'))
    summary['jobs'][name]['chromatin_annotation_datasets'] = 0 if anno == 'NA' else len(anno.split(':'))

# ---- input SNVs --------------------------------------------------------------------
inp_path = os.path.join(SCRATCH, 'FUMA_input_placo_MDDxPTSD.txt')
with open(inp_path, encoding='utf-8', newline='') as fh:
    rin = list(csv.reader(fh, delimiter='\t'))[1:]
in_ids = {r[2]: r for r in rin}
tagged = {r[hs.index('rsID')]: r for r in snps if r[hs.index('gwasP')] != 'NA'}
chroms = Counter(r[0] for r in rin)
lead_p_same = all(r[hl.index('p')] == in_ids[r[hl.index('rsID')]][3] for r in loci if r[hl.index('rsID')] in in_ids)
summary['input'] = {
    'file': os.path.basename(inp_path),
    'n_snvs': len(rin),
    'n_chromosomes': len(chroms),
    'snvs_per_chromosome': dict(sorted(chroms.items(), key=lambda kv: int(kv[0]))),
    'all_input_snvs_are_gwas_tagged_candidate_snps': set(in_ids) == set(tagged),
    'lead_snp_p_identical_in_fuma_table_and_input': lead_p_same,
    'all_lead_snps_in_input': all(r[hl.index('rsID')] in in_ids for r in loci),
}

with open(os.path.join(OUT, 'fuma_summary.json'), 'w', encoding='utf-8', newline='\n') as fo:
    json.dump(summary, fo, indent=1, ensure_ascii=False)
    fo.write('\n')

print('=== FUMA job settings (params.config) ===')
for name in JOBS:
    p = params[name]
    print('[%s] job %s | %s | created %s' % (name, JOBS[name], params[name]['_title'], p['jobinfo']['created_at']))
    print('   FUMA %s, MAGMA %s, ANNOVAR %s, GWAScatalog %s, Ensembl %s' % (
        p['version']['FUMA'], p['version']['MAGMA'], p['version']['ANNOVAR'], p['version']['GWAScatalog'], p['params']['ensembl']))
    print('   genome build: %s | input columns %s' % (
        'GRCh38' if p['inputfiles']['snp2genegrch38'] == '1' else 'GRCh37 (hg19)',
        '/'.join(p['inputfiles'][k] for k in ('chrcol', 'poscol', 'rsIDcol', 'pcol'))))
    print('   leadP %s, gwasP %s, r2 %s, r2_2 %s, mergeDist %s kb, LD reference %s %s, MAF %s, refSNPs %s, exMHC %s' % (
        p['params']['leadP'], p['params']['gwasP'], p['params']['r2'], p['params']['r2_2'], p['params']['mergeDist'],
        p['params']['refpanel'], p['params']['pop'], p['params']['MAF'], p['params']['refSNPs'], p['params']['exMHC']))
    print('   gene types: %s | posMap window %s kb | eQTL data sets %d (GTEx v8 brain: %d) | CI data sets %d | Roadmap %d | annotation data sets %d' % (
        p['params']['genetype'], p['posMap']['posMapWindowSize'], summary['jobs'][name]['eqtl_datasets'],
        summary['jobs'][name]['eqtl_datasets_in_gtex_v8_brain'], summary['jobs'][name]['chromatin_interaction_datasets'],
        summary['jobs'][name]['roadmap_epigenomes'], summary['jobs'][name]['chromatin_annotation_datasets']))
    print('   genes: %d %s' % (summary['genes'][JOBS[name]]['n'], summary['genes'][JOBS[name]]['by_type']))
print('\n=== checks ===')
print('identical files between the two jobs:', identical)
print('different files between the two jobs:', different)
for k, v in locus_summary.items():
    print('  %s: %s' % (k, v))
for k, v in summary['input'].items():
    print('  input.%s: %s' % (k, v))
print('written:', os.path.join(OUT, 'fuma_job_params.json'), 'and fuma_summary.json')
