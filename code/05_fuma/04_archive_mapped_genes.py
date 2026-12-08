# Ported from <project_dir>/gwas/_archive_final.py (2026-11-14). One input change: the
# original read the "Mapped genes" table copied from the FUMA result web page
# (fuma_mapped_genes_FINAL.json, a browser scrape that is not part of the project archive);
# this version reads the same table, genes.txt, from the downloaded result archive of FUMA
# job 787148. Both were checked to hold the same 971 genes with identical values (only the
# row order differs). Column names of the web table are kept.
#
# Gene mapping of the 30 loci: three routes (positional, eQTL, chromatin interaction),
# all gene types -> the 971 candidate genes of Table S7 (first row).
#
# Input : SCRATCH/job<fuma_mapping_job>/genes.txt   (downloaded file: run with -I)
# Output: OUT/mapped_genes_FINAL_alltissue_allpaths.tsv  (main table, 971 genes)
#         OUT/mapped_genes_FINAL_annotated.tsv            (with the mapping routes per gene)
#
# Run from this folder:  <python> -I 04_archive_mapped_genes.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import csv
from collections import Counter

sys.stdout.reconfigure(encoding='utf-8', errors='replace')   # the original prints Chinese text

# column names of genes.txt -> names of the web table the original script read
ALIAS = {'ensg': 'Gene', 'symbol': 'Symbol', 'GenomicLocus': 'Genomic Locus'}
ORDER = ['Gene', 'Symbol', 'HUGO', 'entrezID', 'chr', 'start', 'end', 'strand', 'type', 'pLI', 'ncRVIS',
         'posMapSNPs', 'posMapMaxCADD', 'eqtlMapSNPs', 'eqtlMapminP', 'eqtlMapminQ', 'eqtlMapts',
         'eqtlDirection', 'ciMap', 'ciMapts', 'minGwasP', 'Genomic Locus', 'IndSigSNPs']

genes_file = os.path.join(SCRATCH, 'job' + P('fuma_mapping_job'), 'genes.txt')
with open(genes_file, encoding='utf-8', newline='') as fh:
    raw = list(csv.reader(fh, delimiter='\t'))
heads = [ALIAS.get(h, h) for h in raw[0]]
rows = [[x.replace('\t', ' ') for x in r] for r in raw[1:]]
if sorted(heads) != sorted(ORDER):
    sys.exit('ERROR: unexpected columns in genes.txt: %s' % heads)
idx = [heads.index(c) for c in ORDER]
rows = [[r[i] for i in idx] for r in rows]
heads = list(ORDER)


def pathway(r):
    tags = []
    if r[heads.index('posMapSNPs')] not in ('0', '', 'NA'):
        tags.append('positional')
    if r[heads.index('eqtlMapSNPs')] not in ('0', '', 'NA'):
        tags.append('eQTL')
    if 'yes' in r[heads.index('ciMap')].lower():
        tags.append('chromatin')
    return '+'.join(tags) if tags else 'none'


# main table
out_main = os.path.join(OUT, 'mapped_genes_FINAL_alltissue_allpaths.tsv')
with open(out_main, 'w', encoding='utf-8', newline='\n') as fo:
    fo.write('\t'.join(heads) + '\n')
    for r in rows:
        fo.write('\t'.join(r) + '\n')

# annotated table
out_ann = os.path.join(OUT, 'mapped_genes_FINAL_annotated.tsv')
with open(out_ann, 'w', encoding='utf-8', newline='\n') as fo:
    fo.write('\t'.join(heads + ['mapping_routes', 'n_routes']) + '\n')
    for r in rows:
        p = pathway(r)
        fo.write('\t'.join(r) + f'\t{p}\t{len(p.split("+")) if p != "none" else 0}\n')

iT = heads.index('type')
print(f'total genes={len(rows)}')
print('types:', dict(Counter(r[iT] for r in rows).most_common(6)))
print('mapping-route distribution:')
for k, v in Counter(pathway(r) for r in rows).most_common():
    print(f'  {k}: {v}')
print('protein-coding genes:', sum(1 for r in rows if r[iT] == 'protein_coding'))
print('saved:', out_main)
print('saved:', out_ann)
