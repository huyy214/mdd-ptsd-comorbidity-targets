# Ported from C:/gpa_run/make_loci_tsv.py (2026-11-13). One input change: the original read
# a table copied from the FUMA result web page (fuma_loci_full.json, a browser scrape that
# is not part of the project archive); this version reads the same table, GenomicRiskLoci.txt,
# from the downloaded result archive of the FUMA job. Both were checked to hold identical
# values, and the output is identical to the original fuma_loci.tsv.
#
# FUMA genomic risk loci -> locus table used as COLOC input (step 06_coloc_loci).
#
# Input : SCRATCH/job<fuma_locus_job>/GenomicRiskLoci.txt   (downloaded file: run with -I)
# Output: OUT/fuma_loci.tsv  (chr, start, end, lead_rsid, lead_p; GRCh37)
#
# Run from this folder:  <python> -I 03_make_loci_tsv.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import csv

loci_file = os.path.join(SCRATCH, 'job' + P('fuma_locus_job'), 'GenomicRiskLoci.txt')
with open(loci_file, encoding='utf-8', newline='') as fh:
    rows = list(csv.reader(fh, delimiter='\t'))
heads, data = rows[0], rows[1:]
i_chr = heads.index('chr'); i_s = heads.index('start'); i_e = heads.index('end')
i_rs = heads.index('rsID'); i_p = heads.index('p')   # called 'P-value' on the FUMA web page

with open(os.path.join(OUT, 'fuma_loci.tsv'), 'w', encoding='utf-8', newline='\n') as fo:
    fo.write('chr\tstart\tend\tlead_rsid\tlead_p\n')
    for r in data:
        fo.write(f'{r[i_chr]}\t{r[i_s]}\t{r[i_e]}\t{r[i_rs]}\t{r[i_p]}\n')
print('loci:', len(data))
