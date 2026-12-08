# -*- coding: utf-8 -*-
"""
# Generic chunked GWAS downloader (the version actually used for MDD / AMD / cataract).
# HTTP Range requests in 4 MB chunks with per-chunk retries, to survive slow international
# links where a whole-file download would time out.
# Usage: adapt the JOBS list below, then  python 01_download_mdd_amd_cataract.py
"""
import subprocess, os, sys, re, time

BASE = r'D:/gwas_data'   # set to your GWAS data folder
UA = 'Mozilla/5.0'

JOBS = [
    # (URL, output file name)
    ('https://datashare.ed.ac.uk/bitstreams/4fb97b79-f7fa-42d4-8b5c-7c88f003a550/download',
     'MDD_2019_Howard_PGC_UKB_excl23andMe.txt'),
    ('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST010001-GCST011000/GCST010723/harmonised/32843070-GCST010723-EFO_0001365.h.tsv.gz',
     'AMD_2020_Winkler_earlyAMD_GCST0107323_EUR.h.tsv.gz'),
    ('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018814/harmonised/GCST90018814.h.tsv.gz',
     'Cataract_2021_Sakaue_UKB_EUR_GCST90018814.h.tsv.gz'),
]

def get_total(url):
    """Probe the total size with a Range 0-0 request."""
    for _ in range(5):
        r = subprocess.run(['curl', '-s', '-L', '--max-time', '60', '-A', UA,
                            '-H', 'Range: bytes=0-0', '-o', os.devnull, '-D', '-', url],
                           capture_output=True, text=True)
        m = re.search(r'[Cc]ontent-[Rr]ange:\s*bytes\s+0-0/(\d+)', r.stdout or '')
        if m:
            return int(m.group(1))
    return None

def chunked_download(url, outpath, label, chunk=4*1024*1024):
    total = get_total(url)
    if not total:
        print(label, 'ERROR: could not determine the file size'); sys.exit(1)
    print(f'{label} total size {total/1e6:.1f} MB', flush=True)
    start, i, parts = 0, 0, []
    while start < total:
        end = min(start + chunk - 1, total - 1)
        part = f'{outpath}.p{i:03d}'
        ok = False
        for attempt in range(10):
            r = subprocess.run(['curl', '-s', '-L', '--max-time', '300', '-A', UA,
                                '-r', f'{start}-{end}', '-o', part, '-w', '%{http_code}', url],
                               capture_output=True, text=True)
            if r.stdout.strip() in ('206', '200') and os.path.exists(part) and os.path.getsize(part) == end - start + 1:
                ok = True; break
            time.sleep(2)
        if not ok:
            print(f'{label} chunk {i} failed after 10 retries'); sys.exit(1)
        parts.append(part)
        start = end + 1; i += 1
        if i % 10 == 0:
            print(f'{label} progress {start*100//total}%', flush=True)
    with open(outpath, 'wb') as fo:
        for p in parts:
            fo.write(open(p, 'rb').read())
    for p in parts:
        os.remove(p)
    print(f'{label} DONE {os.path.getsize(outpath)/1e6:.1f} MB', flush=True)

if __name__ == '__main__':
    for url, name in JOBS:
        out = os.path.join(BASE, name)
        if os.path.exists(out):
            print('already exists, skipping:', name)
            continue
        chunked_download(url, out, f'[{name[:20]}]')
