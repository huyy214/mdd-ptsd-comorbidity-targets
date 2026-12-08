import subprocess, os, sys, re

base = r'D:/gwas_data'   # set to your GWAS data folder
ua = 'Mozilla/5.0'

def get_total(url):
    for _ in range(5):
        r = subprocess.run(['curl', '-s', '-L', '--max-time', '60', '-A', ua,
                            '-H', 'Range: bytes=0-0', '-o', os.devnull, '-D', '-', url],
                           capture_output=True, text=True)
        m = re.search(r'[Cc]ontent-[Rr]ange:\s*bytes\s+0-0/(\d+)', r.stdout)
        if m:
            return int(m.group(1))
    return None

def chunked_download(url, outpath, total=None, chunk=4*1024*1024, label=''):
    if total is None:
        total = get_total(url)
    if not total:
        print(label, 'ERROR: cannot determine size'); sys.exit(1)
    print(label, 'total bytes:', total, flush=True)
    start = 0; i = 0; parts = []
    while start < total:
        end = min(start + chunk - 1, total - 1)
        part = outpath + f'.p{i:03d}'
        ok = False
        for attempt in range(10):
            r = subprocess.run(['curl', '-s', '-L', '--max-time', '300', '-A', ua,
                                '-r', f'{start}-{end}', '-o', part, '-w', '%{http_code}', url],
                               capture_output=True, text=True)
            if r.stdout.strip() in ('206', '200') and os.path.exists(part) and os.path.getsize(part) == end - start + 1:
                ok = True; break
        if not ok:
            print(label, f'FAILED chunk {i}', flush=True); sys.exit(1)
        parts.append(part)
        start = end + 1; i += 1
        if i % 10 == 0:
            print(label, f'progress: {start}/{total} ({start*100//total}%)', flush=True)
    with open(outpath, 'wb') as fo:
        for p in parts:
            fo.write(open(p, 'rb').read())
    for p in parts:
        os.remove(p)
    print(label, 'DONE size:', os.path.getsize(outpath), flush=True)

chunked_download(
    'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018814/harmonised/GCST90018814.h.tsv.gz',
    os.path.join(base, 'Cataract_2021_Sakaue_UKB_EUR_GCST90018814.h.tsv.gz'),
    label='[Cataract]')
