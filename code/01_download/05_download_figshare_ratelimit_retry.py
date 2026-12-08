# -*- coding: utf-8 -*-
"""Poll figshare at low frequency until the rate limit clears, then download the two EUR files"""
import json, os, re, subprocess, sys, time

PROXY = 'http://127.0.0.1:7890'
UA = 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)'
HERE = r'D:/gwas_data'   # set to your GWAS data folder
PROBE_URL = 'https://ndownloader.figshare.com/files/52065149'   # README (smallest file)
FILES = [
    ('https://ndownloader.figshare.com/files/52065149', 'ptsd2024_sumstats_readme.pdf'),
    ('https://ndownloader.figshare.com/files/52065146', 'PTSD_2024_Freeze3_EUR_casecontrol.vcf.gz'),
    ('https://ndownloader.figshare.com/files/47850151', 'PTSD_2024_Freeze3_EUR_pcs.vcf.gz'),
]

def run(args, timeout='600'):
    return subprocess.run(['curl', '-s', '-L', '--max-time', timeout, '-A', UA, '-x', PROXY] + args,
                          capture_output=True, text=True)

def probe():
    r = run(['-H', 'Range: bytes=0-0', '-o', os.devnull, '-D', '-'], '45')
    head = r.stdout or ''
    ok = ('206' in head or '302' in head) and '403' not in head
    return ok

# 1) poll until the rate limit clears: at most 90 minutes, every 90 seconds
print('waiting for the figshare rate limit to clear...', flush=True)
recovered = False
for i in range(60):
    if probe():
        recovered = True
        print(f'probe {i+1}: recovered', flush=True)
        break
    time.sleep(90)
if not recovered:
    print('still limited after 90 minutes. Options: 1) download in a browser 2) switch the proxy node and retry', flush=True)
    sys.exit(1)

def get_total(url):
    for _ in range(4):
        r = run(['-H', 'Range: bytes=0-0', '-o', os.devnull, '-D', '-'], '45')
        m = re.search(r'[Cc]ontent-[Rr]ange:\s*bytes\s+0-0/(\d+)', r.stdout or '')
        if m:
            return int(m.group(1))
        time.sleep(5)
    return None

def chunked(url, outpath, label):
    total = get_total(url)
    if not total:
        print(label, 'get_total failed, exiting (re-run later to resume)'); sys.exit(1)
        print('%s total size %.1f MB' % (label, total/1e6), flush=True)
    chunk = 8*1024*1024
    start, i, parts = 0, 0, []
    while start < total:
        end = min(start+chunk-1, total-1)
        part = outpath + '.p%03d' % i
        ok = False
        for _ in range(6):
            r = run(['-r', '%d-%d' % (start, end), '-o', part, '-w', '%{http_code}'])
            if (r.stdout or '').strip() == '206' and os.path.exists(part) and os.path.getsize(part) == end-start+1:
                ok = True; break
            if '403' in (r.stdout or ''):
                print(label, 'rate-limited again, cooling down 300 s...', flush=True)
                time.sleep(300)
                continue
            time.sleep(5)
        if not ok:
            print(label, 'chunk %d failed' % i); sys.exit(1)
        parts.append(part); start = end+1; i += 1
        if i % 4 == 0:
            print('%s %d%%' % (label, start*100//total), flush=True)
        time.sleep(1)  # throttled
    with open(outpath, 'wb') as fo:
        for p in parts: fo.write(open(p, 'rb').read())
    for p in parts: os.remove(p)
    print('%s DONE %.1f MB' % (label, os.path.getsize(outpath)/1e6), flush=True)

for url, name in FILES:
    out = os.path.join(HERE, name)
    if os.path.exists(out) and os.path.getsize(out) > 1000:
        print('already exists, skipping', name); continue
    chunked(url, out, '[' + name[:28] + ']')
print('ALL DONE', flush=True)
