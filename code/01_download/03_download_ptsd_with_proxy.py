# -*- coding: utf-8 -*-
"""Download the ptsd2024 (PTSD Freeze 3) European-ancestry summary statistics from figshare"""
import json, os, re, subprocess, sys, time

PROXY = 'http://127.0.0.1:7890'
UA = 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)'
API = 'https://api.figshare.com/v2/articles/26349322'
HERE = os.path.dirname(os.path.abspath(__file__))

def run_curl(args, timeout='120'):
    return subprocess.run(['curl', '-s', '-L', '--max-time', timeout, '-A', UA, '-x', PROXY] + args,
                          capture_output=True)

# 1. check the proxy
r = run_curl(['-o', os.devnull, '-w', '%{http_code}', API])
code = (r.stdout or b'').decode(errors='replace').strip()
if code != '200':
    print('proxy not reachable (HTTP %s); make sure Clash is running on port 7890' % code)
    sys.exit(1)
print('[OK] proxy available')

# 2. list the files
r = run_curl([API])
meta = json.loads(r.stdout.decode('utf-8'))
files = meta.get('files', [])
print('ptsd2024 has %d files:' % len(files))
for i, f in enumerate(files):
    print('  [%d] %-55s %8.1f MB' % (i, f['name'], f['size'] / 1e6))

def get_total(url):
    for _ in range(3):
        r = run_curl(['-H', 'Range: bytes=0-0', '-o', os.devnull, '-D', '-'], '60')
        m = re.search(r'[Cc]ontent-[Rr]ange:\s*bytes\s+0-0/(\d+)', r.stdout.decode(errors='replace'))
        if m:
            return int(m.group(1))
    return None

def chunked_download(url, outpath, label):
    total = get_total(url)
    if not total:
        print(label, 'could not get the size, falling back to a whole-file download')
        r = run_curl(['-o', outpath, '-w', '%{http_code}'], '3600')
        print(label, 'done', r.stdout)
        return
    print('%s total size %.1f MB' % (label, total / 1e6))
    chunk = 8 * 1024 * 1024
    start, i, parts = 0, 0, []
    while start < total:
        end = min(start + chunk - 1, total - 1)
        part = outpath + '.p%03d' % i
        ok = False
        for _ in range(10):
            r = run_curl(['-r', '%d-%d' % (start, end), '-o', part, '-w', '%{http_code}'], '600')
            c = (r.stdout or b'').decode().strip()
            if c == '206' and os.path.exists(part) and os.path.getsize(part) == end - start + 1:
                ok = True
                break
            time.sleep(3)
        if not ok:
            print(label, 'chunk failed:', i)
            sys.exit(1)
        parts.append(part)
        start = end + 1
        i += 1
        if i % 5 == 0:
            print('%s progress %d/%d (%d%%)' % (label, start, total, start * 100 // total))
    with open(outpath, 'wb') as fo:
        for p in parts:
            fo.write(open(p, 'rb').read())
    for p in parts:
        os.remove(p)
    print('%s DONE %.1f MB' % (label, os.path.getsize(outpath) / 1e6))

# 3. pick the target files: European ancestry + README
targets = [f for f in files if any(k in f['name'].lower() for k in ('eur', '_ea', 'european'))]
targets += [f for f in files if 'readme' in f['name'].lower() and f not in targets]
if not targets:
    print('!! could not recognise the EUR file name pattern; inspect the list above and download manually')
    sys.exit(1)

for f in targets:
    out = os.path.join(HERE, f['name'])
    print('-> downloading', f['name'])
    chunked_download(f['download_url'], out, '[' + f['name'][:20] + ']')
print('all done')
