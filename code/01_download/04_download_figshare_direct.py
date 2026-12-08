# -*- coding: utf-8 -*-
"""通过代理分块下载 ptsd2024 的两个EUR文件 + README"""
import os, re, subprocess, sys, time

PROXY = 'http://127.0.0.1:7890'
UA = 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)'
HERE = r'F:\研究生相关数据和资料\朱老师\香榧假种皮精油20261112\gwas'
FILES = [
    ('https://ndownloader.figshare.com/files/52065146', 'PTSD_2024_Freeze3_EUR_casecontrol.vcf.gz', 152400000),
    ('https://ndownloader.figshare.com/files/47850151', 'PTSD_2024_Freeze3_EUR_pcs.vcf.gz', 254036468),
    ('https://ndownloader.figshare.com/files/52065149', 'ptsd2024_sumstats_readme.pdf', None),
]

def run(args, timeout='600'):
    return subprocess.run(['curl', '-s', '-L', '--max-time', timeout, '-A', UA, '-x', PROXY] + args,
                          capture_output=True, text=True)

def get_total(url):
    for _ in range(5):
        r = run(['-H', 'Range: bytes=0-0', '-o', os.devnull, '-D', '-'], '60')
        m = re.search(r'[Cc]ontent-[Rr]ange:\s*bytes\s+0-0/(\d+)', r.stdout or '')
        if m:
            return int(m.group(1))
    return None

for url, name, expected in FILES:
    out = os.path.join(HERE, name)
    total = get_total(url)
    if not total:
        print('[%s] 无法获取大小，跳过分块，直接整下' % name[:30])
        r = run(['-o', out], '1800')
        print('  done', r.stdout)
        continue
    chunk = 8 * 1024 * 1024
    start, i, parts = 0, 0, []
    while start < total:
        end = min(start + chunk - 1, total - 1)
        part = out + '.p%03d' % i
        ok = False
        for _ in range(10):
            r = run(['-r', '%d-%d' % (start, end), '-o', part, '-w', '%{http_code}'])
            if (r.stdout or '').strip() == '206' and os.path.exists(part) and os.path.getsize(part) == end - start + 1:
                ok = True
                break
            time.sleep(2)
        if not ok:
            print('[%s] 分块%d失败' % (name[:30], i))
            sys.exit(1)
        parts.append(part)
        start = end + 1
        i += 1
        if i % 4 == 0:
            print('[%s] %d%% (%d/%d)' % (name[:30], start*100//total, start, total))
    with open(out, 'wb') as fo:
        for p in parts:
            fo.write(open(p, 'rb').read())
    for p in parts:
        os.remove(p)
    print('[%s] DONE %.1f MB' % (name[:30], os.path.getsize(out)/1e6))
print('ALL DONE')
