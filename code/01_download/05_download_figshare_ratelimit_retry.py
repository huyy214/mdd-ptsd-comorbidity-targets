# -*- coding: utf-8 -*-
"""低频探测figshare恢复 + 恢复后自动下载PTSD两个EUR文件和README（串行、块间1秒，避免再触发限流）"""
import json, os, re, subprocess, sys, time

PROXY = 'http://127.0.0.1:7890'
UA = 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)'
HERE = r'F:\研究生相关数据和资料\朱老师\香榧假种皮精油20261112\gwas'
PROBE_URL = 'https://ndownloader.figshare.com/files/52065149'   # README(最小文件)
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

# 1) 轮询等待恢复：最多90分钟，每90秒一次
print('等待figshare解除限流...', flush=True)
recovered = False
for i in range(60):
    if probe():
        recovered = True
        print(f'第{i+1}次探测：已恢复', flush=True)
        break
    time.sleep(90)
if not recovered:
    print('90分钟仍未恢复。建议：1)浏览器直接下载 2)更换Clash节点后重跑本脚本', flush=True)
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
        print(label, 'get_total失败，退出（稍后重跑续传）'); sys.exit(1)
    print('%s 总大小 %.1f MB' % (label, total/1e6), flush=True)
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
                print(label, '又被限流，冷却300秒...', flush=True)
                time.sleep(300)
                continue
            time.sleep(5)
        if not ok:
            print(label, '分块%d失败' % i); sys.exit(1)
        parts.append(part); start = end+1; i += 1
        if i % 4 == 0:
            print('%s %d%%' % (label, start*100//total), flush=True)
        time.sleep(1)  # 限速
    with open(outpath, 'wb') as fo:
        for p in parts: fo.write(open(p, 'rb').read())
    for p in parts: os.remove(p)
    print('%s DONE %.1f MB' % (label, os.path.getsize(outpath)/1e6), flush=True)

for url, name in FILES:
    out = os.path.join(HERE, name)
    if os.path.exists(out) and os.path.getsize(out) > 1000:
        print('已存在，跳过', name); continue
    chunked(url, out, '[' + name[:28] + ']')
print('ALL DONE', flush=True)
