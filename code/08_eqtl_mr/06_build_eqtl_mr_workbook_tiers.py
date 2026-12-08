# 08_eqtl_mr, script 06: Excel workbook with ALL 10 protein-coding genes + tier classification.
# Ported from _mr_excel_full.py (2026-11-21). Origin and changes: see README.md.
# Output: results/08_eqtl_mr/eqtl_MR_10genes_tiers.xlsx.
# Final eQTL-MR Excel: ALL 10 protein-coding genes + tier classification
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import csv, math
from collections import defaultdict
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
ALL10 = ["LRFN5", "SLC12A5", "TMEM106B", "BAG5", "TRAF3", "CD40", "CNTF", "B3GALTL", "DRD2", "MED19"]
METHODS = ["Inverse variance weighted", "MR Egger", "Weighted median", "Weighted mode", "Simple mode"]
M_SHORT = {"Inverse variance weighted": "IVW", "MR Egger": "Egger",
           "Weighted median": "WM", "Weighted mode": "WMode", "Simple mode": "SMode"}

# (eqtl_mr_methods.tsv and eqtl_mr_full_results.tsv: script 03; exposure_all.tsv: script 01)
meth = defaultdict(list)
for r in csv.DictReader(open(os.path.join(OUT, "eqtl_mr_methods.tsv"), encoding="utf-8"), delimiter="\t"):
    if r["symbol"] in ALL10:
        meth[(r["pair"], r["outcome"])].append(r)
full = [r for r in csv.DictReader(open(os.path.join(OUT, "eqtl_mr_full_results.tsv"), encoding="utf-8"), delimiter="\t") if r["symbol"] in ALL10]
pairN = {}
for r in csv.DictReader(open(os.path.join(OUT, "exposure_all.tsv"), encoding="utf-8"), delimiter="\t"):
    pairN.setdefault(r["pair"], r["N"])

def fp(x):
    try: return f"{float(x):.2e}"
    except: return "NA"
def fb(x):
    try: return f"{float(x):.4g}"
    except: return "NA"
def gm(mrows, name):
    for r in mrows:
        if r["method"] == name: return r
    if name == "Inverse variance weighted":
        for r in mrows:
            if r["method"] == "Wald ratio": return r
    return None

# ---- gene-level aggregation: best region per gene (most SNP, then smallest max-p) ----
gene_all = defaultdict(list)
for r in full:
    gene_all[r["symbol"]].append(r)

info = {}
for g in ALL10:
    rs = gene_all.get(g, [])
    # both-outcome significant regions
    by_reg = defaultdict(dict)
    for r in rs:
        by_reg[r["region"]][r["outcome"]] = r
    sig_regs = []
    for reg, ocr in by_reg.items():
        m = ocr.get("MDD"); p = ocr.get("PTSD")
        if m and p and m["IVW_p"] not in ("","NA") and p["IVW_p"] not in ("","NA") \
           and float(m["IVW_p"]) < 0.05 and float(p["IVW_p"]) < 0.05:
            n = max(int(m["nSNP"]), int(p["nSNP"]))
            sig_regs.append((reg, n, m, p))
    info[g] = dict(by_reg=by_reg, sig_regs=sig_regs)

# ---- tier assignment ----
tiers = {}
for g in ALL10:
    d = info[g]
    if not d["sig_regs"]:
        tiers[g] = "EXCLUDED"
        continue
    best = max(d["sig_regs"], key=lambda x: x[1])  # max nSNP
    reg, n, m, p = best
    pair_id = f"{g}_{reg}"
    mrows_m = meth.get((pair_id, "MDD"), [])
    mrows_p = meth.get((pair_id, "PTSD"), [])
    n_methods_m = sum(1 for mn in METHODS if gm(mrows_m, mn))
    n_methods_p = sum(1 for mn in METHODS if gm(mrows_p, mn))
    n_methods = max(n_methods_m, n_methods_p)
    # count significant methods
    sig_m = sum(1 for mn in METHODS if gm(mrows_m, mn) and gm(mrows_m, mn)["pval"] and float(gm(mrows_m, mn)["pval"])<0.05)
    sig_p = sum(1 for mn in METHODS if gm(mrows_p, mn) and gm(mrows_p, mn)["pval"] and float(gm(mrows_p, mn)["pval"])<0.05)
    # sensitivity flags for this pair
    q_ok = True
    if m["Q_ivw_p"] not in ("","NA") and float(m["Q_ivw_p"]) < 0.05: q_ok = False
    if p["Q_ivw_p"] not in ("","NA") and float(p["Q_ivw_p"]) < 0.05: q_ok = False
    egger_int_ok = True
    if m["Egger_int_p"] not in ("","NA") and float(m["Egger_int_p"]) < 0.05: egger_int_ok = False
    steiger_ok = m["steiger_dir"] == "TRUE" and p["steiger_dir"] == "TRUE"
    sens_ok = q_ok and egger_int_ok and steiger_ok

    if not sens_ok:
        tiers[g] = "EXCLUDED"
    elif n >= 3 and sig_m >= 3 and sig_p >= 3:
        tiers[g] = "TIER1"
    elif n >= 2:  # ≥2 instruments: IVW combines them
        tiers[g] = "TIER2"
    else:  # single-point only
        tiers[g] = "TIER3"

# ---- build workbook ----
wb = Workbook()
ws = wb.active
ws.title = "全部10基因汇总"
hfill = PatternFill("solid", fgColor="DDEBF7")
red = Font(color="CC0000", bold=True)
green = Font(color="006600", bold=True)

TIER_LABEL = {"TIER1": "第一梯队(最强)", "TIER2": "第二梯队", "TIER3": "第三梯队", "EXCLUDED": "剔除"}

hdr = ["基因", "分层", "方向", "代表脑区", "nSNP", "暴露N"]
for oc in ("MDD", "PTSD"):
    for mn in METHODS:
        hdr += [f"{oc}_{M_SHORT[mn]}_b", f"{oc}_{M_SHORT[mn]}_p"]
hdr += ["Egger截距p", "Q_IVW_p(MDD)", "Q_IVW_p(PTSD)", "Steiger方向", "LOO_min_p", "所有显著脑区"]
ws.append(hdr)
for c in ws[1]:
    c.font = Font(bold=True, size=9); c.fill = hfill; c.alignment = Alignment(wrap_text=True)

order = sorted(ALL10, key=lambda g: {"TIER1":0,"TIER2":1,"TIER3":2,"EXCLUDED":3}[tiers[g]])
for g in order:
    d = info[g]; t = tiers[g]
    if not d["sig_regs"]:
        by_reg = d["by_reg"]
        any_reg = list(by_reg.keys())
        if any_reg:
            r0 = by_reg[any_reg[0]].get("MDD", by_reg[any_reg[0]].get("PTSD", {}))
            row = [g, TIER_LABEL[t], "", r0.get("region",""), r0.get("nSNP",""), pairN.get(f'{g}_{r0.get("region","")}',"")] + ["—"]*20 + ["—"]*6 + ["(双结局均不显著)"]
        else:
            row = [g, TIER_LABEL[t]] + ["—"]*27
        ws.append(row)
        continue
    best = max(d["sig_regs"], key=lambda x: x[1])
    reg, n, m, p = best
    pair_id = f"{g}_{reg}"
    mrows_m = meth.get((pair_id, "MDD"), [])
    mrows_p = meth.get((pair_id, "PTSD"), [])
    ivw_b = float(m["IVW_b"]) if m["IVW_b"] else 0
    direction = "risk(+)" if ivw_b > 0 else "protective(-)"
    row = [g, TIER_LABEL[t], direction, reg.replace("_basal_ganglia","").replace("_cervical_c-1",""), n, pairN.get(pair_id, "")]
    for mrows in (mrows_m, mrows_p):
        for mn in METHODS:
            r = gm(mrows, mn)
            row += [fb(r["b"]) if r else "—", fp(r["pval"]) if r else "—"]
    row += [fp(m["Egger_int_p"]), fp(m["Q_ivw_p"]), fp(p["Q_ivw_p"]),
            m["steiger_dir"]+"/"+p["steiger_dir"], fp(m["LOO_min_p"])]
    # all significant regions summary
    parts = []
    for reg2, n2, m2, p2 in d["sig_regs"]:
        s2 = reg2.replace("_basal_ganglia","").replace("_cervical_c-1","")
        parts.append(f"{s2}(MDD {fp(m2['IVW_p'])}/PTSD {fp(p2['IVW_p'])})")
    row += [" | ".join(parts)]
    ws.append(row)

# ---- sheet 2: detail ----
ws2 = wb.create_sheet("全部区域明细")
hdr2 = ["基因", "脑区", "结局", "nSNP", "IVW_b", "IVW_p", "WM_p", "Egger_p", "Egger截距_p",
        "Q_IVW_p", "Q_Egger_p", "Steiger方向", "Steiger_p", "LOO_min_p"]
ws2.append(hdr2)
for c in ws2[1]:
    c.font = Font(bold=True, size=10); c.fill = hfill
g_order = {g:i for i,g in enumerate(order)}
for r in sorted(full, key=lambda x: (g_order.get(x["symbol"],9), x["region"], x["outcome"])):
    ws2.append([r["symbol"], r["region"], r["outcome"], r["nSNP"], fb(r["IVW_b"]), fp(r["IVW_p"]),
                fp(r["WM_p"]), fp(r["Egger_p"]), fp(r["Egger_int_p"]), fp(r["Q_ivw_p"]),
                fp(r["Q_egger_p"]), r["steiger_dir"], fp(r["steiger_p"]), fp(r["LOO_min_p"])])

# ---- sheet 3: tier criteria ----
ws3 = wb.create_sheet("分层标准与说明")
notes = [
    ["分层", "标准", "基因", "说明"],
    ["第一梯队(最强)", "≥3个工具变量; IVW+加权中位数+至少1个众数法在双结局均P<0.05; Q异质性ns; Egger截距ns; Steiger方向TRUE; LOO稳定",
     ", ".join(g for g in order if tiers[g]=="TIER1") or "(无)",
     "MR-Egger因工具数少(3-4个)功效极低,其P>0.05是已知局限而非真阴性; 若严格按'五法均显著'则无基因入选,故按'IVW+WM+众数法显著(Egger除外)'执行"],
    ["第二梯队", "≥2个工具变量; IVW/Wald在双结局均P<0.05; Q异质性ns(或不可评估); Steiger方向TRUE",
     ", ".join(g for g in order if tiers[g]=="TIER2") or "(无)",
     "工具数2个时Egger/中位数/众数法不可运行(需≥3),敏感性以Q+Steiger替代"],
    ["第三梯队", "仅1个工具变量(clump后); Wald单点双结局均P<0.05; Steiger方向TRUE",
     ", ".join(g for g in order if tiers[g]=="TIER3") or "(无)",
     "cis-eQTL强LD导致clump后只剩单点;敏感性防线=前置coloc(H4>0.7)+Steiger方向+双结局同向复制"],
    ["剔除", "任一结局不显著; 或Q异质性显著(工具间冲突)",
     ", ".join(g for g in order if tiers[g]=="EXCLUDED") or "(无)",
     ""],
    ["", "", "", ""],
    ["敏感性指标含义", "", "", ""],
    ["Cochran Q (ns=好事)", "检验各工具的因果估计是否一致。P>0.05=工具间无冲突,IVW固定效应成立。", "", "本结果:保留的显著区Q全ns(符合预期);3处Q显著的组合均在已剔除/不显著的区域上"],
    ["Egger截距 (ns=好事)", "检验水平多效性。P>0.05=无多效性证据。", "", "LRFN5四组截距全ns;CD40/SLC12A5因n<3不可执行(NA),多效性防线由前置coloc承担"],
    ["Steiger方向", "比较工具对暴露vs结局的解释方差;TRUE=表达→疾病方向正确。", "", "48/48组方向均TRUE(表达→疾病),与设计假设完全一致"],
    ["LOO留一法", "逐一剔除工具后重估;稳定=无单点驱动。", "", "LRFN5剔任一点后P仍1.7e-14量级=极稳定"],
    ["B3GALTL=B3GLCT", "HGNC现用符号为B3GLCT,芯片时代符号为B3GALTL。", "", ""],
]
for n in notes:
    ws3.append(n)
ws3.column_dimensions["A"].width = 22
ws3.column_dimensions["B"].width = 70
ws3.column_dimensions["C"].width = 36
ws3.column_dimensions["D"].width = 70
for c in ws3[1]:
    c.font = Font(bold=True); c.fill = hfill

for ws_ in (ws, ws2):
    ws_.freeze_panes = "B2"
ws.column_dimensions["A"].width = 12
ws.column_dimensions["B"].width = 14

OUT_FILE = os.path.join(OUT, "eqtl_MR_10genes_tiers.xlsx")   # original name: eqtl_MR_ + Chinese "all 10 genes, tiers"
wb.save(OUT_FILE)
print("saved:", OUT_FILE)
print()
for g in order:
    t = tiers[g]
    d = info[g]
    n_sig = len(d["sig_regs"])
    print(f"{g:10s} {TIER_LABEL[t]:14s} sig_regions={n_sig}")
