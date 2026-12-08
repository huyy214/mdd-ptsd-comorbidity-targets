# 08_eqtl_mr, script 05: Excel workbook "gene summary + full detail + sensitivity notes" for the
# 8 genes that are significant toward both disorders. Ported from _mr_excel.py (2026-11-21).
# Origin and changes: see README.md. Output: results/08_eqtl_mr/eqtl_MR_summary.xlsx.
# Build the final eQTL-MR Excel: gene summary + full detail + sensitivity notes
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
GENES8 = ["LRFN5", "SLC12A5", "TMEM106B", "BAG5", "TRAF3", "CNTF", "CD40", "B3GALTL"]
METHODS = ["Inverse variance weighted", "MR Egger", "Weighted median", "Weighted mode", "Simple mode"]
M_SHORT = {"Inverse variance weighted": "IVW", "MR Egger": "Egger",
           "Weighted median": "WM", "Weighted mode": "WMode", "Simple mode": "Simple"}

# ---- load ---- (eqtl_mr_methods.tsv and eqtl_mr_full_results.tsv: script 03; exposure_all.tsv: script 01)
meth = defaultdict(list)
for r in csv.DictReader(open(os.path.join(OUT, "eqtl_mr_methods.tsv"), encoding="utf-8"), delimiter="\t"):
    if r["symbol"] in GENES8:
        meth[(r["pair"], r["outcome"])].append(r)
full = [r for r in csv.DictReader(open(os.path.join(OUT, "eqtl_mr_full_results.tsv"), encoding="utf-8"), delimiter="\t") if r["symbol"] in GENES8]
pairN = {}
for r in csv.DictReader(open(os.path.join(OUT, "exposure_all.tsv"), encoding="utf-8"), delimiter="\t"):
    pairN.setdefault(r["pair"], r["N"])

def f(x, nd=4):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return "NA"
    if v == 0:
        return "0"
    return f"{v:.{nd}g}"

def fp(x):
    try:
        return f"{float(x):.2e}"
    except (TypeError, ValueError):
        return "NA"

def get_method(mrows, name):
    for r in mrows:
        if r["method"] == name:
            return r
    if name == "Inverse variance weighted":  # single-SNP: Wald ratio IS the IVW estimate
        for r in mrows:
            if r["method"] == "Wald ratio":
                return r
    return None

# ---- choose representative pair per gene (max nSNP, then min IVW p) ----
gene_rows = defaultdict(list)
for r in full:
    gene_rows[r["symbol"]].append(r)
rep = {}
for g, rs in gene_rows.items():
    rs = [r for r in rs if r["nSNP"] not in ("0", "")]
    if not rs:
        rep[g] = None
        continue
    best = min(rs, key=lambda r: (int(r["nSNP"]), -1) and (-int(r["nSNP"]), float(r["IVW_p"] or 9)))
    rep[g] = best

# ---- build workbook ----
wb = Workbook()
ws = wb.active
ws.title = "基因汇总"
hdr = ["基因", "方向", "代表脑区", "nSNP", "暴露样本N"]
for oc in ("MDD", "PTSD"):
    for m in METHODS:
        hdr += [f"{oc}_{M_SHORT[m]}_b", f"{oc}_{M_SHORT[m]}_p"]
hdr += ["Egger截距_p", "Q_IVW_p", "Q_Egger_p", "Steiger方向", "Steiger_p", "LOO_min_p", "全部脑区汇总(MDD_p/PTSD_p)"]
ws.append(hdr)
hfill = PatternFill("solid", fgColor="DDEBF7")
for c in ws[1]:
    c.font = Font(bold=True, size=10)
    c.fill = hfill
    c.alignment = Alignment(wrap_text=True)

order = ["LRFN5", "SLC12A5", "TMEM106B", "BAG5", "TRAF3", "CD40", "CNTF", "B3GALTL"]
for g in order:
    best = rep[g]
    if not best:
        continue
    pair = best["pair"]
    N = pairN.get(pair, "")
    mdd_rows = meth[(pair, "MDD")]
    ptsd_rows = meth[(pair, "PTSD")]
    row = [g, "", best["region"], best["nSNP"], N]
    for oc, mrows in (("MDD", mdd_rows), ("PTSD", ptsd_rows)):
        for m in METHODS:
            r = get_method(mrows, m)
            if r:
                row += [f(float(r["b"])) if r["b"] else "NA", fp(r["pval"])]
            else:
                row += ["—", "—"]
    # direction from IVW b on MDD (fallback PTSD)
    ivw_b = None
    for oc, mrows in (("MDD", mdd_rows), ("PTSD", ptsd_rows)):
        r = get_method(mrows, "Inverse variance weighted")
        if r and r["b"]:
            ivw_b = float(r["b"])
            break
    row[1] = ("risk(+)" if ivw_b and ivw_b > 0 else "protective(-)") if ivw_b is not None else ""
    # sensitivities from full results (best pair's two outcome rows)
    sens = [x for x in full if x["pair"] == pair]
    row += [fp(sens[0]["Egger_int_p"]) if sens else "NA",
            fp(sens[0]["Q_ivw_p"]) if sens else "NA",
            fp(sens[0]["Q_egger_p"]) if sens else "NA",
            sens[0]["steiger_dir"] if sens else "NA",
            fp(sens[0]["steiger_p"]) if sens else "NA",
            fp(sens[0]["LOO_min_p"]) if sens else "NA"]
    # region summary: significance marks per region and outcome (* = IVW P < 0.05, ns otherwise)
    mk = lambda p: "*" if float(p) < 0.05 else "ns"
    by_reg = defaultdict(dict)
    for r in gene_rows[g]:
        by_reg[r["region"]][r["outcome"]] = r
    parts = []
    for reg, ocr in by_reg.items():
        s = reg.replace("_basal_ganglia", "").replace("_cervical_c-1", "")
        seg = []
        for oc in ("MDD", "PTSD"):
            x = ocr.get(oc)
            if x and x["IVW_p"] not in ("", "NA"):
                seg.append(f'{oc} {fp(x["IVW_p"])}{mk(x["IVW_p"])}')
        parts.append(s + "(" + "; ".join(seg) + ")")
    row += [" | ".join(parts)]
    ws.append(row)

# ---- sheet 2: full detail ----
ws2 = wb.create_sheet("全部区域明细")
hdr2 = ["基因", "脑区", "结局", "nSNP", "IVW_b", "IVW_p", "WM_p", "Egger_p", "Egger截距_p",
        "Q_IVW_p", "Q_Egger_p", "Steiger方向", "Steiger_p", "LOO_min_b", "LOO_max_b", "LOO_min_p"]
ws2.append(hdr2)
for c in ws2[1]:
    c.font = Font(bold=True, size=10); c.fill = hfill
for r in sorted(full, key=lambda x: (order.index(x["symbol"]) if x["symbol"] in order else 9, x["region"], x["outcome"])):
    ws2.append([r["symbol"], r["region"], r["outcome"], r["nSNP"], f(r["IVW_b"]), fp(r["IVW_p"]),
                fp(r["WM_p"]), fp(r["Egger_p"]), fp(r["Egger_int_p"]), fp(r["Q_ivw_p"]),
                fp(r["Q_egger_p"]), r["steiger_dir"], fp(r["steiger_p"]),
                f(r["LOO_min_b"]), f(r["LOO_max_b"]), fp(r["LOO_min_p"])])

# ---- sheet 3: sensitivity notes ----
ws3 = wb.create_sheet("敏感性说明")
notes = [
    ["项目", "含义", "本结果中 ns 的意义 / 是否符合预期"],
    ["Cochran Q 异质性 (Q_IVW_p / Q_Egger_p)", "检验各工具变量的因果估计是否彼此一致。P>0.05(ns)=无法拒绝“所有工具估计同一个效应”，IVW 固定效应假设成立，结果可信。", "ns 是“好消息”=完全符合预期：多数组合 Q ns，说明脑区 cis-eQTL 工具间无互相冲突。显著异质的三处(DRD2 已剔除；SLC12A5 海马 MDD P=3.7e-5，该区本身不显著未纳入保留证据)均未落在最终保留的显著结果上。"],
    ["Egger 截距 (Egger_int_p)", "MR-Egger 回归的截距=方向性水平多效性的平均度量。P>0.05(ns)=无水平多效性证据。", "LRFN5 四个组合截距全部 ns=无多效性信号，符合预期。CD40/SLC12A5 因工具数<3，TwoSampleMR 拒绝运行截距检验(表中“NA”=不可执行，非未通过)，其多效性防线由前置 coloc(PP.H4>0.7，同一因果变异)承担。"],
    ["五方法", "IVW(主分析，假设无多效性)；MR-Egger(校正方向性多效性，功效低)；加权中位数(容忍≤50%无效工具)；加权众数/简单众数(多数有效工具假设)。", "凡工具数≥3 的组合(LRFN5 全部 4 组合)五法方向完全一致，WM 亦显著——稳健性符合预期。"],
    ["MR-Steiger 方向检验", "比较工具对暴露 vs 对结局的解释方差：若暴露侧更大，则因果方向为“表达→疾病”。", "48/48 组方向均为 TRUE(表达→疾病)，与设计假设一致；P 值仅在 DRD2/LRFN5 等 n 较大的组合达到统计显著，单工具组合仅有方向判定(无 P)。"],
    ["留一法 LOO (LOO_min_p)", "逐一剔除单个工具后重估：若估计与 P 值保持稳定，则无单点驱动。", "LRFN5 剔除任一点后最小 P 仍为 1.7e-14 量级=极稳定，符合预期。"],
    ["工具数<3 的说明", "TwoSampleMR 对 <3 个工具不运行 Egger/加权中位数/众数；<2 个不运行 Q。单 SNP 组合仅能报 Wald 单点+Steiger 方向。", "表中“NA/—”=方法不可执行(结构限制)，非结果未通过。单工具组合(TMEM106B/BAG5/TRAF3/CNTF/B3GLCT/部分区域)的证据替代=①coloc H4>0.7 前置多效性防线 ②Steiger 方向 TRUE ③同一基因在 MDD 与 PTSD 双结局同向显著(独立复制)。"],
    ["备注", "B3GALTL 现用符号为 B3GLCT。暴露侧 eQTL 与第二次共定位为同一 GTEx v8 脑区数据；结局侧为 MDD(Howard 2019)/PTSD(PGC Freeze3)。AC110781.3(lncRNA)、DRD2(MDD 侧不显著且异质)、MED19(仅 PTSD 显著)已按用户口径剔除。", ""],
]
for n in notes:
    ws3.append(n)
ws3.column_dimensions["A"].width = 26
ws3.column_dimensions["B"].width = 66
ws3.column_dimensions["C"].width = 80
for c in ws3[1]:
    c.font = Font(bold=True, size=10); c.fill = hfill
for r in ws3.iter_rows(min_row=2):
    r[0].font = Font(bold=True)
    for c in r:
        c.alignment = Alignment(wrap_text=True, vertical="top")

ws.column_dimensions["A"].width = 11
for col in range(2, len(hdr) + 1):
    ws.column_dimensions[chr(64 + col) if col <= 26 else "A"].width = 11
ws.freeze_panes = "B2"

OUT_FILE = os.path.join(OUT, "eqtl_MR_summary.xlsx")   # original name: eqtl_MR_ + Chinese "summary"
wb.save(OUT_FILE)
print("saved:", OUT_FILE)
