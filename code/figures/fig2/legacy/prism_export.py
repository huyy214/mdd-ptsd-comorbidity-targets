# =====================================================================
# SUPERSEDED helper: the LDSC figure data as a Prism workbook for manual plotting (five-panel layout).
# Ported from: C:/gpa_run/_prism_export.py (version of 2026-11-24)
#
# Inputs : data/figures/fig2/ldsc_binned_scatter.tsv
#        : data/figures/fig2/ldsc_log_estimates.tsv
# Outputs: results/figures/fig2/legacy/LDSC_figdata_Prism.xlsx
# Config : none
# Changes: paths and the output file name (ASCII). The workbook was not used for the final figure.
# Run from the folder legacy/:  D:/ana/python.exe -B prism_export.py
# =====================================================================

import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

# ---- port block: paths only (everything below 'end of port block' is the original code) ----
OUT = os.path.join(REPO, "results", "figures", STEP, "legacy")
FIGOUT = OUT                                             # panels and tables of this figure
os.makedirs(FIGOUT, exist_ok=True)
DATA = os.path.join(REPO, "data", "figures", STEP)        # committed figure source tables
SCRATCH = os.path.join(P("scratch"), "figures", STEP)     # large intermediates
os.makedirs(SCRATCH, exist_ok=True)
# ---- end of port block ----

# Export LDSC figure data as a Prism-friendly multi-sheet workbook.
import pandas as pd

SRC = DATA  # (original: C:/gpa_run/ldsc_fig)
OUT = os.path.join(FIGOUT, "LDSC_figdata_Prism.xlsx")  # ASCII file name (original: LDSC_<Chinese name>_Prism.xlsx)

d   = pd.read_csv(f"{SRC}/ldsc_binned_scatter.tsv", sep="\t")
est = pd.read_csv(f"{SRC}/ldsc_log_estimates.tsv", sep="\t")

disp = {"MDD": "MDD", "PTSD": "PTSD", "AMD": "AMD", "CATARACT": "Cataract"}
want = [("A", "MDD", "PTSD"), ("B", "MDD", "AMD"), ("C", "MDD", "CATARACT"),
        ("D", "PTSD", "AMD"), ("E", "PTSD", "CATARACT")]

def pdisp(p):
    if p == 0: return "P < 1e-300"
    return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"

# ---- annotation summary (numbers to type as text in Prism) ----
rows = []
for i, (tag, a, b) in enumerate(want):
    e = est[(est.p1 == a) & (est.p2 == b)].iloc[0]
    rows.append(dict(面板=tag, 性状对=f"{disp[a]} × {disp[b]}",
                     rg=e.rg, SE=e.se, P=pdisp(e.p),
                     平均χ2_性状1=e.mean_chi2_p1, 平均χ2_性状2=e.mean_chi2_p2,
                     nSNP_bin数=int(((d.p1 == a) & (d.p2 == b)).sum())))
summary = pd.DataFrame(rows)

# ---- univariate QC summary per trait (one run per trait) ----
uni_rows = {
    "MDD":      est[(est.p1 == "MDD") & (est.p2 == "PTSD")].iloc[0],
    "PTSD":     est[(est.p1 == "MDD") & (est.p2 == "PTSD")].iloc[0],
    "AMD":      est[(est.p1 == "MDD") & (est.p2 == "AMD")].iloc[0],
    "Cataract": est[(est.p1 == "MDD") & (est.p2 == "CATARACT")].iloc[0],
}
uni = []
for t, e in uni_rows.items():
    p2 = t in ("PTSD", "AMD", "Cataract")
    uni.append(dict(性状=t,
                    平均χ2=e.mean_chi2_p2 if p2 else e.mean_chi2_p1,
                    λGC=e.lambda_gc_p2 if p2 else e.lambda_gc_p1,
                    LDSC截距=e.h2_int_p2 if p2 else e.h2_int_p1,
                    截距SE=e.h2_int_p2_se if p2 else e.h2_int_p1_se))
univar = pd.DataFrame(uni)

notes = pd.DataFrame({"说明": [
    "LDSC 五面板图数据（GraphPad Prism 用）",
    "",
    "【画图】每个面板一张 XY 表：X 列 = LD score，Y 列 = Mean z1·z2。",
    "各面板独立建表（New → XY table），把对应工作表的 X/Y 两列整列复制粘贴进去；",
    "散点样式建议：灰色实心小圆点；拟合线：Analyze → Regression → Simple linear regression",
    "（不加权即可，与正式估计的差异可忽略）；参考线 y=0 可用 Draw 菜单加虚线。",
    "",
    "【标注】每个面板左上角用 Draw → Text 输入『标注汇总』工作表里的 rg/SE/P 值——",
    "这些数字来自官方 LDSC 日志（不是 Prism 回归的斜率），论文以它们为准。",
    "",
    "【口径】100 个等样本量 bin（按 LD 分位数均分 SNP，每 bin 约 1 万个 SNP）；",
    "Y = 每 bin 的 mean(z1·z2)，已做等位基因对齐与 chi^2<80 截断；",
    "六对整体 mean(z1·z2) 与日志 Mean z1*z2 全部核对吻合（残差<=0.005）。",
    "等样本量分箱下简单线性回归（不加权）即可得到清晰趋势线（MDDxPTSD R^2=0.98）。",
    "",
    "『单变量汇总』= 四性状的质控数字（论文 Table 1 / 正文句用）。",
    "『备查_全部bin明细』= 含 SNP 数权重、单变量 chi^2 列及 AMD×Cataract 备用对。",
]})

with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
    notes.to_excel(xw, sheet_name="说明", index=False)
    summary.to_excel(xw, sheet_name="标注汇总", index=False)
    for tag, a, b in want:
        s = d[(d.p1 == a) & (d.p2 == b)][["ldscore", "mean_z1z2"]].reset_index(drop=True)
        s.columns = ["LD score (X)", "Mean z1·z2 (Y)"]
        s.round(6).to_excel(xw, sheet_name=f"{tag}_{disp[a]}x{disp[b]}", index=False)
    univar.round(4).to_excel(xw, sheet_name="单变量汇总", index=False)
    d.round(6).to_excel(xw, sheet_name="备查_全部bin明细", index=False)

# tidy column widths
import openpyxl
wb = openpyxl.load_workbook(OUT)
for ws in wb.worksheets:
    for col in ws.columns:
        w = max(len(str(c.value)) for c in col if c.value is not None)
        ws.column_dimensions[col[0].column_letter].width = min(max(w + 3, 10), 60)
    ws.freeze_panes = "A2"
wb.save(OUT)

print("written:", OUT)
print(summary.to_string(index=False))
print()
print(univar.to_string(index=False))
for tag, a, b in want:
    n = int(((d.p1 == a) & (d.p2 == b)).sum())
    print(f"sheet {tag}_{disp[a]}x{disp[b]}: {n} bins")
