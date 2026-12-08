# -*- coding: utf-8 -*-
# Package the "supplementary data file" workbook referenced by Tables S7/S9/S11.
import os, sys
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")

G = r"D:/gwas/gene_attribution"   # set to the folder holding the step 1/2 result tables
OUT = "supplementary_data_workbook.xlsx"   # written to the current working directory

def load(p, **kw):
    return pd.read_csv(p, sep="\t", **kw)

sheets = []
# ---- 1) 971-gene three-path mapping detail (FUMA job 787148, all gene types)
genes = load(os.path.join(G, "fuma_jobs", "job787148", "genes.txt"))
sheets.append(("S7_971基因映射明细", genes,
               "FUMA 三路映射全部基因（位置/eQTL/染色质互作，全部基因类型）；对应表 S7 第 1 行。"))

# ---- 3) 490 gene x brain-region eQTL colocalization verdicts
adj = load(os.path.join(G, "gene_attribution", "step2_eqtl_coloc_results.tsv"))
sheets.append(("S7_490判决明细", adj,
               "115 个基因 × GTEx v8 13 脑区的 eQTL 共定位结果（PP.H3/PP.H4）；对应表 S7 第 5–7 行与表 S8。"))

# ---- 7-12) six community full annotation tables
ANN = os.path.join(G, "gene_attribution", "string_network", "community_annotation")
for cid in range(1, 7):
    a = load(os.path.join(ANN, f"comm{cid}_annotation_full.tsv"))
    sheets.append((f"S11_社群{cid}全注释", a,
                   f"社群 {cid} 全部 GO/KEGG 词条（含重叠基因与 p/BH 校正 p）；对应表 S11 与图 S{'%d' % (2 + cid)}。"))

# ---- README sheet first
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

wb = openpyxl.Workbook()
ws0 = wb.active
ws0.title = "说明"
ws0["A1"] = "补充材料随稿数据文件"
ws0["A1"].font = Font(bold=True, size=13)
ws0.append([])
ws0.append(["工作表", "内容", "对应位置"])
rows = [("S7_971基因映射明细", "FUMA 三路映射全部基因（971，全部基因类型）", "表 S7"),
        ("S7_490判决明细", "115 基因×13 脑区 eQTL 共定位", "表 S7、S8"),
        ("S11_社群1–6全注释", "六社群 GO/KEGG 全词条", "表 S11、图 S3–S8")]
for r in rows:
    ws0.append(list(r))
ws0.column_dimensions["A"].width = 28
ws0.column_dimensions["B"].width = 52
ws0.column_dimensions["C"].width = 18
for c in ws0[3]:
    c.font = Font(bold=True)

# data sheets
for name, df, desc in sheets:
    ws = wb.create_sheet(title=name[:31])
    # header
    ws.append(list(df.columns))
    for c in ws[1]:
        c.font = Font(bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="305496")
        c.alignment = Alignment(vertical="center")
    # rows
    for _, row in df.iterrows():
        vals = []
        for v in row:
            if isinstance(v, float):
                vals.append(round(v, 6) if v == v else "")
            else:
                vals.append("" if v is None else str(v))
        ws.append(vals)
    # column widths (cap 60)
    for j in range(1, len(df.columns) + 1):
        mx = min(60, max(8, min(40, df.iloc[:, j - 1].astype(str).str.len().max() or 8)))
        ws.column_dimensions[get_column_letter(j)].width = mx
    ws.freeze_panes = "A2"
    # note row
    ws.cell(row=ws.max_row + 2, column=1, value=desc).font = Font(italic=True, color="7F7F7F")

wb.save(OUT)
print("saved:", OUT)
print("sheets:", wb.sheetnames)
print("rows per data sheet:", {df: len(d) for df, d, _ in sheets})
