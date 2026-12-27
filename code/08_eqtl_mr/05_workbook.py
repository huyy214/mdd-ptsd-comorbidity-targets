# -*- coding: utf-8 -*-
"""
MR redo, step 5 (2026-12-18): one Excel workbook with everything of the redo, one sheet per question, so that
each "gene x brain region" unit can be followed from its eQTLs to its MR estimates.
Usage: "D:/ana/python.exe" 05_workbook.py <output xlsx>
"""
import glob
import os
import sys

import pandas as pd

import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP


def in_path(key):
    """Value of an extra-config key; relative paths resolve against the repository root; '' stays ''."""
    v = CFG.get(key, '')
    if not v:
        return ''
    return v if os.path.isabs(v) else os.path.normpath(os.path.join(REPO, v))

sys.stdout.reconfigure(encoding='utf-8', errors='replace')
HERE = OUT                                   # results/08_eqtl_mr
OUT = sys.argv[1]                            # output workbook path


def rd(name):
    return pd.read_csv(os.path.join(HERE, name), sep='\t', dtype=str, keep_default_na=False)


_power_path = os.path.join(HERE, 'mr_power.tsv')
powr = rd('mr_power.tsv') if os.path.exists(_power_path) else None   # power (S11) dropped from the data of record 2026-12-26
summ, scr, res, comp, chk = rd('preprocess_summary.tsv'), rd('screening.tsv'), rd('mr_results.tsv'), rd(
    'comparison_with_previous.tsv'), rd('check_main.tsv')
ins = rd('instruments_final.tsv')
ins = ins[ins['outcome'] == 'MDD'].copy()
ins_k = ins[ins['decision'] == 'kept'].copy()                # the 22 instrument x unit records that enter the MR
ass, prox = rd('gwascat_associations.tsv'), rd('proxies.tsv')
units = sorted(summ['unit'], key=lambda u: (['CD40', 'SLC12A5', 'DRD2', 'TRAF3', 'LRFN5', 'TMEM106B', 'BAG5', 'B3GALTL', 'CNTF', 'MED19'].index(u.split('_')[0]), u))
GENE_CN = {'B3GALTL': 'B3GLCT'}                                 # B3GALTL is the former symbol of B3GLCT
REGION_CN = {'Amygdala': '杏仁核', 'Anterior_cingulate_cortex_BA24': '前扣带皮层（BA24）', 'Caudate_basal_ganglia': '尾状核',
             'Cerebellar_Hemisphere': '小脑半球', 'Cerebellum': '小脑', 'Cortex': '皮层', 'Frontal_Cortex_BA9': '额叶皮层（BA9）',
             'Hippocampus': '海马', 'Hypothalamus': '下丘脑', 'Putamen_basal_ganglia': '壳核',
             'Spinal_cord_cervical_c-1': '脊髓（颈 1）'}
gene_cn = lambda u: GENE_CN.get(u.split('_')[0], u.split('_')[0])          # noqa: E731
region_cn = lambda u: REGION_CN[u.split('_', 1)[1]]                        # noqa: E731


# ---------------------------------------------------------------- 1 overview of the 23 units
rows = []
for u in units:
    s = summ[summ.unit == u].iloc[0]
    sc = scr[scr.unit == u]
    kept = ins_k[ins_k.unit == u].sort_values('pval', key=lambda x: x.astype(float))
    exc = sc[sc.decision == 'excluded']
    r = res[res.unit == u]
    row = {
        '基因': gene_cn(u), '脑区': region_cn(u), '单位': u,
        'eQTL 样本量': int(s.N_eqtl),
        '显著 cis-eQTL 数': int(s.n_pairs),
        '回文变异（剔除）': int(s.n_palindromic),
        '进入连锁不平衡分组的 SNP 数': int(s.linked_by_rs_id) + int(s.linked_by_position),
        '不在参照面板、无法评价连锁不平衡的变异': int(s.not_in_panel),
        '连锁不平衡组数': int(s.n_groups),
        '各组 SNP 数': s.group_sizes,
        '代表 SNP': s.representatives,
        'GWAS 中缺失（剔除）': s.missing_in_GWAS,
        'F 小于 10（剔除）': s.F_below_10,
        '风险因素筛查剔除的 SNP': ';'.join(exc['instrument']) if len(exc) else '',
        '工具变量数': len(kept),
        '工具变量': ';'.join(kept['rsid']) if len(kept) else '无',
    }
    if len(r):
        m, t = r[r.outcome == 'MDD'].iloc[0], r[r.outcome == 'PTSD'].iloc[0]
        row.update({
            'MDD 的 OR': float(m.OR), 'MDD 的 OR 下限': float(m.OR_lci), 'MDD 的 OR 上限': float(m.OR_uci), 'MDD 的 P': float(m.p),
            'MDD 的校正 P': float(m.adj_p),
            'PTSD 的 OR': float(t.OR), 'PTSD 的 OR 下限': float(t.OR_lci), 'PTSD 的 OR 上限': float(t.OR_uci), 'PTSD 的 P': float(t.p),
            'PTSD 的校正 P': float(t.adj_p),
            '两病校正 P 均小于 0.05': '是' if float(m.adj_p) < 0.05 and float(t.adj_p) < 0.05 else '否',
            '状态': '已分析（2 个检验）',
        })
    else:
        row.update({'状态': '未分析：前处理后没有工具变量'})
    rows.append(row)
s1 = pd.DataFrame(rows)

# ---------------------------------------------------------------- 2 instruments
s2 = pd.DataFrame([{
    '基因': gene_cn(r.unit), '脑区': region_cn(r.unit), '单位': r.unit, '工具变量': r.rsid,
    '连锁不平衡组': int(r.group), '该组 SNP 数': int(r.group_size),
    '与它 P 值并列最小的 SNP 数': int(r.note.split('tied_at_smallest_P=')[1]) if 'tied_at_smallest_P=' in r.note else '',
    'eQTL 的 P': float(r.pval), 'eQTL 效应值 β': float(r.beta), 'eQTL 标准误': float(r.se), 'F': float(r.F),
    '效应等位基因频率（欧洲人群）': float(r.eaf_eur), '解释的表达方差 R²': float(r.r2_total),
    '效应等位基因': r.alt, '另一等位基因': r.ref, '距转录起始位点的距离（bp）': int(r.tss_distance),
    'PLINK --clump 是否也选为索引': '是' if r.clump_index == '1' else '否',
} for r in ins_k.sort_values(['unit', 'pval'], key=lambda x: x if x.name == 'unit' else x.astype(float)).itertuples()])

# ---------------------------------------------------------------- 3 representatives that did not become instruments
rows3 = [{
    '基因': gene_cn(r.unit), '脑区': region_cn(r.unit), '单位': r.unit, '被剔除的 SNP': r.instrument, '剔除步骤': '风险因素筛查',
    '原因（性状；风险因素类别；关联来自工具变量本身还是代理变异及 r²；P；GWAS Catalog 登录号）': r.risk_factor_hits.replace('; ', '；'),
    '该变异本身的其他全基因组显著关联性状': r.other_GWS_traits_self.replace('; ', '；'),
} for r in scr[scr.decision == 'excluded'].itertuples()]
for u in units:
    d = pd.read_csv(os.path.join(HERE, 'units', u + '.snps.tsv'), sep='\t', dtype=str, keep_default_na=False)
    for r in d[(d.representative == '1') & d.drop_reason.str.startswith('missing')].itertuples():
        rows3.append({
            '基因': gene_cn(u), '脑区': region_cn(u), '单位': u, '被剔除的 SNP': r.rsid, '剔除步骤': '检查 GWAS 中是否存在',
            '原因（性状；风险因素类别；关联来自工具变量本身还是代理变异及 r²；P；GWAS Catalog 登录号）': 'PTSD GWAS 汇总数据中不存在',
            '该变异本身的其他全基因组显著关联性状': '',
        })
order3 = {u: i for i, u in enumerate(units)}
s3 = pd.DataFrame(sorted(rows3, key=lambda x: (order3[x['单位']], x['被剔除的 SNP'])))

# ---------------------------------------------------------------- 4 main analysis
s4 = pd.DataFrame([{
    '基因': gene_cn(r.unit), '脑区': region_cn(r.unit), '单位': r.unit, '疾病': r.outcome, '工具变量数': int(r.n_instruments),
    '工具变量': r.instruments, '方法': 'Wald 比值法' if int(r.n_instruments) == 1 else '逆方差加权法（乘性随机效应）',
    'OR': float(r.OR), 'OR 下限': float(r.OR_lci), 'OR 上限': float(r.OR_uci), 'P': float(r.p), '校正 P（24 个检验）': float(r.adj_p),
} for r in res.sort_values(['unit', 'outcome']).itertuples()])


def f(x):
    return float(x) if x not in ('', 'NA') else None


# ---------------------------------------------------------------- 5 sensitivity
s5 = pd.DataFrame([{
    '基因': gene_cn(r.unit), '脑区': region_cn(r.unit), '单位': r.unit, '疾病': r.outcome, '工具变量数': int(r.n_instruments),
    'Steiger 检验方向是否正确': '是' if r.steiger_dir == 'TRUE' else '否', 'Steiger 检验 P': f(r.steiger_p),
    '工具变量合计解释的表达方差 R²': f(r.R2_exposure), '工具变量合计解释的疾病方差 R²': f(r.R2_outcome),
    'Cochran Q 的 P': f(r.Q_p),
    '留一法 OR 最小值': f(r.LOO_OR_min), '留一法 OR 最大值': f(r.LOO_OR_max), '留一法最大的 P': f(r.LOO_max_p),
    '加权中位数 OR': None if f(r.WM_b) is None else pow(2.718281828459045, f(r.WM_b)), '加权中位数 P': f(r.WM_p),
    '加权模式 OR': None if f(r.WMo_b) is None else pow(2.718281828459045, f(r.WMo_b)), '加权模式 P': f(r.WMo_p),
    'MR-Egger OR': None if f(r.Egger_b) is None else pow(2.718281828459045, f(r.Egger_b)), 'MR-Egger P': f(r.Egger_p),
    'MR-Egger 截距检验 P': f(r.Egger_int_p),
} for r in res.sort_values(['unit', 'outcome']).itertuples()])

# ---------------------------------------------------------------- 6 power (S11 dropped 2026-12-26; sheet kept only when an audit mr_power.tsv exists)
if powr is not None:
    s6 = pd.DataFrame([{
        '基因': gene_cn(r.unit), '脑区': region_cn(r.unit), '单位': r.unit, '疾病': r.outcome, '工具变量数': int(r.n_instruments),
        'eQTL 样本量': int(r.N_eqtl), '结局 GWAS 样本量 N': int(r.N_outcome), '病例数': int(r.cases), '病例比例 P': float(r.case_fraction),
        '工具变量合计解释的表达方差 R²': float(r.sum_R2), 'OR80': float(r.OR80), '实际 OR': float(r.OR), '实际 P': float(r.P),
    } for r in powr.sort_values(['unit', 'outcome']).itertuples()])
else:
    s6 = None

# ---------------------------------------------------------------- 7 comparison
s7 = pd.DataFrame([{
    '单位': r.unit, '疾病': r.outcome,
    '旧流程工具变量': r.old_instruments, '重算工具变量': r.new_instruments, '工具变量是否相同': '是' if r.same_instruments == 'yes' else '否',
    '旧 OR': float(r.old_OR), '新 OR': float(r.new_OR), '旧 P': float(r.old_P), '新 P': float(r.new_P),
    '旧校正 P': float(r.old_BH_P), '新校正 P': float(r.new_BH_P), '旧 OR80': float(r.old_OR80), '新 OR80': float(r.new_OR80),
} for r in comp.itertuples()])

# ---------------------------------------------------------------- 8 fate of every variant
ST = {'representative': '代表（各组 P 最小的 SNP）', 'in_group': '组内成员（并入所在组的代表）',
      'palindromic': '回文变异，剔除', 'not_in_panel': '不在参照面板，无法评价连锁不平衡，未纳入分组',
      'no_rs_id': '无 rs 编号，剔除', 'duplicate_panel_variant': '与另一变异对应参照面板同一变异，未重复计入'}
MT = {'rs_id': 'rs 编号', 'position': '位置与等位基因'}
frames = []
for u in units:
    d = pd.read_csv(os.path.join(HERE, 'units', u + '.snps.tsv'), sep='\t', dtype=str, keep_default_na=False)
    frames.append(d)
s8 = pd.concat(frames, ignore_index=True)
s8 = pd.DataFrame({
    '基因': s8.unit.map(gene_cn), '脑区': s8.unit.map(region_cn), '单位': s8.unit, 'rs 编号': s8.rsid, '变异（GRCh38）': s8.variant_id,
    '去向': s8.status.map(ST), '连锁不平衡组': s8.group, '该组 SNP 数': s8.group_size, '是否代表': s8.representative.map({'1': '是', '0': ''}),
    'eQTL 的 P': s8.pval.astype(float), 'eQTL 效应值 β': s8.beta.astype(float), 'eQTL 标准误': s8.se.astype(float),
    '次等位基因频率（GTEx）': s8.maf_gtex.astype(float),
    '进入参照面板的方式': s8['match'].map(MT), '代表 SNP 的后续处理': s8.drop_reason.map(
        {'': '', 'missing_in_PTSD_GWAS': '剔除：PTSD GWAS 中不存在', 'missing_in_MDD_GWAS': '剔除：MDD GWAS 中不存在',
         'missing_in_MDD_PTSD_GWAS': '剔除：两病 GWAS 中均不存在', 'F_below_10': '剔除：F 小于 10'}).fillna(''),
    '备注': s8.note.map(lambda x: x.replace('tied_at_smallest_P=', '组内与它 P 值并列最小的 SNP 数=')),
})

# ---------------------------------------------------------------- 9 independent check
s9 = pd.DataFrame([{
    '单位': r.unit, '疾病': r.outcome, '工具变量数': int(r.n),
    'OR（TwoSampleMR）': float(r.OR_tsmr), 'OR（独立重算）': float(r.OR_recomputed), 'P（TwoSampleMR）': float(r.P_tsmr), 'P（独立重算）': float(r.P_recomputed),
    'Cochran Q（TwoSampleMR）': f(r.Q_tsmr), 'Cochran Q（独立重算）': f(r.Q_recomputed),
    'Q 的 P（TwoSampleMR）': f(r.Q_P_tsmr), 'Q 的 P（独立重算）': f(r.Q_P_recomputed),
    '留一法最大的 P（TwoSampleMR）': f(r.LOO_max_P_tsmr), '留一法最大的 P（独立重算）': f(r.LOO_max_P_recomputed),
} for r in chk.itertuples()])

# ---------------------------------------------------------------- 10 catalogue associations and proxies
s10 = pd.DataFrame({
    '查询的变异': ass.query_rs, 'GWAS Catalog 登录号': ass.accession, 'PubMed 编号': ass.pubmed, '第一作者': ass.author,
    'P': pd.to_numeric(ass.pvalue, errors='coerce'), '全基因组显著（P 小于 5×10⁻⁸）': ass.gws.map({'1': '是', '0': '否'}),
    'EFO 性状': ass.efo_traits.str.replace('|', '；'), '研究报告的性状': ass.reported_trait.str.replace('|', '；'),
}).sort_values(['查询的变异', 'P'])
s11 = pd.DataFrame({
    '工具变量': prox.instrument, '代理变异（500 kb 内 r² 不小于 0.8）': prox.proxy, 'r²': prox.r2.astype(float),
})

# ---------------------------------------------------------------- notes
n_units, n_an = len(s1), int(s1['状态'].str.startswith('已分析').sum())
notes = [
    ('标题', '孟德尔随机化重算结果（2026-12-18），按“一个基因在一个脑区”为单位'),
    ('分析单位', '一个基因在一个脑区的表达。共 %d 个单位（10 个基因），每个单位对 MDD 和 PTSD 各做一次 MR，计划 46 个检验。'
                 '其中 %d 个单位在前处理后没有工具变量（%d 个检验无法进行），实际完成 %d 个检验。' % (n_units, n_units - n_an, 2 * (n_units - n_an), 2 * n_an)),
    ('前处理第 1 步', '取 GTEx v8 中该基因在该脑区的显著 cis-eQTL（显著性按 GTEx 自己给出的阈值）。'),
    ('前处理第 2 步', '剔除没有 rs 编号的变异和回文变异。'),
    ('前处理第 3 步', '把每个变异对应到 1000 Genomes 欧洲人群参照面板：先按 rs 编号，对不上再按位置（GRCh38 转到 GRCh37）和等位基因。'
                     '参照面板里没有的变异（插入缺失变异为主）评价不了连锁不平衡，不参与分组，数量记在表 1。'),
    ('前处理第 4 步', '在每个单位内部做连锁不平衡分组：相距 500 kb 以内且 r² 不小于 0.1 的变异属于同一组，每组 P 最小的 SNP 作为代表。'
                     'r² 由 PLINK 1.9 计算（--r2 square）。几个 SNP 的 P 并列最小时，沿用 PLINK --clump 选出的那个（它们完全连锁，统计量相同）。'),
    ('前处理第 5 步', '代表 SNP 若在 MDD 或 PTSD 的 GWAS 汇总数据中不存在，则剔除。'),
    ('前处理第 6 步', 'F 等于 β² 除以标准误的平方，F 小于 10 的剔除。'),
    ('前处理第 7 步', '从参照面板取效应等位基因频率，按 2f(1−f)β² 计算每个工具变量解释的表达方差。'),
    ('风险因素筛查', '对每个候选工具变量，取其在 500 kb 内 r² 不小于 0.8 的代理变异，在 GWAS Catalog 中检索工具变量本身和代理变异的关联；'
                     '任一关联属于五类风险因素（吸烟；饮酒与大麻使用；体重指数与体型；睡眠与失眠；受教育程度）且 P 小于 5×10⁻⁸，则剔除该工具变量。'
                     'GWAS Catalog 中 732 个变异的检索结果取自 2026-12-17 的下载，另外 10 个于 2026-12-18 下载。'),
    ('主分析', '暴露与结局按效应等位基因对齐。只有 1 个工具变量时用 Wald 比值法，2 个及以上用逆方差加权法（乘性随机效应）。'
               'OR 为该脑区表达每升高 1 个标准单位的优势比。校正 P 为全部 %d 个检验的 Benjamini–Hochberg 校正值。' % (2 * n_an)),
    ('敏感性分析', '全部检验做 Steiger 检验（暴露侧用实际解释的表达方差，结局侧按病例数、对照数和患病率换算，患病率取 MDD 14.6%%、PTSD 6.1%%）；'
                   '工具变量不少于 2 个时做 Cochran Q 检验和留一法；不少于 3 个时再做加权中位数、加权模式、MR-Egger 回归及其截距检验。未做 MR-PRESSO。'),
    ('与旧流程的差别 1', '旧流程直接取 PLINK --clump 的索引变量作为分组结果。LRFN5 小脑中 rs7157532 与 rs61990289 相距 189 kb、r² 等于 0.104，'
                         '按方法属于同一组，不应单独作为代表；--clump 却把它留成了索引。重算后该单位的工具变量由 rs7157532 换成 rs7142150，'
                         'MDD 的 P 由 8.1×10⁻¹⁰ 变为 1.1×10⁻⁶，PTSD 的 P 由 7.2×10⁻⁶ 变为 2.6×10⁻⁵，校正后仍均显著。其余 22 个检验的工具变量和结果与旧流程完全相同。'),
    ('与旧流程的差别 2', '旧流程没有说明参照面板里找不到的变异去了哪里：共 168 条（插入缺失变异 148 条、SNP 20 条），另有 14 条 SNP 的 rs 编号与面板不一致、'
                         '这次按位置找回并参与了分组。它们都没有成为代表，所以不影响工具变量的选择。'),
    ('与旧流程的差别 3', '旧脚本做 Steiger 检验和效力计算时，PTSD 的样本量用的是 1,235,102（该数据集中逐个变异的最大样本量）；'
                         '这次按方法所写的 137,136 例病例加 1,085,746 例对照，即 1,222,882。两者相差 1.0%%。'),
    ('独立复核', 'Wald 比值法和逆方差加权法另外用一段不依赖 TwoSampleMR 的代码重算了一遍，%d 个检验的 OR 和 P 与 TwoSampleMR 的结果一致到 6 位有效数字（表 9）。' % len(s9)),
    ('基因名', 'GTEx v8 与分析文件中 B3GLCT 写作旧名 B3GALTL。'),
    ('各表说明', '表 1：23 个单位的总览；表 2：最终工具变量；表 3：前处理各步被剔除的代表 SNP；表 4：主分析；表 5：敏感性分析；'
                 '表 7：与旧流程逐项对比；表 8：进入分析的每个变异的去向（共 %d 行）；表 9：独立复核；表 10：筛查用到的 GWAS Catalog 关联；表 11：代理变异。' % len(s8)),
    ('复现', '脚本 01_preprocess.py、02_screen.py、03_mr.R 与各步输出文件在同目录的 scripts 文件夹；运行顺序即编号顺序。'
             '04_power_check_report.py 仅用于生成与旧流程的对比审计（comparison_with_previous.tsv）；其功效输出（mr_power.tsv，原 S11 表）自 2026-12-26 起不属于数据记录，已从 data/ 移除。'),
]
sn = pd.DataFrame(notes, columns=['项目', '内容'])

sheets = [('说明', sn), ('表1_单位总览', s1), ('表2_工具变量', s2), ('表3_被剔除的候选', s3), ('表4_主分析', s4), ('表5_敏感性分析', s5)]
if s6 is not None:
    sheets.append(('表6_统计效力', s6))
sheets += [('表7_与旧流程对比', s7), ('表8_每个变异的去向', s8), ('表9_独立复核', s9),
           ('表10_GWAS Catalog 关联', s10), ('表11_代理变异', s11)]
with pd.ExcelWriter(OUT, engine='xlsxwriter', datetime_format='yyyy-mm-dd') as xw:
    for name, df in sheets:
        df.to_excel(xw, sheet_name=name, index=False)
        ws = xw.sheets[name]
        wb = xw.book
        fmt_p = wb.add_format({'num_format': '0.00E+00'})
        fmt_n = wb.add_format({'num_format': '0.000'})
        for j, col in enumerate(df.columns):
            width = max(10, min(60, max([len(str(col))] + [len(str(v)) for v in df[col].head(200)]) * 1.1 + 2))
            ws.set_column(j, j, width)
            if 'P' == col[-1:] or col.endswith(' P') or '校正 P' in col or col in ('P（TwoSampleMR）', 'P（独立重算）', 'Steiger 检验 P'):
                if pd.api.types.is_float_dtype(df[col]):
                    ws.set_column(j, j, width, fmt_p)
            elif col in ('OR', 'OR 下限', 'OR 上限', '旧 OR', '新 OR', '留一法 OR 最小值', '留一法 OR 最大值', '加权中位数 OR', '加权模式 OR',
                         'MR-Egger OR', 'OR80', '旧 OR80', '新 OR80', '实际 OR', 'OR（TwoSampleMR）', 'OR（独立重算）', 'r²', '效应等位基因频率（欧洲人群）'):
                ws.set_column(j, j, width, fmt_n)
        if name != '说明':
            ws.freeze_panes(1, 3 if df.columns[:3].tolist() == ['基因', '脑区', '单位'] else (2 if df.columns[:2].tolist() == ['基因', '脑区'] else 1))
            ws.autofilter(0, 0, len(df), len(df.columns) - 1)
print('workbook written: %s' % OUT)
for name, df in sheets:
    print('  %-22s %5d rows x %2d columns' % (name, len(df), len(df.columns)))
