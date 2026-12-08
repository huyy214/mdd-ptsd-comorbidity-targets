# 08_eqtl_mr, script 01: exposure table and clumping input for every supported gene x brain region.
# Ported from _eqtl_mr_prep.py (2026-11-21). Origin and changes: see README.md.
# Prep for full eQTL-MR: per convicted pair, ALL significant cis-eQTLs as clump input
# Reads third-party raw data (GTEx v8): run it with "python -I <script>".
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import gzip, os, csv


def in_path(key):
    """Input path from the configuration; a relative path is resolved against the repository root."""
    v = P(key)
    return v if os.path.isabs(v) else os.path.normpath(os.path.join(REPO, v))


GTEX = P("gtex_eqtl_dir")
OUT_DIR = OUT                                   # exposure_all.tsv (input of scripts 03, 05, 06)
CLUMP_DIR = os.path.join(SCRATCH, "clump")      # clumping input / PLINK output
os.makedirs(CLUMP_DIR, exist_ok=True)
# variant_id -> rsID map (code/07_eqtl_coloc, script 02); a configured path replaces the default
RSID_MAP = os.path.join(CFG["scratch"], "07_eqtl_coloc", "variant_rsid_map.tsv")
if P("variant_rsid_map"):
    RSID_MAP = P("variant_rsid_map")
STEP2 = in_path("eqtl_coloc_results")

REG_N = {"Amygdala":129,"Anterior_cingulate_cortex_BA24":147,"Caudate_basal_ganglia":194,
  "Cerebellar_Hemisphere":175,"Cerebellum":209,"Cortex":205,"Frontal_Cortex_BA9":175,
  "Hippocampus":165,"Hypothalamus":170,"Nucleus_accumbens_basal_ganglia":202,
  "Putamen_basal_ganglia":184,"Spinal_cord_cervical_c-1":126,"Substantia_nigra":116}

RS = {}
with open(RSID_MAP) as f:
    for line in f:
        v, r = line.rstrip("\n").split("\t")
        RS[v] = r

pairs = []
for r in csv.DictReader(open(STEP2), delimiter="\t"):
    if float(r["PP.H4"]) > 0.7:
        pairs.append((r["gene_id"], r["symbol"], r["tissue"]))

master = open(os.path.join(OUT_DIR, "exposure_all.tsv"), "w", newline="")
mw = csv.writer(master, delimiter="\t")
mw.writerow(["pair", "gene", "region", "N", "SNP", "EA", "OA", "beta", "se", "eaf", "pval"])

for gene, sym, tissue in pairs:
    f = os.path.join(GTEX, f"Brain_{tissue}.v8.signif_variant_gene_pairs.txt.gz")
    rows = []
    with gzip.open(f, "rt", errors="replace") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        i_v, i_g, i_maf, i_p, i_s, i_se = (hdr.index(x) for x in
            ("variant_id", "gene_id", "maf", "pval_nominal", "slope", "slope_se"))
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[i_g].split(".")[0] != gene:
                continue
            rs = RS.get(p[i_v])
            if not rs:
                continue
            ref, alt = p[i_v].split("_")[2], p[i_v].split("_")[3]
            if ref + alt in ("AT", "TA", "CG", "GC"):
                continue  # palindromic dropped; harmonise(action=2) also excludes
            rows.append([rs, alt, ref, float(p[i_s]), float(p[i_se]),
                         float(p[i_maf]), float(p[i_p])])
    pair_id = f"{sym}_{tissue}".replace(" ", "_")
    with open(os.path.join(CLUMP_DIR, f"{pair_id}.tsv"), "w", newline="") as cf:
        cw = csv.writer(cf, delimiter="\t")
        cw.writerow(["SNP", "P"])
        for r in rows:
            cw.writerow([r[0], r[6]])
    for r in rows:
        mw.writerow([pair_id, gene, tissue, REG_N[tissue]] + r)
    print(f"{pair_id:40s} eQTLs={len(rows)}")
master.close()
print("saved exposure_all.tsv + clump inputs")
