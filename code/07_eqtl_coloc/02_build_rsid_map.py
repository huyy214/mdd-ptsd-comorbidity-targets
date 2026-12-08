# 07_eqtl_coloc, script 02: variant_id (GRCh38) -> rsID map for all variants of the 13 GTEx v8
# brain eQTL files. Ported from _build_rsid_map.py (2026-11-15). Origin and changes: see README.md.
# Build variant_id(b38) -> rsID map for variants present in the 13 brain eQTL files
# Reads third-party raw data (GTEx v8): run it with "python -I <script>".
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import gzip, glob

D = P("gtex_eqtl_dir")
LOOKUP = os.path.join(D, "GTEx_v8_lookup_table.txt.gz")
# The original wrote the map into the GTEx folder; here it is a large intermediate (about 50 MB)
# that goes to the scratch folder of this step. Script 03 and step 08_eqtl_mr read it from there.
OUT_FILE = os.path.join(SCRATCH, "variant_rsid_map.tsv")

# 1) collect unique variant ids from brain files
need = set()
for f in glob.glob(os.path.join(D, "Brain_*.v8.signif_variant_gene_pairs.txt.gz")):
    with gzip.open(f, "rt") as fh:
        fh.readline()
        for line in fh:
            need.add(line.split("\t", 1)[0])
print("unique variant_ids in brain files:", len(need))

# 2) stream lookup, keep matching rows
out = open(OUT_FILE, "w")
n_hit = 0
with gzip.open(LOOKUP, "rt") as fh:
    header = fh.readline().rstrip("\n").split("\t")
    print("lookup header:", header)
    iv = header.index("variant_id")
    ir = header.index("rs_id_dbSNP151_GRCh38p7")
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if p[iv] in need:
            out.write(p[iv] + "\t" + p[ir] + "\n")
            n_hit += 1
            if n_hit % 200000 == 0:
                print("matched:", n_hit)
out.close()
print("total matched:", n_hit, "->", OUT_FILE)
