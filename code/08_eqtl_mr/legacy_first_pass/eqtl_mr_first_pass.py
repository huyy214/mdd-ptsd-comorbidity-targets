# 08_eqtl_mr, legacy first pass (not part of the paper; kept for completeness): cis-eQTL MR with the
# top cis-eQTL of each supported gene x brain region as the only instrument (Wald ratio).
# It was superseded on the same day by the clumped multi-instrument analysis (script 03).
# Ported from _eqtl_mr.py (2026-11-21 11:32). Origin and changes: see ../README.md.
# Reads third-party raw data (GTEx v8): run it with "python -I <script>".
# cis-eQTL MR: per convicted gene x convicted brain region, top cis-eQTL as instrument
# exposure = gene expression (GTEx v8 signif pairs), outcomes = MDD and PTSD GWAS (Wald ratio)
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import gzip, os, csv
from collections import defaultdict


def in_path(key):
    """Input path from the configuration; a relative path is resolved against the repository root."""
    v = P(key)
    return v if os.path.isabs(v) else os.path.normpath(os.path.join(REPO, v))


GTEX = P("gtex_eqtl_dir")
STEP2 = in_path("eqtl_coloc_results")
MERGED = in_path("mdd_ptsd_merged")
RSID_MAP = os.path.join(CFG["scratch"], "07_eqtl_coloc", "variant_rsid_map.tsv")   # code/07_eqtl_coloc, script 02
if P("variant_rsid_map"):
    RSID_MAP = P("variant_rsid_map")
OUT_FILE = os.path.join(OUT, "first_pass_eqtl_mr_results.tsv")
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

# ---------- 1) convicted gene x region pairs ----------
pairs = []
for r in csv.DictReader(open(STEP2), delimiter="\t"):
    if float(r["PP.H4"]) > 0.7:
        pairs.append((r["gene_id"], r["symbol"], r["tissue"]))
print("convicted pairs:", len(pairs), "| unique genes:", len({p[0] for p in pairs}))

# ---------- 0) rsid map ----------
RS = {}
with open(RSID_MAP) as f:
    for line in f:
        vid, rs = line.rstrip("\n").split("\t")
        RS[vid] = rs
print("rsid map:", len(RS))

# ---------- 2) collect per-pair eQTL rows (gene match, version-stripped) ----------
needed_rs = set()
pair_rows = {}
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
            rows.append(dict(vid=p[i_v], maf=float(p[i_maf]), p=float(p[i_p]),
                             slope=float(p[i_s]), se=float(p[i_se])))
    # map to rsid
    rows2 = []
    for r in rows:
        rs = RS.get(r["vid"])
        if rs:
            r["rsid"] = rs
            rows2.append(r)
            needed_rs.add(rs)
    rows2.sort(key=lambda r: r["p"])
    pair_rows[(gene, tissue)] = rows2
    print(f"{sym:10s} {tissue:34s} eQTLs={len(rows)} mapped={len(rows2)}")

# ---------- 3) load GWAS lookup ----------
gwas = {}
with open(MERGED) as f:
    hdr = f.readline().rstrip("\n").split("\t")
    idx = {h: i for i, h in enumerate(hdr)}
    for line in f:
        p = line.rstrip("\n").split("\t")
        rs = p[idx["rsid"]]
        if rs in needed_rs:
            gwas[rs] = dict(a1=p[idx["a1"]], a2=p[idx["a2"]],
                            b_mdd=float(p[idx["beta_mdd"]]), se_mdd=float(p[idx["se_mdd"]]),
                            b_ptsd=float(p[idx["beta_ptsd"]]), se_ptsd=float(p[idx["se_ptsd"]]),
                            f_mdd=float(p[idx["freq_mdd"]]))
print("gwas matches:", len(gwas))

# ---------- 4) Wald ratio per pair ----------
def align(slope, ref, alt, a1, a2):
    """return exposure beta aligned to GWAS effect allele a1, or None if not alignable"""
    if alt == a1 and ref == a2:
        return slope
    if alt == a2 and ref == a1:
        return -slope
    # reverse complement (strand flip)
    rc = "".join(COMP[b] for b in reversed(alt))
    if rc == a1:
        return slope
    if rc == a2:
        return -slope
    return None

out = []
for gene, sym, tissue in pairs:
    rows = pair_rows[(gene, tissue)]
    for r in rows:
        g = gwas.get(r["rsid"])
        if not g:
            continue
        ref, alt = r["vid"].split("_")[2], r["vid"].split("_")[3]
        if ref + alt in ("AT", "TA", "CG", "GC") and 0.42 < g["f_mdd"] < 0.58:
            continue  # palindromic intermediate-freq: exclude
        bexp = align(r["slope"], ref, alt, g["a1"], g["a2"])
        if bexp is None:
            continue
        F = (bexp / r["se"]) ** 2
        row = dict(symbol=sym, gene=gene, tissue=tissue, rsid=r["rsid"],
                   eqtl_p=r["p"], slope=round(bexp, 5), se=round(r["se"], 5), F=round(F, 2), maf=r["maf"])
        for tag, b, se in (("MDD", g["b_mdd"], g["se_mdd"]), ("PTSD", g["b_ptsd"], g["se_ptsd"])):
            bmr = b / bexp
            semr = se / abs(bexp)
            pval = 2 * __import__("math").erfc(abs(bmr / semr) / __import__("math").sqrt(2))
            row[f"b_{tag}"] = round(bmr, 4)
            row[f"se_{tag}"] = round(semr, 4)
            row[f"OR_{tag}"] = round(__import__("math").exp(bmr), 3)
            row[f"p_{tag}"] = f"{pval:.3g}"
        out.append(row)
        break  # top eQTL only (SMR-style)

with open(OUT_FILE, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(out)
print("\ntotal MR estimates:", len(out), "of", len(pairs), "pairs (top-eQTL Wald)")
print(f"{'symbol':10s} {'tissue':30s} {'F':>6s} {'b_MDD':>9s} {'p_MDD':>8s} {'OR_MDD':>7s} {'b_PTSD':>9s} {'p_PTSD':>8s} {'OR_PTSD':>7s}")
for r in sorted(out, key=lambda x: min(float(x["p_MDD"]), float(x["p_PTSD"]))):
    print(f"{r['symbol']:10s} {r['tissue'][:30]:30s} {r['F']:>6.1f} {r['b_MDD']:>9.4f} {r['p_MDD']:>8s} {r['OR_MDD']:>7.3f} {r['b_PTSD']:>9.4f} {r['p_PTSD']:>8s} {r['OR_PTSD']:>7.3f}")
print("saved -> eqtl_mr_results.tsv")
