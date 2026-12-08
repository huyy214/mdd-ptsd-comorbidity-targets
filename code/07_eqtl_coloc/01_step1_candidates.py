# 07_eqtl_coloc, script 01: candidate genes of the 22 colocalized loci (attribution step 1).
# Ported from _step1_candidates.py (2026-11-15). Origin and changes: see README.md.
# STEP 1: candidate genes for the 22 coloc-confirmed loci, from FUMA FINAL mapping dict
# match: (a) gene coordinates overlapping the coloc locus  (positional)
#        (b) FUMA "Genomic Locus" assignment (distal eQTL/Hi-C-mapped genes included)
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import json, csv


def in_path(key):
    """Input path from the configuration; a relative path is resolved against the repository root."""
    v = P(key)
    return v if os.path.isabs(v) else os.path.normpath(os.path.join(REPO, v))


KEY = in_path("key_shared_snvs")
FIN = in_path("fuma_mapped_genes")
LOCI = in_path("fuma_loci")
OUT_FILE = os.path.join(OUT, "step1_candidate_genes.tsv")

def parse_locus(s):
    c, se = s.split(":")
    a, b = se.split("-")
    return c, int(a), int(b)

# FUMA loci order -> locus number
fuma_loci = []
with open(LOCI) as f:
    f.readline()
    for line in f:
        p = line.rstrip("\n").split("\t")
        fuma_loci.append((p[0].replace("23", "X"), int(p[1]), int(p[2])))
locus_num = {(c, s, e): i + 1 for i, (c, s, e) in enumerate(fuma_loci)}

# coloc-confirmed loci
keys = []
with open(KEY) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        c, s, e = parse_locus(r["locus"])
        num = None
        for (fc, fs, fe), n in locus_num.items():
            if fc.lstrip("chr") == c and fs == s and fe == e:
                num = n; break
        keys.append(dict(chr=c, start=s, end=e, num=num, pph4=float(r["PP.H4"]),
                         best=r["best_shared_snp"], snppph4=float(r["SNP.PP.H4"])))
print(f"coloc loci: {len(keys)}; matched to FUMA locus numbers: {sum(1 for k in keys if k['num'])}")

# FINAL dict
# The original script read an intermediate JSON file with the keys "heads" and "rows" (all cells
# text). The archived FUMA mapping table holds the same 971 rows x 23 columns in the same order.
with open(FIN, encoding="utf-8", newline="") as fh:
    _reader = csv.reader(fh, delimiter="\t")
    heads = next(_reader)
    rows = [r for r in _reader if r]
i_gene, i_sym, i_ent, i_ch, i_s, i_e = (heads.index(x) for x in ("Gene","Symbol","entrezID","chr","start","end"))
i_pos, i_eq, i_ci, i_loc, i_type, i_ts = (heads.index(x) for x in ("posMapSNPs","eqtlMapSNPs","ciMap","Genomic Locus","type","eqtlMapts"))
i_ind = heads.index("IndSigSNPs")

out_rows = []
for k in keys:
    for r in rows:
        ch, s, e = str(r[i_ch]).lstrip("chr"), int(r[i_s]), int(r[i_e])
        gloc = str(r[i_loc]).split(":")[0].strip()
        positional = (ch == k["chr"] and s < k["end"] and e > k["start"])
        bylocus = (gloc == str(k["num"])) if k["num"] else False
        if not (positional or bylocus):
            continue
        paths = []
        if str(r[i_pos]) not in ("0", "NA"): paths.append("pos")
        if str(r[i_eq]) not in ("NA", "0"):  paths.append("eQTL")
        if str(r[i_ci])  not in ("NA", "0", "No"): paths.append("HiC")
        out_rows.append(dict(
            locus=k["chr"]+":"+str(k["start"])+"-"+str(k["end"]), locus_num=k["num"],
            coloc_PP_H4=round(k["pph4"],3), best_shared_snp=k["best"],
            SNP_PP_H4=round(k["snppph4"],3),
            symbol=r[i_sym], entrez=r[i_ent], gene_id=r[i_gene],
            protein_coding=("Y" if r[i_type]=="protein_coding" else ""),
            mapping=("positional" if positional else "") + ("+byFUMAlocus" if (bylocus and not positional) else ""),
            evidence_paths="+".join(paths) if paths else "none",
            eqtl_snps=r[i_eq], eqtl_tissues=r[i_ts][:120] if r[i_ts] not in ("NA", None) else "",
        ))

with open(OUT_FILE, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(out_rows)

pc = [r for r in out_rows if r["protein_coding"]=="Y"]
print(f"candidate rows: {len(out_rows)} | unique genes: {len({r['symbol'] for r in out_rows})} | protein-coding: {len(pc)} unique {len({r['symbol'] for r in pc})}")
from collections import Counter
per_loc = Counter(r["locus"] for r in out_rows)
print("genes per locus:", dict(per_loc))
print("\nprotein-coding candidates with eQTL evidence (top by locus count):")
seen=set()
for r in sorted(pc, key=lambda x: -(str(x['eqtl_snps']).isdigit() and int(x['eqtl_snps']) or 0)):
    if r["symbol"] in seen: continue
    seen.add(r["symbol"])
    print(f"  {r['symbol']:12s} locus{str(r['locus_num']):>3s} paths={r['evidence_paths']:12s} eqtlSNPs={r['eqtl_snps']}")
    if len(seen)>=25: break
print("\nfull table ->", OUT_FILE)
