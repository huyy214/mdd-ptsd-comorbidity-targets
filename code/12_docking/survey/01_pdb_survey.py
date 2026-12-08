# Ported from C:\gpa_run\_pdb_survey.py (original docking work of 2026-11-16).
# Changes for the repository: the output path comes from the configuration. Nothing else changed.
#
# Exploratory target survey of the original work (NOT needed to reproduce Fig 5E): for the nine
# candidate targets it looks up the reviewed human UniProt entry and lists the PDB entries that
# contain it. The result is written to <work_dir>/survey/_pdb_survey.json. It needs network access
# to rest.uniprot.org and search.rcsb.org.
# Run from the folder of this script (code/12_docking/survey):
#     D:/ana/envs/docking/python.exe -I 01_pdb_survey.py
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP  # noqa: E402,F401

import urllib.request, urllib.parse, json, ssl, time  # noqa: E402

_work = P("docking.work_dir") or SCRATCH
SURVEY = os.path.join(_work, "survey")
os.makedirs(SURVEY, exist_ok=True)

ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
def get(url, timeout=45):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return urllib.request.urlopen(req, timeout=timeout, context=ctx).read().decode("utf-8")

targets = {
    "CD40":    "CD40",
    "SLC12A5": "SLC12A5",
    "TRAF3":   "TRAF3",
    "LRFN5":   "LRFN5",
    "TMEM106B":"TMEM106B",
    "BAG5":    "BAG5",
    "B3GLCT":  "B3GLCT",
    "CNTF":    "CNTF",
    "MED19":   "MED19",
}

# 1) gene -> reviewed human UniProt accession
acc = {}
for gene in targets:
    try:
        tsv = get("https://rest.uniprot.org/uniprotkb/search?query=gene:%s+AND+organism_id:9606+AND+reviewed:true&fields=accession,protein_name&format=tsv&size=5" % gene)
        rows = [r for r in tsv.strip().split("\n")[1:] if r.strip()]
        acc[gene] = rows[0].split("\t")[0] if rows else None
        name = rows[0].split("\t")[1][:40] if rows and len(rows[0].split("\t")) > 1 else ""
        print(f"{gene}: {acc[gene]}  {name}")
    except Exception as e:
        acc[gene] = None; print(gene, "uniprot FAIL", e)
    time.sleep(0.3)

# 2) UniProt -> PDB entries via RCSB search
def rcsb_for(uniprot):
    q = {
        "query": {"type": "terminal", "service": "text",
                  "parameters": {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                                 "operator": "exact_match", "value": uniprot}},
        "return_type": "polymer_entity",
        "request_options": {"paginate": {"start": 0, "rows": 100},
                            "results_content_type": ["experimental"]}
    }
    url = "https://search.rcsb.org/rcsbsearch/v2/query?json=" + urllib.parse.quote(json.dumps(q))
    try:
        d = json.loads(get(url))
        return [(h["identifier"].split("_")[0]) for h in d.get("result_set", [])]
    except Exception:
        return []

print("\n===== PDB survey =====")
survey = {}
for gene, a in acc.items():
    if not a:
        print(f"{gene}: no uniprot -> SKIP"); continue
    pdbs = rcsb_for(a)
    uniq = sorted(set(pdbs))
    survey[gene] = {"uniprot": a, "n": len(uniq), "pdbs": uniq[:25]}
    print(f"{gene} ({a}): {len(uniq)} structures  e.g. {uniq[:12]}")
    time.sleep(0.4)

json.dump(survey, open(os.path.join(SURVEY, "_pdb_survey.json"), "w"), indent=1)
print("\nsaved survey\\_pdb_survey.json ->", SURVEY)
