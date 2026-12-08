# =====================================================================
# 10_string_network / 01: STRING query (first-shell partners + induced subnetwork)
#
# Ported from C:\gpa_run\string_net_v2\step1_string_api.py (2026-11-30), which
# produced the network of the paper (Results 3.5, Table S10, Fig 5A).
# Changes to the original: output folder comes from the repository configuration
# (results/10_string_network), the proxy address and timeout come from
# config/extra/10_string_network.json, TLS certificates are verified (the
# original used an unverified SSL context), and the STRING version reported by
# the API is written to string_version.tsv (new; the database version is the
# only way to tell whether a re-run still queries v12.5).
# Query, gene list, parameters and post-processing are unchanged.
#
#   STEP 1  interaction_partners : the 8 seed proteins, at most 15 partners per
#            seed, combined score >= 0.700 (API parameters limit=15,
#            required_score=700)
#   STEP 2  network              : all nodes of step 1 resubmitted with
#            required_score=700, giving every edge among them (induced subnetwork)
#
# Input : none (network query)
# Output: OUT/step1_partners.tsv, OUT/step2_induced.tsv, OUT/nodes.txt,
#         OUT/string_version.tsv
# =====================================================================
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, OUT, P, REPO, SCRATCH, STEP  # noqa: E402,F401

import ssl  # noqa: E402
import urllib.parse  # noqa: E402
import urllib.request  # noqa: E402

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

CTX = ssl.create_default_context()

# The 8 genes significant by eQTL-MR toward both disorders (Results 3.4, Table S9)
GENES = ['LRFN5', 'SLC12A5', 'TMEM106B', 'BAG5', 'B3GLCT', 'CD40', 'CNTF', 'TRAF3']
SPECIES = '9606'
SCORE = '700'
LIMIT = '15'

BASE = P('string.api_base')            # https://string-db.org/api/tsv
PROXY = P('string.proxy')              # '' = no proxy fallback
TIMEOUT = int(P('string.timeout'))


def opener(use_proxy):
    """Direct connection first, local proxy second (as in the original)."""
    ph = (urllib.request.ProxyHandler({'http': PROXY, 'https': PROXY})
          if use_proxy and PROXY else urllib.request.ProxyHandler({}))
    return urllib.request.build_opener(ph, urllib.request.HTTPSHandler(context=CTX))


def api_call(endpoint, params):
    url = BASE + '/' + endpoint + '?' + urllib.parse.urlencode(params, quote_via=urllib.parse.quote)
    print('URL:', url[:120])
    last = None
    for use_proxy in (False, True):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
            raw = opener(use_proxy).open(req, timeout=TIMEOUT).read().decode('utf-8')
            return raw, 'proxy' if use_proxy else 'direct'
        except Exception as e:      # same fallback logic as the original script
            last = e
    raise last


# ===== STRING version (addition: records which database version answered) =====
try:
    ver_raw, _ = api_call('version', {})
    with open(os.path.join(OUT, 'string_version.tsv'), 'w', encoding='utf-8') as fh:
        fh.write(ver_raw)
    ver = [ln.split('\t') for ln in ver_raw.strip().split('\n')[1:]]
    print('STRING version reported by the API:', ver[0][0] if ver else 'unknown')
except Exception as e:
    print('WARNING: could not read the STRING version:', repr(e)[:120])

# ===== STEP 1: interaction_partners =====
ids1 = '%0d'.join(GENES)  # STRING uses %0d as separator within identifiers param
params1 = {'identifiers': ids1, 'limit': LIMIT, 'required_score': SCORE, 'species': SPECIES}
print('=== STEP 1: interaction_partners ===')
raw1, how1 = api_call('interaction_partners', params1)
with open(os.path.join(OUT, 'step1_partners.tsv'), 'w', encoding='utf-8') as fh:
    fh.write(raw1)
lines1 = raw1.strip().split('\n')
print('STEP1 via %s: %d data rows' % (how1, len(lines1) - 1))
print('Header:', lines1[0][:120])

# Collect unique nodes
nodes = set(GENES)
for ln in lines1[1:]:
    parts = ln.split('\t')
    if len(parts) >= 3:
        nodes.add(parts[2])  # preferredName_A
        nodes.add(parts[3])  # preferredName_B
nodes = sorted(nodes)
print('Unique nodes after STEP1:', len(nodes))

# ===== STEP 2: network (induced subnetwork) =====
ids2 = '%0d'.join(nodes)
params2 = {'identifiers': ids2, 'required_score': SCORE, 'species': SPECIES}
print('\n=== STEP 2: network (induced) ===')
raw2, how2 = api_call('network', params2)
with open(os.path.join(OUT, 'step2_induced.tsv'), 'w', encoding='utf-8') as fh:
    fh.write(raw2)
lines2 = raw2.strip().split('\n')
print('STEP2 via %s: %d edges' % (how2, len(lines2) - 1))

# Save node list
with open(os.path.join(OUT, 'nodes.txt'), 'w') as fh:
    fh.write('\n'.join(nodes))
print('Nodes file saved:', len(nodes))

# Verify all 8 targets present
missing = [g for g in GENES if g not in nodes]
print('8 targets all present:', 'YES' if not missing else 'MISSING: %s' % missing)
