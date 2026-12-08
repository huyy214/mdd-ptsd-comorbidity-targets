# =====================================================================
# 09_enrichment: small Enrichr client shared by the query scripts of this step.
#
# Not analysis code: only the network transport. It reproduces the requests of
# the original scripts (C:\gpa_run\_enrichr10_submit.py, _enrichr10_fetch.py,
# _enrichr_check.py and C:\gpa_run\string_net_v2\enrichr_submit.py,
# fetch_all_enrichr.py):
#   POST /addList                                 -> userListId
#   GET  /enrich?userListId=..&backgroundType=..  -> {"<library>": [[rank, term, p, odds ratio,
#                                                                   combined score, [genes],
#                                                                   adjusted p, old p, old adj p], ...]}
# Differences to the originals: the gene list is sent one gene per line as
# multipart/form-data (the route of _enrichr_check.py, `curl -F list=<file>`).
# The x-www-form-urlencoded POST of enrichr_submit.py is answered with
# "HTTP 400" by the current Enrichr server, and a space-separated list in the
# `list` field is stored but not split into genes (the enrichment returns no
# term). Every connection is tried directly first and through the optional
# proxy second, as in the originals. TLS certificates are verified.
# =====================================================================
import json
import ssl
import sys
import urllib.parse
import urllib.request

_UA = 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)'


def _opener(proxy):
    ph = urllib.request.ProxyHandler({'http': proxy, 'https': proxy} if proxy else {})
    return urllib.request.build_opener(ph, urllib.request.HTTPSHandler(context=ssl.create_default_context()))


def _try(fn, proxy):
    """Call fn(proxy); on failure call fn(None) (direct) / fn(proxy) once more."""
    last = None
    for p in (None, proxy or None):
        try:
            return fn(p), ('proxy' if p else 'direct')
        except Exception as e:      # same direct-then-proxy fallback as the original scripts
            last = e
    raise last


def add_list(base, genes, description, proxy='', timeout=60):
    """POST the gene list; returns (userListId, how). Genes are sent one per line."""
    gene_list = '\n'.join(genes)
    boundary = '----EnrichrRepoBoundary7f3a1c'
    body = b''
    for key, value in (('list', gene_list), ('description', description)):
        body += ('--%s\r\nContent-Disposition: form-data; name="%s"\r\n\r\n' % (boundary, key)).encode('utf-8')
        body += value.encode('utf-8') + b'\r\n'
    body += ('--%s--\r\n' % boundary).encode('utf-8')
    headers = {'User-Agent': _UA, 'Content-Type': 'multipart/form-data; boundary=%s' % boundary}

    def go(p):
        req = urllib.request.Request(base + '/addList', data=body, headers=headers)
        return json.loads(_opener(p).open(req, timeout=timeout).read().decode('utf-8'))

    res, how = _try(go, proxy)
    if not isinstance(res, dict) or res.get('userListId') is None:
        raise RuntimeError('addList did not return a userListId: %s' % str(res)[:200])
    return res, how


def get_json(url, proxy='', timeout=60):
    def go(p):
        req = urllib.request.Request(url, headers={'User-Agent': _UA, 'Accept': 'application/json'})
        return json.loads(_opener(p).open(req, timeout=timeout).read().decode('utf-8'))

    return _try(go, proxy)


def enrich(base, user_list_id, library, proxy='', timeout=60):
    """Return the term rows of one library for a stored list."""
    url = base + '/enrich?userListId=%s&backgroundType=%s' % (
        user_list_id, urllib.parse.quote(library))
    j, how = get_json(url, proxy, timeout)
    return (j.get(library) or []) if isinstance(j, dict) else [], how


def check_result_genes(results, genes):
    """Fail if the overlapping genes of the results are not all from the submitted list.

    (Enrichr returns the stored list only to its owner, so this is the available
    check that the list was split into genes.) Symbols are compared in upper case
    because Enrichr prints overlap symbols in upper case."""
    submitted = set(g.upper() for g in genes)
    seen = set()
    for rows in results:
        for r in rows:
            seen.update(g.upper() for g in next((x for x in r if isinstance(x, list)), []))
    foreign = sorted(seen - submitted)
    if not seen or foreign:
        raise RuntimeError('the overlapping genes are not those of the submitted list; foreign: %s; seen: %d'
                           % (foreign, len(seen)))
    return sorted(seen)
