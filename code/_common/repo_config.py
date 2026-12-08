# =====================================================================
# Shared repository configuration loader for Python 3 scripts.
#
# First lines of every script in code/<step>/:
#   import os, sys
#   _here = os.path.dirname(os.path.abspath(__file__))
#   while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
#       _here = os.path.dirname(_here)
#   sys.path.insert(0, os.path.join(_here, "_common"))
#   from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP
#
# Provides: REPO, STEP, CFG (dict), P("a.b") (path from config, with
# {project_dir} expanded), OUT (results/<STEP>) and SCRATCH.
# =====================================================================
import json
import os
import sys

# STEP = the folder directly under code/ (scripts may sit in nested sub-folders of it).
# Derived from the script path on the command line, which also works under "python -I".
_caller = os.path.abspath(sys.argv[0])
STEP = os.path.basename(os.path.dirname(_caller))
_walk = os.path.dirname(os.path.dirname(_caller))
while _walk != os.path.dirname(_walk) and os.path.basename(os.path.dirname(_walk)) not in ("code", "figures"):
    _walk = os.path.dirname(_walk)
if os.path.basename(os.path.dirname(_walk)) in ("code", "figures"):
    STEP = os.path.basename(_walk)

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # code/ -> repo root
while not os.path.exists(os.path.join(REPO, "config", "config.example.json")):
    REPO = os.path.dirname(REPO)

with open(os.path.join(REPO, "config", "config.json"), encoding="utf-8") as _fh:
    CFG = json.load(_fh)

_extra = os.path.join(REPO, "config", "extra", STEP + ".json")
if os.path.exists(_extra):
    with open(_extra, encoding="utf-8") as _fh:
        CFG.update(json.load(_fh))


def P(key):
    """Return config value for a dotted key, with {project_dir} expanded."""
    value = CFG
    for name in key.split("."):
        value = value[name]
    return value.replace("{project_dir}", CFG["project_dir"])


OUT = os.path.join(REPO, "results", STEP)
os.makedirs(OUT, exist_ok=True)
SCRATCH = os.path.join(P("scratch"), STEP)
os.makedirs(SCRATCH, exist_ok=True)
