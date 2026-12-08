# NEW in the repository: no original counterpart.
#
# FUMA (https://fuma.ctglab.nl) is a web service; the jobs of the paper were run in a
# browser and cannot be re-run here. Their result archives (FUMA_job<id>.zip) are
# downloaded files. This script extracts each archive into a new, empty folder under
# SCRATCH/05_fuma/job<id> (never next to scripts) and writes an inventory with SHA-256
# checksums. Every script that reads these folders must be run with "python -I".
#
# Input : <gwas.fuma_zips>/FUMA_job<fuma_locus_job>.zip, FUMA_job<fuma_mapping_job>.zip
# Output: SCRATCH/job<id>/*  (extracted FUMA result files)
#         OUT/fuma_archive_inventory.tsv
#
# Run from this folder:  <python> -I 00_extract_fuma_archives.py
import os, sys
_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, OUT, REPO, SCRATCH, STEP

import hashlib
import zipfile

JOBS = [P("fuma_locus_job"), P("fuma_mapping_job")]
ZIP_DIR = P("gwas.fuma_zips")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_member_name(name):
    """Return the file name of a zip member, or None if the entry is not a plain file name."""
    if name.startswith(("/", "\\")) or ":" in name or "\\" in name:
        return None
    parts = name.split("/")
    if any(p in ("", "..") for p in parts[:-1]) or parts[-1] in ("", ".", ".."):
        return None
    if len(parts) != 1:
        return None
    return parts[-1]


inventory = []
for job in JOBS:
    zip_path = os.path.join(ZIP_DIR, "FUMA_job%s.zip" % job)
    if not os.path.exists(zip_path):
        sys.exit("ERROR: archive not found: %s" % zip_path)
    target = os.path.join(SCRATCH, "job" + job)
    with zipfile.ZipFile(zip_path) as zf:
        members = zf.infolist()
        for m in members:
            if not m.filename.endswith("/") and safe_member_name(m.filename) is None:
                sys.exit("ERROR: unexpected archive member %r in %s" % (m.filename, zip_path))
        files = [m for m in members if not m.filename.endswith("/")]
        names = [m.filename for m in files]
        if len(set(names)) != len(names):
            sys.exit("ERROR: duplicate member names in %s" % zip_path)

        if os.path.isdir(target) and os.listdir(target):
            # already extracted: accept only if the folder holds exactly the archived files
            have = sorted(os.listdir(target))
            ok = have == sorted(names) and all(
                os.path.getsize(os.path.join(target, m.filename)) == m.file_size for m in files)
            if not ok:
                sys.exit("ERROR: %s exists but does not match the archive; remove it and rerun" % target)
            print("job %s: already extracted (%d files) -> %s" % (job, len(files), target))
        else:
            os.makedirs(target, exist_ok=True)
            for m in files:
                with zf.open(m) as src, open(os.path.join(target, m.filename), "wb") as dst:
                    dst.write(src.read())
            print("job %s: extracted %d files -> %s" % (job, len(files), target))

    zip_sha = sha256_file(zip_path)
    for m in files:
        inventory.append((job, zip_sha, m.filename, m.file_size,
                          sha256_file(os.path.join(target, m.filename))))

with open(os.path.join(OUT, "fuma_archive_inventory.tsv"), "w", encoding="utf-8", newline="\n") as fo:
    fo.write("job\tzip_sha256\tfile\tbytes\tsha256\n")
    for row in inventory:
        fo.write("\t".join(str(x) for x in row) + "\n")
print("written %d inventory rows -> %s" % (len(inventory), os.path.join(OUT, "fuma_archive_inventory.tsv")))
