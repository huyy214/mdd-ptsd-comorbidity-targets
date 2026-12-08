# =====================================================================
# Fig 4, step 1: export the two S7 sheets of the supplementary data
# workbook (data deposited with the paper) to TSV.
#
# This is a new staging script (no original to port): the numbers of
# Fig 4A come from Table S7, which is stored in the workbook as the two
# sheets with the 971 mapped genes and the 490 gene x brain-region
# colocalization results.  The workbook itself is not copied into the
# repository; only these two tables are (data/figures/fig4).
#
# Input : gwas.si_xlsx          supplementary workbook (config/config.json)
#         fig4.si_sheet_s7_971  first S7 sheet:  header row 1, data rows 2-972
#         fig4.si_sheet_s7_490  second S7 sheet: header row 1, data rows 2-491
# Output: results/figures/fig4/S7_971_gene_mapping.tsv   (971 rows x 23 columns)
#                                S7_490_coloc_verdicts.tsv (490 rows x 8 columns)
#                                S7_sheet_footnotes.txt     (the note rows that
#                                follow the data block of each sheet)
#
# Rows are copied unchanged.  Cell values are written as text: numbers in
# the shortest form that round-trips (0.016149, 7.3e-05), empty cells as
# an empty field.  The data block of a sheet ends at its first empty row.
#
# Run (any Python 3 with openpyxl):
#   cd code/figures/fig4 && python 01_export_si_s7_sheets.py
# Then copy the two TSV files to data/figures/fig4/ (done once; they are
# committed there and are the input of the Fig 4 scripts).
# =====================================================================
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, "_common", "repo_config.py")):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, "_common"))
from repo_config import CFG, P, REPO, STEP  # noqa: E402

import csv  # noqa: E402
import json  # noqa: E402

import openpyxl  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

# The shared Python loader reports STEP = "figures" for scripts in nested
# folders (the R loader reports the figure folder itself).  Use the figure
# folder as the step name so that config/extra/fig4.json is read here in
# the same way as in the R scripts.
FIG = os.path.basename(os.path.dirname(os.path.abspath(__file__)))
if STEP != FIG:
    _extra = os.path.join(REPO, "config", "extra", FIG + ".json")
    if os.path.exists(_extra):
        with open(_extra, encoding="utf-8") as _fh:
            CFG.update(json.load(_fh))
    STEP = FIG


def repo_path(value):
    """Config values are absolute paths or relative to the repository root."""
    return value if os.path.isabs(value) else os.path.join(REPO, value)


# Figure scripts keep their outputs under results/figures/<figure>
# (the shared loader points OUT to results/<STEP>).
OUT = os.path.join(REPO, "results", "figures", STEP)
os.makedirs(OUT, exist_ok=True)

XLSX = repo_path(P("gwas.si_xlsx"))
SHEETS = [
    (P("fig4.si_sheet_s7_971"), "S7_971_gene_mapping.tsv"),
    (P("fig4.si_sheet_s7_490"), "S7_490_coloc_verdicts.tsv"),
]
NOTES = os.path.join(OUT, "S7_sheet_footnotes.txt")


def cell(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return repr(value)
    return str(value)


def is_blank(row):
    return all(v is None or str(v).strip() == "" for v in row)


def export_sheet(wb, sheet_name, tsv_name):
    ws = wb[sheet_name]
    rows = list(ws.iter_rows(values_only=True))
    header = [cell(v) for v in rows[0]]
    ncol = len([h for h in header if h != ""])
    data, notes, in_block = [], [], True
    for i, row in enumerate(rows[1:], start=2):
        if is_blank(row):
            in_block = False                       # the data block ends here
            continue
        vals = [cell(v) for v in row[:ncol]]
        if in_block:
            data.append(vals)
        else:
            notes.append((sheet_name, i, " ".join(v for v in vals if v)))
    with open(os.path.join(OUT, tsv_name), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header[:ncol])
        w.writerows(data)
    print("%s: %d data rows x %d columns -> %s" % (sheet_name, len(data), ncol, os.path.join(OUT, tsv_name)))
    return notes


wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
all_notes = []
for sheet_name, tsv_name in SHEETS:
    all_notes += export_sheet(wb, sheet_name, tsv_name)
with open(NOTES, "w", encoding="utf-8") as fh:
    for sheet_name, i, text in all_notes:
        fh.write("%s\trow %d\t%s\n" % (sheet_name, i, text))
print("footnotes: %d -> %s" % (len(all_notes), NOTES))
print("done")
