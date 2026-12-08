# Convert Vina pose / receptor pdbqt to standard PDB.
# Usage: python _clean_pose.py <in.pdbqt> <out.pdb> [--sort] [model_no]
#   Default: take MODEL 1 (best conformation), drop Q atoms (control lines ROOT/BRANCH/TORSDOF are not written); suits ligands.
#   --sort: reorder atoms grouped by residue - required for receptors!
#          meeko writes receptor atoms grouped by atom type (all C first, then all O, ...);
#          PyMOL expects atoms of a residue to be contiguous, otherwise chains shatter and the cartoon breaks.
# Atom lines are kept verbatim (columns untouched), only the order changes; TER between chains.
import sys

src, dst = sys.argv[1], sys.argv[2]
do_sort = "--sort" in sys.argv
nums = [int(a) for a in sys.argv[3:] if a.isdigit()]
want = nums[0] if nums else 1

cur, in_model, out = 0, False, []
for line in open(src):
    rec = line[:6].strip()
    if rec == "MODEL":
        cur += 1
        in_model = True
        continue
    if rec == "ENDMDL":
        if in_model and cur >= want:
            break
        continue
    if not line.startswith(("ATOM", "HETATM")):
        continue
    if in_model and cur != want:
        continue
    t = line[77:79].strip()          # pdbqt atom type: C / A (aromatic carbon) / OA / NA / HD / Cl ...
    if t == "Q":                     # Q = rotatable-bond charge site, not a real atom
        continue
    el = "C" if t == "A" else (t[:2] if len(t) > 1 and t[1].islower() else t[:1])
    # rewrite columns past 71 as standard PDB: 71-76 blank (formal charge), 77-78 element symbol.
    # meeko stores partial charges in 71-76; PyMOL then calls every residue incomplete and the cartoon breaks.
    out.append(line.rstrip("\r\n")[:70].ljust(76) + el.rjust(2))
if do_sort:
    def key(l):
        try:
            num = int(l[22:26])
        except ValueError:
            num = 0
        return (l[21], num, l[26])
    out.sort(key=key)         # stable sort: atom order within a residue is preserved.
    grouped, last = [], None
    for l in out:
        ch = l[21]
        if last is not None and ch != last:
            grouped.append("TER")
        grouped.append(l)
        last = ch
    out = grouped + ["TER"]
with open(dst, "w", newline="\n") as f:
    f.write("\n".join(out) + "\nEND\n")
print("cleaned %s -> %s: %d atoms%s" % (src, dst, sum(1 for l in out if l.startswith(("ATOM", "HETATM"))),
                                        " (sorted by residue)" if do_sort else ""), flush=True)
