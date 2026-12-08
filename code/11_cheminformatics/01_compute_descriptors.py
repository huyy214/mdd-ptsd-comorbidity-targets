# =====================================================================
# Step 11_cheminformatics (repository port, 2026-12-08)
# Recompute the physicochemical descriptors of the 8 major oil compounds
# with RDKit and re-apply the published BOILED-Egg thresholds, then compare
# with Table S13 (data/11_cheminformatics/S13_compound_properties_bbb.tsv).
# Original basis: the archived table of 2026-11-28 in the project folder
# (辅助数据/SwissADME_8成分_20261128), whose WLOGP values are the
# Wildman-Crippen logP that both RDKit (Crippen.MolLogP) and SwissADME use.
# Descriptors: MW, WLOGP, TPSA, H-bond donors/acceptors, rotatable bonds.
# BOILED-Egg (published thresholds, Daina & Zoete ChemMedChem 2016):
#   BBB permeant when TPSA < 79 A^2 AND 0.4 <= logP <= 6.0.
# Run with an interpreter that has RDKit, from this folder:
#   D:/ana/python.exe 01_compute_descriptors.py
# Output: results/11_cheminformatics/descriptors_rerun.tsv and
#         results/11_cheminformatics/comparison_with_s13.tsv
# Paper: Methods 2.9, Results 3.6, Table S13
# =====================================================================
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
while not os.path.exists(os.path.join(_here, '_common', 'repo_config.py')):
    _here = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_here, '_common'))
from repo_config import REPO, OUT, STEP

from rdkit import Chem
from rdkit.Chem import Crippen
from rdkit.Chem import Descriptors
from rdkit.Chem import rdMolDescriptors as rdmd

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

S13 = os.path.join(REPO, 'data', '11_cheminformatics', 'S13_compound_properties_bbb.tsv')
rows = [ln.split('\t') for ln in open(S13, encoding='utf-8').read().splitlines() if ln.strip()]
hdr, data = rows[0], rows[1:]

rerun = ['compound\tMW\tWLOGP\tTPSA_A2\tHBD\tHBA\trotatable_bonds\tPSA_pass\tlogP_pass\tBBB_permeant']
cmp_rows = ['compound\tdescriptor\tS13\tRDKit rerun\tabs diff\tstatus']
n_ok = n_bad = 0
for r in data:
    name = r[0]
    mol = Chem.MolFromSmiles(r[hdr.index('SMILES')])
    assert mol is not None, name
    mw = Descriptors.MolWt(mol)          # average molecular weight, the value SwissADME reports
    wlogp = Crippen.MolLogP(mol)
    tpsa = rdmd.CalcTPSA(mol)
    hbd = rdmd.CalcNumHBD(mol)
    hba = rdmd.CalcNumHBA(mol)
    rot = rdmd.CalcNumRotatableBonds(mol)
    psa_pass = tpsa < 79
    logp_pass = 0.4 <= wlogp <= 6.0
    bbb = psa_pass and logp_pass
    rerun.append('%.3f\t%.2f\t%.2f\t%d\t%d\t%d\t%s\t%s\t%s' % (mw, wlogp, tpsa, hbd, hba, rot,
                'Yes' if psa_pass else 'No', 'Yes' if logp_pass else 'No',
                'Permeant (high probability)' if bbb else 'Not permeant'))
    rerun[-1] = name + '\t' + rerun[-1]
    # compare with S13 (MW tolerance 0.15 for exact vs average mass, others 0.01/0.1)
    for label, paper_v, rerun_v, tol in (
            ('MW', float(r[hdr.index('MW')]), mw, 0.05),
            ('WLOGP', float(r[hdr.index('WLOGP')]), wlogp, 0.005),
            ('TPSA', float(r[hdr.index('TPSA_A2')]), tpsa, 0.05),
            ('HBD', int(r[hdr.index('HBD')]), hbd, 0),
            ('HBA', int(r[hdr.index('HBA')]), hba, 0),
            ('rotatable', int(r[hdr.index('rotatable_bonds')]), rot, 0)):
        d = abs(float(paper_v) - float(rerun_v))
        ok = d <= tol
        n_ok += ok
        n_bad += not ok
        cmp_rows.append('%s\t%s\t%s\t%s\t%.4f\t%s' % (name, label, paper_v, ('%.3f' % rerun_v) if isinstance(rerun_v, float) else rerun_v, d, 'MATCH' if ok else 'MISMATCH'))
    p_pass = r[hdr.index('BBB_permeant')].startswith('Permeant')
    cmp_rows.append('%s\tBBB call\t%s\t%s\t-\t%s' % (name, r[hdr.index('BBB_permeant')],
                   'Permeant' if bbb else 'Not permeant', 'MATCH' if p_pass == bbb else 'MISMATCH'))
    n_ok += p_pass == bbb
    n_bad += p_pass != bbb

os.makedirs(OUT, exist_ok=True)
open(os.path.join(OUT, 'descriptors_rerun.tsv'), 'w', encoding='utf-8', newline='\n').write('\n'.join(rerun) + '\n')
open(os.path.join(OUT, 'comparison_with_s13.tsv'), 'w', encoding='utf-8', newline='\n').write('\n'.join(cmp_rows) + '\n')
print('compounds: %d   checks MATCH: %d   MISMATCH: %d' % (len(data), n_ok, n_bad))
bad = [c for c in cmp_rows[1:] if c.endswith('MISMATCH')]
for c in bad:
    print('  ' + c)
