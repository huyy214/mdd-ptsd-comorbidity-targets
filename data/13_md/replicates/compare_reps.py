# -*- coding: utf-8 -*-
"""
compare_reps.py - the three MD replicates side by side (2026-12-23). Read-only.
  replicate 1 = analysis/        and fig/struct/
  replicate 2 = analysis_rep2/   and fig/struct_rep2/
  replicate 3 = analysis_rep3/   and fig/struct_rep3/
Per ligand and replicate: dissociation (minimum heavy-atom distance ligand-protein), backbone RMSD, ligand pose
(centroid shift, RMSD to the docked pose, pocket-1 rule), residues in contact with the ligand in at least half of the
frames of 10-50 ns, the contacts and hydrogen bonds of the last frame, the hydrogen bonds of the hydroxyl
(delta-Cadinol), thermostat and density; then what the three replicates have in common.
At the end every structures folder is checked against the last frame of its own replicate.
Usage: "D:/ana/python.exe" compare_reps.py > "rep1_rep2_rep3_对比数字.txt"
"""
import os
import re
import sys

import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding='utf-8', errors='replace')
ROOT = r'C:\gpa_run\repo_work\md_b3glct'
RAW = 'F:/研究生相关数据和资料/朱老师/香榧假种皮精油20261112/MD数据_B3GLCT_20261220'
REPS = (('replicate 1', 'analysis', 'fig/struct', ''), ('replicate 2', 'analysis_rep2', 'fig/struct_rep2', '_rep2'),
        ('replicate 3', 'analysis_rep3', 'fig/struct_rep3', '_rep3'))
SHORT = {r[0]: 'rep%d' % (i + 1) for i, r in enumerate(REPS)}
LIGS = (('limonene', 10), ('dcadinol', 16))


def read_pdb_heavy(path):
    rows = []
    for l in open(path):
        if l.startswith(('ATOM', 'HETATM')) and l[76:78].strip() != 'H':
            rows.append((l[17:20].strip(), int(l[22:26]), [float(l[30:38]), float(l[38:46]), float(l[46:54])]))
    return rows


def last_frame_contacts(rep, name, cutoff_A=5.0):
    prot = read_pdb_heavy(os.path.join(ROOT, rep, name, 'final_prot.pdb'))
    lig = read_pdb_heavy(os.path.join(ROOT, rep, name, 'final_lig.pdb'))
    L = np.array([x[2] for x in lig])
    by_res = {}
    for resn, resi, xyz in prot:
        d = np.sqrt(((L - np.array(xyz)) ** 2).sum(1)).min()
        k = '%s%d' % (resn.capitalize(), resi)
        if k not in by_res or d < by_res[k]:
            by_res[k] = float(d)
    return {k: round(v, 2) for k, v in by_res.items() if v <= cutoff_A}


def outside_spans(ip):
    """continuous spans outside pocket 1: (start ns, end ns, number of frames)"""
    t = ip['t_ns'].to_numpy()
    out = ip['in_pocket1'].to_numpy() == 0
    spans, start = [], None
    for i, o in enumerate(out):
        if o and start is None:
            start = i
        if start is not None and (not o or i == len(out) - 1):
            end = i if not o else i + 1
            spans.append((float(t[start]), float(t[end - 1]), end - start))
            start = None
    return spans


def left_for_good(ip):
    """time from which the ligand never returns into pocket 1 (None: it is inside in the last frame)"""
    idx = np.where(ip['in_pocket1'].to_numpy() == 1)[0]
    if len(idx) == 0:
        return float(ip['t_ns'].iloc[0])
    last = int(idx[-1])
    return None if last == len(ip) - 1 else float(ip['t_ns'].iloc[last + 1])


def production_seed(name, suffix):
    """ld-seed of the production run, read from mdout.mdp of the copy on F:"""
    try:
        for l in open(os.path.join(RAW, name + suffix, 'mdout.mdp'), encoding='utf-8', errors='replace'):
            if l.startswith('ld-seed'):
                return int(l.split('=')[1])
    except OSError:
        return None
    return None


def docking_frame(path, view):
    """heavy atoms of a structure file of snapshots.py back in the frame of the docking (X = R.T @ Y + com)"""
    com = [float(v) for v in re.search(r'mass \(frame of the docking, A\):\s*([-\d. ]+)', view).group(1).split()]
    rot = [[float(v) for v in re.search(r'\b%s =\s*([-\d. ]+)' % a, view).group(1).split()] for a in 'xyz']
    out = []
    for l in open(path):
        # the files of snapshots.py carry no element column: a hydrogen is an atom whose name starts with H
        if l.startswith(('ATOM', 'HETATM')) and not l[12:16].strip().startswith('H'):
            p = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
            out.append([sum(p[k] * rot[k][i] for k in range(3)) + com[i] for i in range(3)])
    return np.array(out)


def contact_occupancy(cm, lo=10.0):
    """fraction of the frames from <lo> ns on in which each residue is within 0.5 nm of the ligand"""
    m = cm[cm.index >= lo]
    return (m > 0).mean(0)


def by_count(dicts):
    """residues by the number of replicates in which they occur"""
    keys = sorted(set().union(*dicts))
    return {n: [k for k in keys if sum(k in d for d in dicts) == n] for n in (3, 2, 1)}


out = []


def P(s=''):
    out.append(s)
    print(s)


for name, n_heavy in LIGS:
    P('================ %s' % name)
    data, occ, last, shift_last = {}, {}, {}, {}
    for label, rep, sdir, suffix in REPS:
        d = os.path.join(ROOT, rep, name)
        fr = pd.read_csv(os.path.join(d, 'frames.tsv'), sep='\t')
        ip = pd.read_csv(os.path.join(d, 'in_pocket.tsv'), sep='\t')
        cm = pd.read_csv(os.path.join(d, 'contact_matrix_0.50.tsv'), sep='\t').set_index('t_ns')
        en = pd.read_csv(os.path.join(d, 'energy.xvg'), sep=r'\s+', comment='#', skiprows=27, header=None)
        # the energies are stored every 10 ps (5001 rows: time, potential, temperature, pressure, density), the
        # trajectory every 100 ps
        assert len(fr) == 501 and len(ip) == 501 and len(cm) == 501 and len(en) == 5001 and en.shape[1] == 5, (
            label, len(fr), len(ip), len(cm), len(en), en.shape[1])
        assert np.allclose(fr['t_ns'], ip['t_ns']) and np.allclose(cm.index, ip['t_ns']), label
        temp, dens = float(en.iloc[:, 2].mean()), float(en.iloc[:, 4].mean())
        assert 300 < temp < 320 and 990 < dens < 1010, (label, temp, dens)
        w10 = fr['t_ns'] >= 10
        ip10 = ip[ip['t_ns'] >= 10]
        data[label] = (fr, ip, cm)
        occ[label] = contact_occupancy(cm)
        last[label] = last_frame_contacts(rep, name)
        lfg = left_for_good(ip)
        P('--- %s (production ld-seed %s)' % (label, production_seed(name, suffix)))
        P('  minimum ligand-protein heavy distance: all frames %.4f-%.4f nm (mean %.4f) | 10-50 ns %.4f-%.4f nm (mean %.4f)' % (
            fr['min_dist_to_protein_nm'].min(), fr['min_dist_to_protein_nm'].max(), fr['min_dist_to_protein_nm'].mean(),
            fr.loc[w10, 'min_dist_to_protein_nm'].min(), fr.loc[w10, 'min_dist_to_protein_nm'].max(), fr.loc[w10, 'min_dist_to_protein_nm'].mean()))
        P('  backbone RMSD: mean %.4f nm (10-50 ns %.4f), max %.4f nm | ligand internal RMSD: mean %.4f, max %.4f nm | residues within 0.5 nm of the ligand (10-50 ns): %d-%d, mean %.1f' % (
            fr['rmsd_backbone_nm'].mean(), fr.loc[w10, 'rmsd_backbone_nm'].mean(), fr['rmsd_backbone_nm'].max(),
            fr['lig_rmsd_internal_nm'].mean(), fr['lig_rmsd_internal_nm'].max(),
            int(fr.loc[w10, 'n_res_contacts_0.50'].min()), int(fr.loc[w10, 'n_res_contacts_0.50'].max()), fr.loc[w10, 'n_res_contacts_0.50'].mean()))
        P('  in pocket 1: all %d/501 (%.1f%%), 10-50 ns %d/401 (%.1f%%), last frame %s | heavy atoms in pocket 1 (10-50 ns): %d-%d of %d, mean %.1f | left for good at %s' % (
            ip['in_pocket1'].sum(), 100 * ip['in_pocket1'].mean(), ip10['in_pocket1'].sum(), 100 * ip10['in_pocket1'].mean(),
            'YES (%d of %d heavy atoms)' % (ip['n_heavy_in_pocket1'].iloc[-1], n_heavy) if ip['in_pocket1'].iloc[-1] == 1 else 'NO (%d of %d heavy atoms)' % (ip['n_heavy_in_pocket1'].iloc[-1], n_heavy),
            ip10['n_heavy_in_pocket1'].min(), ip10['n_heavy_in_pocket1'].max(), n_heavy, ip10['n_heavy_in_pocket1'].mean(),
            '%.1f ns' % lfg if lfg is not None else 'never (inside in the last frame)'))
        spans = outside_spans(ip)
        P('  outside pocket 1: %d frames in %d spans; longest (ns): %s' % (
            int((ip['in_pocket1'] == 0).sum()), len(spans), ', '.join('%.1f-%.1f(%d)' % s for s in sorted(spans, key=lambda s: -s[2])[:6]) or '-'))
        P('  centroid shift from the docked pose (10-50 ns): mean %.2f A, max %.2f A | ligand RMSD to the docked pose: mean %.2f A, max %.2f A | centroid to the pocket 1 centre: mean %.2f A, max %.2f A' % (
            ip10['ligand_centroid_displacement_from_docked_pose_A'].mean(), ip10['ligand_centroid_displacement_from_docked_pose_A'].max(),
            ip10['ligand_rmsd_to_docked_pose_A'].mean(), ip10['ligand_rmsd_to_docked_pose_A'].max(),
            ip10['ligand_centroid_to_pocket1_centroid_A'].mean(), ip10['ligand_centroid_to_pocket1_centroid_A'].max()))
        shift_last[label] = float(ip['ligand_centroid_displacement_from_docked_pose_A'].iloc[-1])
        P('  last frame (50 ns): shift %.2f A, RMSD %.2f A, minimum distance to the protein %.4f nm | temperature %.2f K, density %.1f kg/m3' % (
            shift_last[label], ip['ligand_rmsd_to_docked_pose_A'].iloc[-1], fr['min_dist_to_protein_nm'].iloc[-1], temp, dens))
        o = occ[label]
        P('  residues within 0.5 nm of the ligand in >= 50%% of the frames of 10-50 ns (%d): %s' % (
            int((o >= 0.5).sum()), ' '.join('%s(%.2f)' % (k, v) for k, v in o[o >= 0.5].sort_values(ascending=False).items())))
        P('  last-frame contacts < 0.5 nm (%d): %s' % (
            len(last[label]), ' '.join('%s(%.2f)' % (k, v) for k, v in sorted(last[label].items(), key=lambda kv: kv[1]))))
        hp = os.path.join(d, 'hbond_pairs.tsv')
        if os.path.exists(hp):
            pairs = pd.read_csv(hp, sep='\t')
            lf = pairs[np.isclose(pairs['t_ns'], 50.0)]
            P('  last-frame hydrogen bonds to the protein (%d): %s' % (
                len(lf), ', '.join('%s %s, O..%s %.2f nm' % ('ligand donates to' if r['donor_side'] == 'ligand' else 'ligand accepts from',
                                                           r['protein_atom'], r['protein_atom'], r['distance_nm']) for _, r in lf.iterrows()) or '-'))

    r1, r2, r3 = (REPS[i][0] for i in range(3))
    f1, i1, _ = data[r1]
    f2, i2, _ = data[r2]
    f3, i3, _ = data[r3]
    ins = np.array([i1['in_pocket1'], i2['in_pocket1'], i3['in_pocket1']]).astype(bool)
    ins10 = ins[:, i1['t_ns'].to_numpy() >= 10]
    P('=== the three replicates together')
    P('  production ld-seed: %s' % ' / '.join(str(production_seed(name, r[3])) for r in REPS))
    P('  in pocket 1 (share of the frames): %.1f%% / %.1f%% / %.1f%% | 10-50 ns: %.1f%% / %.1f%% / %.1f%%' % (
        100 * ins.mean(1)[0], 100 * ins.mean(1)[1], 100 * ins.mean(1)[2],
        100 * ins10.mean(1)[0], 100 * ins10.mean(1)[1], 100 * ins10.mean(1)[2]))
    P('  per frame, in pocket 1 in the three replicates: %d frames, in none: %d, in one or two: %d | 10-50 ns: %d / %d / %d' % (
        ins.all(0).sum(), (~ins).all(0).sum(), (ins.any(0) & ~ins.all(0)).sum(), ins10.all(0).sum(), (~ins10).all(0).sum(),
        (ins10.any(0) & ~ins10.all(0)).sum()))
    P('  backbone RMSD (mean): %s nm | 10-50 ns: %s nm' % (
        ' / '.join('%.2f' % data[r[0]][0]['rmsd_backbone_nm'].mean() for r in REPS),
        ' / '.join('%.2f' % data[r[0]][0].loc[data[r[0]][0]['t_ns'] >= 10, 'rmsd_backbone_nm'].mean() for r in REPS)))
    md = np.concatenate([data[r[0]][0]['min_dist_to_protein_nm'].to_numpy() for r in REPS])
    P('  minimum ligand-protein heavy distance over the 1503 frames: %.4f-%.4f nm' % (md.min(), md.max()))
    for col, lab in (('ligand_centroid_displacement_from_docked_pose_A', 'centroid shift from the docked pose'),
                     ('ligand_rmsd_to_docked_pose_A', 'ligand RMSD to the docked pose'),
                     ('ligand_centroid_to_pocket1_centroid_A', 'centroid to the pocket 1 centre')):
        a = [data[r[0]][1] for r in REPS]
        P('  %s: mean over 10-50 ns %s A | largest over the run %s A' % (
            lab, ' / '.join('%.2f' % x.loc[x['t_ns'] >= 10, col].mean() for x in a),
            ' / '.join('%.2f' % x[col].max() for x in a)))

    def level(dicts, k):
        return ' '.join('%s(%s)' % (key, '/'.join('%.2f' % d[key] if key in d else '-' for d in dicts)) for key in k)

    b = by_count([last[r[0]] for r in REPS])
    P('=== last-frame (50 ns) contacts < 0.5 nm: %s | in the three replicates (%d): %s | in two (%d): %s | in one replicate only: %d' % (
        ' / '.join('%d' % len(last[r[0]]) for r in REPS), len(b[3]), level([last[r[0]] for r in REPS], b[3]),
        len(b[2]), level([last[r[0]] for r in REPS], b[2]), len(b[1])))
    for r in REPS:
        label = r[0]
        only = sorted(set(last[r[0]]) - set(last[REPS[(REPS.index(r) + 1) % 3][0]]) - set(last[REPS[(REPS.index(r) + 2) % 3][0]]))
        P('    %s only (%d): %s' % (SHORT[label], len(only), ' '.join('%s(%.2f)' % (k, last[label][k]) for k in only)))
    sets = [{k for k, v in occ[r[0]].items() if v >= 0.5} for r in REPS]
    keys = sorted(set().union(*sets))
    P('=== residues within 0.5 nm of the ligand in >= 50%% of the frames of 10-50 ns: %s | in the three (%d): %s | in two (%d): %s' % (
        ' / '.join(str(len(s)) for s in sets), sum(sum(k in s for s in sets) == 3 for k in keys),
        ' '.join(k for k in keys if all(k in s for s in sets)), sum(sum(k in s for s in sets) == 2 for k in keys),
        ' '.join('%s(%s)' % (k, ','.join(SHORT[r[0]] for r in REPS if k in occ[r[0]] and occ[r[0]][k] >= 0.5)) for k in keys if sum(k in s for s in sets) == 2)))

    if name == 'dcadinol':
        P('=== hydrogen bonds of the hydroxyl (gmx hbond-legacy and hbond.py, both give the same count in every frame)')
        for label, rep, sdir, suffix in REPS:
            d = os.path.join(ROOT, rep, name)
            hw = pd.read_csv(os.path.join(d, 'hbwater.tsv'), sep='\t')
            pairs = pd.read_csv(os.path.join(d, 'hbond_pairs.tsv'), sep='\t')
            wins = []
            for lo, hi in ((0, 10), (10, 25), (25, 50)):
                w = hw[(hw['t_ns'] >= lo) & (hw['t_ns'] < hi)]
                wins.append('%d-%d ns %.0f%%/%.0f%%' % (lo, hi, 100 * (w['n_hb_protein'] > 0).mean(), 100 * (w['n_hb_water'] > 0).mean()))
            P('  %s: frames with a hydrogen bond of the hydroxyl to the protein %d/501 (%.1f%%), to water %.1f%% | protein/water by window: %s' % (
                SHORT[label], int((hw['n_hb_protein'] > 0).sum()), 100 * (hw['n_hb_protein'] > 0).mean(),
                100 * (hw['n_hb_water'] > 0).mean(), '; '.join(wins)))
            P('      protein atoms (number of hydrogen bonds in 501 frames): %s | last frame: %s' % (
                ', '.join('%s %d' % (k, v) for k, v in pairs['protein_atom'].value_counts().items()),
                ', '.join('%s %.2f nm' % (r['protein_atom'], r['distance_nm']) for _, r in pairs[np.isclose(pairs['t_ns'], 50.0)].iterrows()) or '-'))

    # the structures of the pictures: lig_050.0.pdb of every folder against the docked pose, in the frame of the docking
    P('=== check of the structures folders: centroid shift of the ligand in lig_050.0.pdb (frame of the docking) against the last frame of each replicate')
    for label, rep, sdir, suffix in REPS:
        sd = os.path.join(ROOT, sdir, name)
        view = open(os.path.join(sd, 'view.txt'), encoding='utf-8').read()
        lig = docking_frame(os.path.join(sd, 'lig_050.0.pdb'), view)
        dock = docking_frame(os.path.join(sd, 'docked_pose.pdb'), view)
        assert len(lig) == n_heavy == len(dock), (label, len(lig))
        s = float(np.linalg.norm(lig.mean(0) - dock.mean(0)))
        hit = [SHORT[r[0]] for r in REPS if abs(shift_last[r[0]] - s) < 0.05]
        P('  %s (%s/%s): %.2f A | last frames of the replicates: %s | identical with: %s' % (
            label, sdir, name, s, ' / '.join('%.2f' % shift_last[r[0]] for r in REPS), ', '.join(hit) or 'none'))

out_path = os.path.join(ROOT, 'analysis_rep3', 'rep1_rep2_rep3_对比数字.txt')
open(out_path, 'w', encoding='utf-8', newline='\n').write('\n'.join(out) + '\n')
print('\nwritten: %s' % out_path)
