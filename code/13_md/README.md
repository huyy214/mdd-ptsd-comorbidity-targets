# 13_md

Molecular dynamics simulations of the two SLC12A5 complexes (Methods 2.11, Results 3.8,
Fig 5F to 5K): delta-cadinene @ SLC12A5 and (+)-limonene @ SLC12A5 (PDB 9RNJ chain A).

Protocol (identical for both systems): AMBER14SB protein, GAFF2 ligand parameters from ACPYPE
with AM1-BCC charges, TIP3P water, Na+/Cl- neutralisation, 2 fs step, 310 K, 1 bar, PME,
LINCS; the C-alpha atoms are restrained with 1000 kJ mol-1 nm-2 for the whole 50 ns.

## setup/

| File | Content |
|---|---|
| `em.mdp` / `nvt.mdp` / `npt.mdp` / `md.mdp` | the four parameter files shared by both systems |
| `ions.mdp` | ion placement |
| `merge_ligand.py` | merge the ACPYPE ligand into the protein topology; `python merge_ligand.py prot.gro lig.gro topol.top lig.itp out.gro out.top` |
| `run_prod.sh` | delta-cadinene: grompp + 50 ns mdrun; `bash run_prod.sh [nsteps]` (default 25,000,000 steps = 50 ns) |
| `lim_prep.sh` | (+)-limonene: stage the inputs on WSL-native storage (`~/md_run_lim`) |
| `lim_stage.sh` | (+)-limonene: one equilibration stage per call, `bash lim_stage.sh em\|nvt\|npt` |
| `lim_prod.sh` | (+)-limonene: 50 ns production run, restarts from `md.cpt` after any interruption; launch detached (`setsid nohup bash lim_prod.sh ...`) |

The run scripts read the MD data root from the environment variable `MD_DATA`
(default `$HOME/md_data`), with the sub-folders `01_delta-cadinene/` and `02_limonene/`.
Long runs live on WSL-native storage; an external drive must not carry a running job.

## analysis/

| File | Content |
|---|---|
| `extract.sh` | pull PBC-corrected protein and ligand trajectories and key frames from `md.xtc`; `bash extract.sh [system_dir]` (WSL, GROMACS on PATH) |
| `analyze.py` | per-frame metrics: ligand internal RMSD, distance to the docking pocket, minimum distance to the protein, residue contacts; writes `out/frames.tsv`, `out/phases.tsv`, `out/summary.json`, `out/residue_contacts.tsv`; run in the extract work directory, `python analyze.py [contact_cutoff_nm]` |
| `pocket_check.py` / `pocket_check2.py` | independent pocket-distance checks from the coordinate files |
| `lim_ligcheck.py` | compare two ligand coordinate files; `python lim_ligcheck.py a.pdb b.pdb` |

Note: `phases.tsv` of the (+)-limonene system was curated by hand, because the automatic
segmentation of `analyze.py` misreads the shuttling trajectory (the ligand returns to the
docking site at the end of the run).

Trajectories and other large outputs are not redistributed with this repository.
