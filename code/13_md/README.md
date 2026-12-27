# 13_md

Molecular dynamics of the two **B3GLCT pocket-1 complexes** (Methods 2.10; Results 3.6/3.7;
Figure 6; Supplementary Figs S3–S5; Table S26): (+)-limonene @ B3GLCT and δ-cadinol @ B3GLCT
(PDB 12EM, chain A; the structure used for docking, with five missing residues rebuilt).

Protocol (identical for the three replicates of each system):

| Item | Setting |
|---|---|
| Stages | energy minimization, NVT 50 ps, NPT 50 ps, production 50 ns |
| Force field | AMBER14SB protein, GAFF2 ligand (ACPYPE, AM1-BCC charges), TIP3P water |
| Water/ions | ~20,000 waters, 0.15 mol/L NaCl |
| T/P coupling | 310 K (V-rescale), 1 bar (C-rescale) |
| Step | 2 fs, PME electrostatics, LINCS constraints |
| Restraints | protein C-alpha, 1000 kJ/mol/nm², minimization/NVT/NPT only; production unrestrained |
| Output | trajectory frame every 100 ps (501 frames), energy/log every 10 ps |
| Replicates | three per system, differing only in the random seed |

Starting coordinates are the docking poses of data/12_docking (δ-cadinol: lowest docking score in
pocket 1; (+)-limonene: most abundant component). The run packages (mdp files, topologies, seed
scripts) and the trajectories are archived on the author's workstation; the committed per-frame
analysis of replicate 1 is under `data/13_md/dcadinol` and `data/13_md/limonene`, and the
three-replicate comparison scripts are under `data/13_md/replicates`.

The SLC12A5-complex simulations of the first-pass analysis (former Methods 2.11 / Results 3.8 /
Fig 5F–5K) were removed on 2026-12-27 and are not part of the current manuscript.
