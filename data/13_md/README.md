# data/13_md

Molecular-dynamics analysis outputs underlying **Results 3.6/3.7**, **Figure 6** and **Supplementary
Figures S3–S5** (Methods 2.10).

Systems: B3GLCT (PDB 12EM, chain A; residues 48–480, five missing residues rebuilt — closest atom
13 Å from the pocket, not involved in ligand binding) in pocket 1 (the substrate-binding cleft) with
(+)-limonene (most abundant oil component, 34.27%) and with δ-cadinol (lowest docking score in
pocket 1). **Three independent 50 ns replicates per system** (identical protocol, different random
seeds; the replicate 2/3 run folders are archived on the author's workstation). Neither ligand
dissociated; δ-cadinol stayed in pocket 1 in all three replicates, whereas the (+)-limonene
residence varied among replicates.

| Folder | Content |
|---|---|
| `dcadinol/`, `limonene/` | full per-frame analysis of replicate 1 (501 frames, 0.1 ns spacing): `frames.tsv` (C-alpha/backbone RMSD, ligand internal RMSD and displacement, distance to the docked pocket, contact counts), `in_pocket.tsv` (docking-rule pocket calls per frame), `phases.tsv`, `contact_matrix_0.40/0.50.tsv`, `residue_contacts.tsv`, `hbond.tsv` / `hbond_pairs.tsv` / `hbwater.tsv` (δ-cadinol only; (+)-limonene has no H-bond donor or acceptor atom), `summary.json` |
| `replicates/` | three-replicate comparison behind Figure 6 and Figs S3–S5: `rep1_rep2_rep3_对比数字.txt` (per-replicate min-distance and pocket-residence numbers), `compare_reps.R` / `compare_reps.py` / `compare_reps_by_rep.R` / `compare_reps_si.R` (scripts that produced the traces), `图S3至S5图注草稿.txt` (caption draft for Figs S3–S5) |

Mapping to the manuscript: the Figure 6 distance/displacement traces and the final poses, and the
per-replicate five-metric panels of Figs S3–S5, are produced by the `replicates/` scripts from the
three trajectories; the Table S26 final-frame contact residues and hydrogen bonds come from
`contact_matrix_0.50.tsv` and `hbond_pairs.tsv` (last frame of each replicate).

Trajectories (GROMACS output, tens of GB) are not redistributed; the setup and protocol to
regenerate them are described in `code/13_md/README.md`.

Note: the earlier SLC12A5-complex simulations (former Results 3.8 and Fig 5F–5K of the PLOS-era
draft) were removed on 2026-12-27 and are not part of the current manuscript.
