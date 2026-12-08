# 11_cheminformatics: Descriptors and BBB prediction

Paper: 3.6, Tables S12, S13. Data of record: `data/11_cheminformatics`.

Descriptors recomputed on 2026-12-08 with RDKit (`code/11_cheminformatics/01_compute_descriptors.py`):
MW (average), WLOGP (Wildman-Crippen, the SwissADME definition), TPSA, H-bond donors and
acceptors, rotatable bonds, and the BOILED-Egg call (TPSA < 79 A^2 and 0.4 <= logP <= 6.0).
56 of 56 checks MATCH Table S13; all 8 compounds classify as BBB permeant, as printed in
the paper. The SwissADME batch query is ported (02); its archived 2026-11-28 result is
committed in `data/11_cheminformatics/`.
