# 11_cheminformatics

Physicochemical descriptors of the eight major compounds of the *Torreya grandis* aril
essential oil and their blood-brain-barrier classification (Methods 2.9, Results 3.6,
Table S12 and Table S13 of the paper).

## Inputs (committed)

| File | Content |
|---|---|
| `../../data/11_cheminformatics/S12_gcms_compounds.tsv` | the 49 GC-MS compounds (Table S12), transcribed from the instrument report of the paper |
| `../../data/11_cheminformatics/S13_compound_properties_bbb.tsv` | the 8 major compounds with MW, WLOGP, TPSA, H-bond counts, rotatable bonds, BOILED-Egg call (Table S13), plus PubChem CID, CAS and SMILES |
| `../../data/11_cheminformatics/swissadme_web_result_20261128.tsv` | archived SwissADME web result of 2026-11-28 (BBB and P-glycoprotein columns) |

## Scripts

| Script | What it does | Command |
|---|---|---|
| `01_compute_descriptors.py` | recomputes MW, WLOGP (Wildman-Crippen, the same definition SwissADME uses), TPSA, donors, acceptors and rotatable bonds with RDKit and re-applies the published BOILED-Egg thresholds (TPSA < 79 A^2 and 0.4 <= logP <= 6.0); compares every value with Table S13 | `D:/ana/python.exe 01_compute_descriptors.py` |
| `02_swissadme_batch.py` | batch query of https://www.swissadme.ch by POSTing the `smiles` field; parses WLOGP, TPSA, BBB and P-glycoprotein per molecule. Optional (slow); the archived 2026-11-28 result is committed | `python 02_swissadme_batch.py [proxy_host:port]` |

## Expected output

`results/11_cheminformatics/descriptors_rerun.tsv` and `comparison_with_s13.tsv`.
All descriptors of the 8 compounds and the BOILED-Egg call (8 of 8 permeant) must match
Table S13. Paper values: MW 136.2 to 222.4, WLOGP 2.69 to 4.89, TPSA at most 20.2 A^2.

## Notes

* RDKit version: the paper cites v2024.09; the re-run used the installed 2026.03.6.
  The Wildman-Crippen logP and TPSA implementations are unchanged between these versions
  and every recomputed value matches Table S13, so the version difference does not affect
  any reported number.
* The GC-MS relative contents (Table S12) come from the instrument; no raw chromatograms
  are redistributed.
