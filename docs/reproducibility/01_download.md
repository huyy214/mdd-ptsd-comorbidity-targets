# 01_download: Data download

Paper: Table S1. Data of record: `data/01_download`.

The download scripts of the four GWAS summary statistics were ported with configurable
URLs and output folder. They were **not re-run** on 2026-12-08: the four files total about 1.5 GB and
the archived copies are the ones every downstream step uses (see `data/` of the other steps).
URLs of the four sources were verified as reachable when the checklist of the submission
package was assembled. Note: the AMD file name on disk carries a typo (`GCST0107323`);
the correct GWAS Catalog accession is **GCST010723** (verified through the GWAS Catalog v2
API: 14,034 European cases, 91,214 controls, matching Table S1).
