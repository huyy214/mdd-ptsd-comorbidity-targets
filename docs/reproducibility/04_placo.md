# 04_placo: PLACO+ pleiotropy

Paper: 3.2, Table S3, Fig 3B, Fig S1. Data of record: `data/04_placo`.

Input preparation re-run on 2026-12-08: intersection 6,384,998 variants, kept 6,272,634
(= the paper), palindromic removed 94,974, extreme (Z^2 > 80) removed 0. PLACO+ v0.2.0
re-run started on 2026-12-08 (deterministic numerical integration; the only random number in the
script feeds a timing benchmark). Result of the re-run: tested 6,272,634 variants, 1,985 significant (P < 5e-8) on 11 chromosomes, lambdaGC = 0.914, rsid overlap with the archived list 1,985 of 1,985 - see `data/04_placo/placo_rerun_check.md`. The archived significant-variant list
is committed in `data/04_placo` as the data of record (decision of the author).
