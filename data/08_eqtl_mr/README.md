# data/08_eqtl_mr

eQTL-MR results: IVW, weighted median, MR-Egger, Steiger directionality, heterogeneity
(Q), and leave-one-out estimates. `eqtl_mr_full_results.tsv` is the archived run of
2026-11-21 and covers all 11 supported genes (48 rows = 24 gene x region pairs x 2
disease directions). AC110781.3, later verified as a non-coding transcript and excluded
from the paper, contributes 2 rows (Hypothalamus, both directions); the paper scope
(S9 Table, main-text Fig 4C) is the 10 protein-coding genes = 23 pairs = 46 rows. The
archived run underlies the paper; the 2026-12-08 re-run reproduced every IVW value and
the BH column (8 weighted-median P cells differ at the 3rd digit, same significance
calls).

`instrument_f_stats.tsv` / `instrument_f_summary.tsv` (added 2026-12-09, reviewer
response): per-instrument F statistics, F = (beta/se)^2 of the cis-eQTL effect, and
per-pair summaries over the instruments actually used in MR (TwoSampleMR harmonisation
drops variants absent from the merged outcome table; this reproduces the nSNP column of
eqtl_mr_full_results.tsv for every pair). Used-instrument F range 15.1-120.5; the mean
F column of S9 Table comes from instrument_f_summary.tsv (representative regions).
