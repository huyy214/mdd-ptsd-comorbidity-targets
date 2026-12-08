# =====================================================================
# Step 03_ldsc (repository port, 2026-12-08)
# Port of the lines that computed the BH q values of the six trait pairs
# for Fig 2 and Table S2 (original figure script of the project,
# fig/LDSC/Fig2_panels.R, lines 22-24, 2026-11-24):
#   est[, p_int := 2 * pnorm(-abs(gcov_int / gcov_int_se))]
#   est[, q_rg  := p.adjust(p,     "BH")]
#   est[, q_int := p.adjust(p_int, "BH")]
# p            rg P value printed in the LDSC log (0 for MDD x PTSD: below
#              the smallest double, shown as "< 1e-300" in the paper)
# p_int        two-sided P value of the genetic covariance intercept
# q_rg, q_int  Benjamini-Hochberg q values over the six bivariate tests
#              (one family for rg, one family for the intercepts)
# Input : results/03_ldsc/ldsc_log_estimates.tsv (05_parse_ldsc_logs.py)
# Output: results/03_ldsc/ldsc_bh_q.tsv
# Run from this folder:  Rscript 06_bh_q_values.R
# =====================================================================
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")
suppressMessages(library(data.table))

est <- fread(file.path(OUT, "ldsc_log_estimates.tsv"))
stopifnot(nrow(est) == 6)

est[, p_int := 2 * pnorm(-abs(gcov_int / gcov_int_se))]
est[, q_rg  := p.adjust(p,     "BH")]
est[, q_int := p.adjust(p_int, "BH")]

res <- est[, .(p1, p2, rg, se, z, p, p_display, q_rg, gcov_int, gcov_int_se, p_int, q_int)]
fwrite(res, file.path(OUT, "ldsc_bh_q.tsv"), sep = "\t")
print(res[, .(p1, p2, p, p_display, q_rg, p_int, q_int)])
cat("written:", file.path(OUT, "ldsc_bh_q.tsv"), "\n")
