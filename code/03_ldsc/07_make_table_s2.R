# =====================================================================
# Step 03_ldsc: table script (new in the repository port, 2026-12-08).
# Assembles Supplementary Table S2 from the re-run LDSC outputs, in the
# layout and at the precision of the paper:
#   (A) univariate estimates (observed scale). As in the paper, MDD and PTSD
#       are taken from the MDD x PTSD run and AMD and cataract from the
#       AMD x cataract run (each bivariate run also fits two univariate
#       regressions; no separate univariate ldsc.py --h2 run was made).
#   (B) bivariate genetic correlation of the six pairs: rg (SE), Z, P, BH q,
#       genetic covariance intercept (SE), its nominal P, and the
#       significance class at the Bonferroni threshold alpha = 0.05/6 = 0.0083.
# Numbers are formatted with R sprintf, as the table of the paper was. Note
# that two displayed values of Table S2 A are ties at the fourth decimal
# (MDD h2 SE 0.0025, MDD intercept SE 0.0105): sprintf("%.3f") prints them
# as 0.002 and 0.010, other formatters print 0.003 and 0.011.
# Inputs: results/03_ldsc/ldsc_log_estimates.tsv (05_parse_ldsc_logs.py)
#         results/03_ldsc/ldsc_bh_q.tsv       (06_bh_q_values.R)
# Outputs: results/03_ldsc/Table_S2A_univariate_rerun.tsv
#          results/03_ldsc/Table_S2B_bivariate_rerun.tsv
# Run from this folder:  Rscript 07_make_table_s2.R
# =====================================================================
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")
suppressMessages(library(data.table))

ALPHA <- 0.05 / 6                       # Bonferroni threshold for 6 pairs (Methods 2.2)
disp <- c(MDD = "MDD", PTSD = "PTSD", AMD = "AMD", CATARACT = "Cataract")   # names in the paper
f3 <- function(x) sprintf("%.3f", x)
fmt_p <- function(p) if (p == 0) "<1e-300" else if (p >= 0.001) sprintf("%.3f", p) else sprintf("%.1e", p)
stars <- function(q) if (q < 0.01) "**" else if (q < 0.05) "*" else "ns"

est <- fread(file.path(OUT, "ldsc_log_estimates.tsv"))
bh <- fread(file.path(OUT, "ldsc_bh_q.tsv"))
x <- merge(est, bh[, .(p1, p2, p_int, q_rg, q_int)], by = c("p1", "p2"))

# ---------------- (A) univariate estimates
uni_src <- list(MDD = c("MDD", "PTSD", "p1"), PTSD = c("MDD", "PTSD", "p2"),
                AMD = c("AMD", "CATARACT", "p1"), Cataract = c("AMD", "CATARACT", "p2"))
g <- function(e, col, k) e[[paste(col, k, sep = "_")]]
A <- rbindlist(lapply(names(uni_src), function(tr) {
  s <- uni_src[[tr]]
  e <- x[p1 == s[1] & p2 == s[2]]
  k <- s[3]
  data.table(
    trait = tr, source_run = sprintf("rg_%s_x_%s", s[1], s[2]),
    h2_obs = f3(g(e, "h2.obs", k)), h2_obs_se = f3(g(e, "h2.obs.se", k)),
    intercept = f3(g(e, "h2.int", k)), intercept_se = f3(g(e, "h2.int.se", k)),
    mean_chi2 = f3(g(e, "mean.chi2", k)), lambda_GC = f3(g(e, "lambda.gc", k)),
    h2_obs_full = g(e, "h2.obs", k), h2_obs_se_full = g(e, "h2.obs.se", k),
    intercept_full = g(e, "h2.int", k), intercept_se_full = g(e, "h2.int.se", k),
    mean_chi2_full = g(e, "mean.chi2", k), lambda_GC_full = g(e, "lambda.gc", k))
}))
fwrite(A, file.path(OUT, "Table_S2A_univariate_rerun.tsv"), sep = "\t")

# ---------------- (B) bivariate genetic correlation (row order of the paper)
order_b <- list(c("MDD", "PTSD", "main analysis pair"), c("MDD", "AMD", "negative control"),
                c("MDD", "CATARACT", "negative control"), c("PTSD", "AMD", "negative control"),
                c("PTSD", "CATARACT", "negative control"), c("AMD", "CATARACT", "between controls"))
B <- rbindlist(lapply(order_b, function(s) {
  e <- x[p1 == s[1] & p2 == s[2]]
  data.table(
    pair = sprintf("%s x %s", disp[s[1]], disp[s[2]]), p1 = s[1], p2 = s[2],
    rg = f3(e$rg), rg_se = f3(e$se), Z = sprintf("%.2f", e$z),
    P = fmt_p(e$p), BH_q = fmt_p(e$q_rg), BH_stars = stars(e$q_rg),
    gcov_intercept = f3(e$gcov_int), gcov_intercept_se = f3(e$gcov_int_se),
    intercept_P = fmt_p(e$p_int), intercept_BH_q = e$q_int,
    significance = sprintf("%s: %s", s[3], if (e$p < ALPHA) "significant" else "not significant"),
    rg_full = e$rg, rg_se_full = e$se, z_full = e$z, p_full = e$p, q_rg_full = e$q_rg,
    gcov_int_full = e$gcov_int, gcov_int_se_full = e$gcov_int_se, p_int_full = e$p_int,
    bonferroni_alpha = sprintf("%.4f", ALPHA))
}))
fwrite(B, file.path(OUT, "Table_S2B_bivariate_rerun.tsv"), sep = "\t")

cat("== Table S2 (A) univariate estimates, observed scale\n")
print(A[, .(trait, h2_obs, h2_obs_se, intercept, intercept_se, mean_chi2, lambda_GC, source_run)])
cat("== Table S2 (B) bivariate genetic correlation\n")
print(B[, .(pair, rg, rg_se, Z, P, BH_q, BH_stars, gcov_intercept, gcov_intercept_se, intercept_P, significance)])
