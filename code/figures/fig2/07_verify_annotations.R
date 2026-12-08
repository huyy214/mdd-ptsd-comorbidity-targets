# =====================================================================
# Fig 2 - check of the annotation values against Supplementary Table S2.
# The six annotation blocks are rebuilt here with the formulas of
# 06_fig2_panels.R from the committed tables and compared with the values
# printed in Table S2 B (bivariate genetic correlation) of the manuscript.
# The BH q values of the intercepts are not printed in the table (footnote b:
# nominal P only); they are recomputed here from the P values of the table.
# This script only reads and compares; it changes no figure.
# Inputs : data/figures/fig2/ldsc_log_estimates.tsv, ldsc_binned_scatter.tsv
# Outputs: results/figures/fig2/fig2_annotation_check.tsv (and the same lines on the console)
# Run from this folder:  Rscript 07_verify_annotations.R
# =====================================================================
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

invisible(data.table::setDTthreads(1))                # single-threaded run
OUT  <- file.path(REPO, "results", "figures", STEP)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DATA <- file.path(REPO, "data", "figures", STEP)       # committed figure source tables

suppressPackageStartupMessages(library(data.table))

est  <- fread(file.path(DATA, "ldsc_log_estimates.tsv"))
bins <- fread(file.path(DATA, "ldsc_binned_scatter.tsv"))
stopifnot(nrow(est) == 6, nrow(bins) == 600)

# ---- exactly as in 06_fig2_panels.R ----
est[, p_int := 2 * pnorm(-abs(gcov_int / gcov_int_se))]
est[, q_rg  := p.adjust(p,     "BH")]
est[, q_int := p.adjust(p_int, "BH")]
qtxt <- function(q) {
  if (q == 0) return("> 300**")
  v <- sprintf("%.1f", -log10(q))
  star <- if (q < 0.01) "**" else if (q < 0.05) "*" else " ns"
  paste0("= ", v, star)
}
want <- list(c("MDD", "PTSD"), c("MDD", "AMD"), c("MDD", "CATARACT"),
             c("PTSD", "AMD"), c("PTSD", "CATARACT"), c("AMD", "CATARACT"))
disp <- c(MDD = "MDD", PTSD = "PTSD", AMD = "AMD", CATARACT = "Cataract")

# ---- Table S2 B as printed in the supplementary material ----
s2 <- data.table(
  panel = LETTERS[1:6],
  rg     = c("0.847", "-0.035", "0.100", "-0.023", "0.171", "0.016"),
  se     = c("0.020", "0.018", "0.032", "0.018", "0.034", "0.025"),
  z      = c("43.29", "-1.93", "3.14", "-1.26", "5.01", "0.62"),
  p      = c("<1e-300", "0.053", "0.002", "0.206", "5.3e-07", "0.534"),
  q_rg   = c("<1e-300", "0.080", "0.003", "0.247", "1.6e-06", "0.534"),
  int    = c("0.088", "0.006", "0.017", "0.003", "0.004", "-0.004"),
  int_se = c("0.008", "0.003", "0.005", "0.003", "0.005", "0.003"),
  p_int  = c("5.8e-28", "0.029", "0.001", "0.352", "0.360", "0.155"))

fmt_p <- function(p) {                       # number format of Table S2
  if (p == 0) return("<1e-300")
  if (p >= 1e-4) return(sprintf("%.3f", p))
  sprintf("%.1e", p)
}
lg <- function(q) if (q == 0) "> 300" else sprintf("%.1f", -log10(q))

# BH q of the intercepts recomputed from the P values printed in the table
tab_p_int <- as.numeric(sub("^<", "0", s2$p_int))
o <- order(tab_p_int); tab_q_int <- numeric(6)
tab_q_int[o] <- p.adjust(tab_p_int[o], "BH")

rep <- list()
add <- function(panel, item, figure, table, status) {
  rep[[length(rep) + 1]] <<- data.table(panel = panel, item = item, figure = figure,
                                        table = table, status = status)
}
ok <- function(a, b) if (identical(a, b)) "MATCH" else "MISMATCH"

for (i in 1:6) {
  a <- want[[i]]; pn <- LETTERS[i]
  e <- est[p1 == a[1] & p2 == a[2]]
  s <- s2[panel == pn]
  add(pn, "trait pair", sprintf("%s x %s", disp[a[1]], disp[a[2]]), "caption of Fig 2", "INFO")
  add(pn, "annotation (4 lines, as drawn)",
      sprintf("rg = %.3f (SE %.3f) | -log10(q) %s | int. = %.3f (SE %.3f) | -log10(q) %s",
              e$rg, e$se, qtxt(e$q_rg), e$gcov_int, e$gcov_int_se, qtxt(e$q_int)),
      "Table S2 B", "INFO")
  add(pn, "rg", sprintf("%.3f", e$rg), s$rg, ok(sprintf("%.3f", e$rg), s$rg))
  add(pn, "SE of rg", sprintf("%.3f", e$se), s$se, ok(sprintf("%.3f", e$se), s$se))
  add(pn, "Z", sprintf("%.2f", e$z), s$z, ok(sprintf("%.2f", e$z), s$z))
  add(pn, "P of rg", fmt_p(e$p), s$p, ok(fmt_p(e$p), s$p))
  add(pn, "-log10(BH q) of rg drawn in the panel", lg(e$q_rg),
      sprintf("%s  (table prints q = %s)", lg(as.numeric(sub("^<", "0", s$q_rg))), s$q_rg),
      ok(lg(e$q_rg), lg(as.numeric(sub("^<", "0", s$q_rg)))))
  add(pn, "genetic covariance intercept", sprintf("%.3f", e$gcov_int), s$int,
      ok(sprintf("%.3f", e$gcov_int), s$int))
  add(pn, "SE of the intercept", sprintf("%.3f", e$gcov_int_se), s$int_se,
      ok(sprintf("%.3f", e$gcov_int_se), s$int_se))
  add(pn, "P of the intercept", fmt_p(e$p_int), s$p_int, ok(fmt_p(e$p_int), s$p_int))
  add(pn, "-log10(BH q) of the intercept drawn in the panel", lg(e$q_int),
      sprintf("%s  (BH over the six P values of the table)", lg(tab_q_int[i])),
      ok(lg(e$q_int), lg(tab_q_int[i])))
  n <- nrow(bins[p1 == a[1] & p2 == a[2] & ldscore <= 100])
  add(pn, "bins drawn (LD score <= 100)", as.character(n), "99 of 100 (footnote of Table S2)",
      ok(as.character(n), "99"))
}
rep <- rbindlist(rep)
fwrite(rep, file.path(OUT, "fig2_annotation_check.tsv"), sep = "\t")
print(rep[, .(status = .N), by = status])
for (i in seq_len(nrow(rep))) cat(sprintf("%s  %-42s %-8s %-52s %s\n", rep$panel[i], rep$item[i], rep$status[i],
                                          rep$figure[i], rep$table[i]))
bad <- rep[status == "MISMATCH"]
if (nrow(bad)) quit(status = 1)
cat("Fig 2: all annotation values agree with Table S2\n")
