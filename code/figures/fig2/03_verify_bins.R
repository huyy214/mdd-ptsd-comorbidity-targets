# =====================================================================
# Fig 2 (LDSC), step 3: independent R re-implementation of the binned scatter, compared bin by bin
# Ported from: C:/gpa_run/_verify_bins.R (version of 2026-11-24)
#
# Inputs : results/figures/fig2/ldsc_binned_scatter.tsv (step 2)
#        : <tools.ld_ref>
#        : <tools.ldsc_run_dir>
# Outputs: console only (maximum deviations R versus Python for MDD x PTSD and MDD x cataract)
# Config : tools.ld_ref
#        : tools.ldsc_run_dir
# Changes: paths only.
# Run from this folder:  Rscript 03_verify_bins.R
# =====================================================================

.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# ---- port block: paths only (everything below 'end of port block' is the original code) ----
invisible(data.table::setDTthreads(1))                # single-threaded run
OUT  <- file.path(REPO, "results", "figures", STEP)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DATA <- file.path(REPO, "data", "figures", STEP)       # committed figure source tables
SCRATCH <- file.path(P("scratch"), "figures", STEP)     # large intermediates
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
# ---- end of port block ----

# Independent R re-implementation of the binned LDSC scatter, compared bin-by-bin
# against the Python-produced TSV. Different code path, same raw inputs.
suppressMessages(library(data.table))
py <- fread(file.path(OUT, "ldsc_binned_scatter.tsv"))  # output of 02_ldsc_binned_scatter.py (original: a copy named _check_binned.tsv)

ldf <- rbindlist(lapply(
  list.files(P("tools.ld_ref"), pattern = "\\.l2\\.ldscore\\.gz$", full.names = TRUE),
  function(f) fread(f, select = c("SNP", "L2"))))
ldf <- unique(ldf, by = "SNP")

ss <- function(n) {
  d <- fread(sprintf("%s/%s.sumstats.gz", P("tools.ldsc_run_dir"), n),
             select = c("SNP", "A1", "A2", "Z"))
  unique(d, by = "SNP")
}

cmp <- function(a, b) {
  x <- ss(a); y <- ss(b)
  setnames(x, c("A1", "A2", "Z"), c("A1x", "A2x", "Zx"))
  setnames(y, c("A1", "A2", "Z"), c("A1y", "A2y", "Zy"))
  j <- ldf[x, on = "SNP", nomatch = 0][y, on = "SNP", nomatch = 0]
  j <- j[is.finite(Zx) & is.finite(Zy)]
  keep <- with(j, (A1x == A1y & A2x == A2y) | (A1x == A2y & A2x == A1y))
  j <- j[keep]
  j[(A1x == A2y & A2x == A1y), Zy := -Zy]          # allele harmonisation
  j <- j[Zx^2 < 80 & Zy^2 < 80]                     # chi^2 truncation
  j[order(L2), bin := (((0:(.N - 1L)) * 100L) %/% .N)]  # equal-count bins, same rule as python
  r <- j[, .(rld = mean(L2), rz = mean(Zx * Zy), rn = .N), by = bin]
  p <- py[p1 == a & p2 == b]
  p[, pbin := bin]                                   # both implementations 0-based
  m <- merge(r, p[, .(pbin, pld = ldscore, pz = mean_z1z2, pn = n)],
             by.x = "bin", by.y = "pbin")
  cat(sprintf(
    "%s x %s: bins R=%d PY=%d merged=%d | max|dz|=%.3g | max|dLD|=%.3g | max|dn|=%d | corr(z)=%.10f\n    overall mean z1z2: R=%.4f  PY=%.4f  nSNP: R=%d PY=%d\n",
    a, b, nrow(r), nrow(p), nrow(m), max(abs(m$rz - m$pz)), max(abs(m$rld - m$pld)),
    max(abs(m$rn - m$pn)), cor(m$rz, m$pz), j[, mean(Zx * Zy)],
    p[, sum(mean_z1z2 * n) / sum(n)], nrow(j), p[, sum(n)]))
}

cmp("MDD", "PTSD")
cmp("MDD", "CATARACT")
