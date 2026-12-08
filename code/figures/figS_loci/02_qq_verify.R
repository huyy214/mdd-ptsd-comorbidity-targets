# =====================================================================
# Fig S1, step 2: numbers behind the reading of the PLACO Q-Q plot (bulk and tail against the diagonal).
# Ported from: C:/gpa_run/_qq_verify.R (version of 2026-11-25)
#
# Inputs : <figS_loci.placo_results_full> (column p_placo)
# Outputs: console only
# Config : figS_loci.placo_results_full
# Changes: paths and the language of the three console messages. No file is written.
# Run from this folder:  Rscript 02_qq_verify.R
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

suppressMessages(library(data.table))
p <- pmax(pmin(fread(P("figS_loci.placo_results_full"),
                     select = "p_placo")$p_placo, 1 - 1e-300), 1e-300)
n <- length(p)
o <- sort(-log10(p)); e <- -log10(ppoints(n, a = 0.5))
cat("Share of tail points (expected > 7.3) above the diagonal:", round(mean(o[e > 7.3] > e[e > 7.3]) * 100, 1), "%\n")
cat("Points with expected > 7.3:", sum(e > 7.3), "| of which observed > 7.3:", sum(o > 7.3), "\n")
cat("Median absolute deviation in the bulk (expected <= 2):", round(median(abs(o[e <= 2] - e[e <= 2])), 4), "\n")
