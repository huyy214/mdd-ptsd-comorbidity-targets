# =====================================================================
# Step 04_placo (repository port, 2026-12-08)
# Ported from the original script folder of the project (step 05, PLACO):
#   run_PLACO.R, sha256 b2d34b79af57dee768708acf81712e315655add9b4ad76587ae46f954259d6a6
# (identical to the copy in the ASCII work folder that produced the results).
# Changes: the PLACO+ source file, the input file and the output file come
# from the JSON config (config/extra/04_placo.json "placo.src",
# "placo.input_file", "placo.output_file"); defaults: input and output in
# the scratch folder of this step. The analysis is unchanged: PLACO+ v0.2.0
# (placo.plus), variants with Z^2 > 80 already removed by 01_prep_placo_input.py,
# VarZ and CorZ estimated genome-wide with p.threshold = 1e-4, parallel
# chunks of 200,000 variants on detectCores() - 2 workers. The only random
# number in the script (set.seed(1)) draws the 2,000 variants of the timing
# benchmark; the PLACO+ p-values are deterministic numerical integrals.
# Start from this folder:  Rscript 02_run_PLACO.R   (takes about 40-50 min)
# Input : <scratch>/04_placo/placo_input_main.tsv
# Output: <scratch>/04_placo/placo_results_full.tsv
# Paper: Methods 2.3, Results 3.2, Table S3, Fig 3B, Fig S1
# =====================================================================
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

placo_src_file <- P("placo.src")   # PLACO_v0.2.0.R, https://github.com/RayDebashree/PLACO
input_file <- CFG$placo$input_file
if (is.null(input_file) || is.na(input_file) || input_file == "") input_file <- file.path(SCRATCH, "placo_input_main.tsv")
output_file <- CFG$placo$output_file
if (is.null(output_file) || is.na(output_file) || output_file == "") output_file <- file.path(SCRATCH, "placo_results_full.tsv")
stopifnot(file.exists(placo_src_file), file.exists(input_file))

# PLACO+ run: MDD x PTSD (sample-overlap-aware pleiotropy test)
source(placo_src_file)

t0 <- Sys.time()
d <- read.delim(input_file, sep = "\t", header = TRUE, check.names = FALSE)
cat("SNPs:", nrow(d), "\n")

Zm <- as.matrix(d[, c("z1", "z2")])
Pm <- as.matrix(d[, c("p1", "p2")])
colnames(Zm) <- c("Z1", "Z2"); colnames(Pm) <- c("P1", "P2")

## Step 1: variance & correlation estimates (genome-wide)
VarZ <- var.placo(Zm, Pm, p.threshold = 1e-4)
CorZ <- cor.pearson(Zm, Pm, p.threshold = 1e-4, returnMatrix = FALSE)
cat("VarZ:", VarZ, "\nCorZ:", CorZ, "\n")

## benchmark 2000 variants to estimate total time
set.seed(1)
idx <- sample.int(nrow(d), 2000)
tb <- Sys.time()
tst <- sapply(idx, function(i) placo.plus(Z = Zm[i, ], VarZ = VarZ, CorZ = CorZ)["p.placo.plus"])
per <- as.numeric(difftime(Sys.time(), tb, units = "secs")) / 2000
cat("per-variant:", round(per * 1000, 3), "ms; est single-thread total:", round(per * nrow(d) / 60, 1), "min\n")

## Step 2: full test with parallel chunks (Windows PSOCK)
n <- nrow(d)
chunk <- 200000
starts <- seq(1, n, by = chunk)
nCore <- max(1, parallel::detectCores() - 2)
cat("cores:", nCore, "\n")
cl <- parallel::makeCluster(nCore)
parallel::clusterExport(cl, "placo_src_file")
parallel::clusterEvalQ(cl, { source(placo_src_file); NULL })
parallel::clusterExport(cl, c("Zm", "VarZ", "CorZ", "n", "chunk"))
res <- parallel::parLapply(cl, starts, function(s) {
    e <- min(s + chunk - 1, n)
    out <- sapply(s:e, function(i) {
        r <- tryCatch(placo.plus(Z = Zm[i, ], VarZ = VarZ, CorZ = CorZ),
                      error = function(err) c(T.placo.plus = NA, p.placo.plus = NA))
        c(r["T.placo.plus"], r["p.placo.plus"])
    })
    t(out)
})
parallel::stopCluster(cl)

Tvec <- do.call(c, lapply(res, function(m) m[, 1]))
Pvec <- do.call(c, lapply(res, function(m) m[, 2]))
d$T_placo <- as.numeric(Tvec)
d$p_placo <- as.numeric(Pvec)

write.table(d, output_file, sep = "\t", row.names = FALSE, quote = FALSE,
            na = "NA")

## summary
sig <- sum(d$p_placo < 5e-8, na.rm = TRUE)
cat("\n=== PLACO+ summary ===\n")
cat("tested:", n, " failed:", sum(is.na(d$p_placo)), "\n")
cat("genome-wide significant (P<5e-8):", sig, "\n")
cat("suggestive (P<1e-6):", sum(d$p_placo < 1e-6, na.rm = TRUE), "\n")
cat("elapsed:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
