# Ported from C:/gpa_run/run_COLOC.R (2026-11-13; identical copy in
# <project_dir>/gwas/loci_coloc_results/run_COLOC.R). Only paths changed, plus a thread
# limit for data.table (does not affect results; environment variable DT_THREADS).
#
# COLOC bivariate per-locus: MDD x PTSD
# input 1: SCRATCH/mdd_ptsd_merged.tsv (all-field intersection table from 01_prep_coloc.py)
# input 2: results/05_fuma/fuma_loci.tsv (FUMA locus boundaries: chr start end, with header, GRCh37)
# output: OUT/coloc_results.tsv (PP.H0-H4 and the SNP with the highest PP.H4 per locus)
#
# Paper: Methods 2.4, Results 3.2, Table S4 (PP.H4 and colocalization call), Table S5.
# Run from this folder:  Rscript 02_run_coloc.R
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

suppressMessages(library(coloc))
suppressMessages(library(data.table))

nthr <- suppressWarnings(as.integer(Sys.getenv("DT_THREADS", "4")))
setDTthreads(if (is.na(nthr) || nthr < 1) 1 else nthr)
cat("coloc", as.character(packageVersion("coloc")), "| data.table", as.character(packageVersion("data.table")),
    "| threads", getDTthreads(), "\n")

merged <- fread(file.path(SCRATCH, "mdd_ptsd_merged.tsv"), sep = "\t", header = TRUE, nThread = getDTthreads())
cat("merged SNPs:", nrow(merged), "\n")
loci <- fread(file.path(REPO, "results", "05_fuma", "fuma_loci.tsv"), sep = "\t", header = TRUE)
cat("loci:", nrow(loci), "\n")

N_MDD <- 500190
N_PTSD <- 1235102

res_all <- list()
for (i in seq_len(nrow(loci))) {
    lc <- loci$chr[i]; ls <- loci$start[i]; le <- loci$end[i]
    dsub <- merged[chr == lc & pos >= ls & pos <= le]
    if (nrow(dsub) < 50) next
    d1 <- list(beta = dsub$beta_mdd, varbeta = dsub$se_mdd^2, MAF = pmin(dsub$freq_mdd, 1 - dsub$freq_mdd),
               N = N_MDD, type = "cc", snp = dsub$rsid)
    d2 <- list(beta = dsub$beta_ptsd, varbeta = dsub$se_ptsd^2, MAF = pmin(dsub$freq_ptsd, 1 - dsub$freq_ptsd),
               N = N_PTSD, type = "cc", snp = dsub$rsid)
    r <- tryCatch(coloc.abf(d1, d2), error = function(e) NULL)
    if (is.null(r)) next
    sr <- r$results[which.max(r$results$SNP.PP.H4), ]
    res_all[[length(res_all) + 1]] <- data.frame(
        locus = sprintf("%s:%d-%d", lc, ls, le), n_snps = nrow(dsub),
        PP.H0 = r$summary["PP.H0.abf"], PP.H1 = r$summary["PP.H1.abf"],
        PP.H2 = r$summary["PP.H2.abf"], PP.H3 = r$summary["PP.H3.abf"],
        PP.H4 = r$summary["PP.H4.abf"],
        best_snp = sr$snp, best_snp_PP.H4 = sr$SNP.PP.H4,
        stringsAsFactors = FALSE
    )
    cat(sprintf("locus %d/%d %s:%d-%d n=%d PP.H4=%.3f\n", i, nrow(loci), lc, ls, le, nrow(dsub), r$summary["PP.H4.abf"]))
}

res <- do.call(rbind, res_all)
fwrite(res, file.path(OUT, "coloc_results.tsv"), sep = "\t")
cat("\n=== COLOC summary ===\n")
cat("tested loci:", nrow(res), "\n")
cat("colocalized (PP.H4>0.7):", sum(res$PP.H4 > 0.7), "\n")
cat("different causal (PP.H3>0.7):", sum(res$PP.H3 > 0.7), "\n")
cat("insufficient evidence (neither):", sum(res$PP.H4 <= 0.7 & res$PP.H3 <= 0.7), "\n")
print(res[order(-res$PP.H4), ][1:10, ])
