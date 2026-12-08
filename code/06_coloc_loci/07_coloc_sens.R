# Ported from C:/gpa_run/suppl_audit/coloc_sens.R (2026-11-28). Changes: paths, a thread
# limit for data.table (does not affect results), and a final block that writes the
# per-locus PP.H4 matrix of Table S6 (the original matrix file was produced by a command
# that was not archived; the block is marked NEW).
#
# Coloc robustness check: are the 22 colocalized / 3 linkage-excluded loci stable to
# (i) wider locus windows and (ii) the prior p12?  Same data & settings as 02_run_coloc.R.
#
# Input : SCRATCH/mdd_ptsd_merged.tsv, results/05_fuma/fuma_loci.tsv
# Output: OUT/coloc_sensitivity_all.tsv    (all hypotheses, all scenarios, all loci)
#         OUT/coloc_sensitivity_matrix.tsv  (PP.H4 per scenario, Table S6)
#
# Paper: Methods 2.4 (last sentence), Table S6.
# Run from this folder:  Rscript 07_coloc_sens.R
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

suppressPackageStartupMessages({library(coloc); library(data.table)})
nthr <- suppressWarnings(as.integer(Sys.getenv("DT_THREADS", "4")))
setDTthreads(if (is.na(nthr) || nthr < 1) 1 else nthr)
cat("coloc", as.character(packageVersion("coloc")), "| threads", getDTthreads(), "\n")
merged <- fread(file.path(SCRATCH, "mdd_ptsd_merged.tsv"), nThread = getDTthreads())
loci <- fread(file.path(REPO, "results", "05_fuma", "fuma_loci.tsv"))
cat("merged SNPs:", nrow(merged), " loci:", nrow(loci), "\n")
N_MDD <- 500190; N_PTSD <- 1235102

run <- function(pad_kb, p12, p1 = 1e-4, p2 = 1e-4) {
  out <- vector("list", nrow(loci))
  for (i in seq_len(nrow(loci))) {
    lc <- loci$chr[i]; s <- loci$start[i] - pad_kb * 1000; e <- loci$end[i] + pad_kb * 1000
    dsub <- merged[chr == lc & pos >= s & pos <= e]
    d1 <- list(beta = dsub$beta_mdd, varbeta = dsub$se_mdd^2, MAF = pmin(dsub$freq_mdd, 1 - dsub$freq_mdd),
               N = N_MDD, type = "cc", snp = dsub$rsid)
    d2 <- list(beta = dsub$beta_ptsd, varbeta = dsub$se_ptsd^2, MAF = pmin(dsub$freq_ptsd, 1 - dsub$freq_ptsd),
               N = N_PTSD, type = "cc", snp = dsub$rsid)
    r <- tryCatch(coloc.abf(d1, d2, p1 = p1, p2 = p2, p12 = p12), error = function(err) NULL)
    if (is.null(r)) { out[[i]] <- data.table(locus = loci$lead_rsid[i], PP.H3 = NA, PP.H4 = NA, best = NA, snppp = NA, n = nrow(dsub)); next }
    sr <- r$results[which.max(r$results$SNP.PP.H4), ]
    out[[i]] <- data.table(lead = loci$lead_rsid[i], locus = sprintf("%s:%d-%d", lc, loci$start[i], loci$end[i]),
                           PP.H0 = r$summary["PP.H0.abf"], PP.H1 = r$summary["PP.H1.abf"], PP.H2 = r$summary["PP.H2.abf"],
                           PP.H3 = r$summary["PP.H3.abf"], PP.H4 = r$summary["PP.H4.abf"],
                           best = sr$snp, snppp = sr$SNP.PP.H4, n = nrow(dsub))
  }
  rbindlist(out)
}

scen <- list(
  list(tag = "S0_original (0 kb, p12=1e-5)", pad = 0, p12 = 1e-5),
  list(tag = "S1_p12=1e-6", pad = 0, p12 = 1e-6),
  list(tag = "S2_+/-50kb", pad = 50, p12 = 1e-5),
  list(tag = "S3_+/-100kb", pad = 100, p12 = 1e-5),
  list(tag = "S4_+/-250kb", pad = 250, p12 = 1e-5),
  list(tag = "S5_p12=1e-6,+/-100kb", pad = 100, p12 = 1e-6)
)
res <- list()
for (s in scen) {
  r <- run(s$pad, s$p12); r[, scen := s$tag]; res[[c(s$tag)]] <- r
  cat(sprintf("%-28s tested=%2d  H4>0.7: %2d   H3>0.7: %d   indeterminate: %2d\n", s$tag, nrow(r),
              sum(r$PP.H4 > 0.7, na.rm = TRUE), sum(r$PP.H3 > 0.7, na.rm = TRUE),
              sum(r$PP.H4 <= 0.7 & r$PP.H3 <= 0.7, na.rm = TRUE)))
}
all <- rbindlist(res)
fwrite(all, file.path(OUT, "coloc_sensitivity_all.tsv"), sep = "\t")

# per-locus comparison against the original calls
base <- res[[1]]
for (s in scen[-1]) {
  r <- res[[s$tag]]
  cls <- function(x) ifelse(is.na(x$PP.H4), "NA", ifelse(x$PP.H4 > 0.7, "H4", ifelse(x$PP.H3 > 0.7, "H3", "indet")))
  b0 <- cls(base); b1 <- cls(r)
  chg <- which(b0 != b1)
  cat(sprintf("\n%s: classification changed for %d loci\n", s$tag, length(chg)))
  if (length(chg)) print(data.table(lead = base$lead[chg], original = b0[chg], new = b1[chg],
                                    H4_orig = round(base$PP.H4[chg], 3), H4_new = round(r$PP.H4[chg], 3),
                                    H3_orig = round(base$PP.H3[chg], 3), H3_new = round(r$PP.H3[chg], 3)))
  same_best <- mean(base$best == r$best, na.rm = TRUE)
  cat(sprintf("   best SNP identical in %d/%d loci | max |dH4| among H4>0.7 loci: %.3f\n",
              sum(base$best == r$best, na.rm = TRUE), nrow(base),
              max(abs(base$PP.H4 - r$PP.H4)[b0 == "H4"], na.rm = TRUE)))
}

# ---- NEW (no archived script): per-locus PP.H4 matrix behind Table S6 ---------
pick <- function(tag, col) {
  r <- res[[tag]]
  data.table(lead = r$lead, temp = r[[col]])
}
matrix <- data.table(lead = base$lead,
                     H4_default          = pick("S0_original (0 kb, p12=1e-5)", "PP.H4")$temp,
                     `H4_+/-50kb`        = pick("S2_+/-50kb", "PP.H4")$temp,
                     `H4_+/-100kb`       = pick("S3_+/-100kb", "PP.H4")$temp,
                     `H4_+/-250kb`       = pick("S4_+/-250kb", "PP.H4")$temp,
                     `H4_p12=1e-6`       = pick("S1_p12=1e-6", "PP.H4")$temp,
                     H3_default          = pick("S0_original (0 kb, p12=1e-5)", "PP.H3")$temp,
                     `H3_p12=1e-6`       = pick("S1_p12=1e-6", "PP.H3")$temp)
num <- setdiff(names(matrix), "lead")
matrix[, (num) := lapply(.SD, function(x) round(x, 3)), .SDcols = num]
setorder(matrix, -H4_default)   # stable: ties keep the locus order of fuma_loci.tsv
fwrite(matrix, file.path(OUT, "coloc_sensitivity_matrix.tsv"), sep = "\t")
h4cols <- num[1:5]
cat("\nPP.H4 > 0.7 per scenario:", paste(sprintf("%s=%d", h4cols, sapply(h4cols, function(x) sum(matrix[[x]] > 0.7))), collapse = "  "), "\n")
cat("written:", file.path(OUT, "coloc_sensitivity_matrix.tsv"), "\n")
cat("\nDONE\n")
