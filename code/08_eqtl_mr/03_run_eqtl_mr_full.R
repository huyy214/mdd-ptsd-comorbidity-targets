# 08_eqtl_mr, script 03: two-sample Mendelian randomization of brain gene expression (GTEx v8
# cis-eQTL instruments) on MDD and PTSD: all methods, heterogeneity, pleiotropy, Steiger, LOO.
# Ported from run_eqtl_mr_full.R (revision of 2026-11-21 12:29). Origin and changes: see README.md.
# Full eQTL-MR: all methods (IVW primary) + heterogeneity + pleiotropy + Steiger + LOO
# Reproducibility note: IVW, MR-Egger and Steiger values are deterministic and were reproduced
# exactly by the verification run of 2026-12-08. The weighted-median P values of TwoSampleMR
# are not bit-stable across runs: on 2026-12-08 they differed from the archived run in 8 of 48
# gene x region x outcome rows in the 3rd digit, with every significance call unchanged. The
# paper prints the archived run of 2026-11-21 (committed in data/08_eqtl_mr).
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

suppressMessages(library(TwoSampleMR))
suppressMessages(library(data.table))

# input path from the configuration; a relative path is resolved against the repository root
in_path <- function(key) {
  v <- P(key)
  if (grepl("^([A-Za-z]:|/|\\\\)", v)) v else normalizePath(file.path(REPO, v), mustWork = FALSE)
}
if (nzchar(P("threads"))) data.table::setDTthreads(as.integer(P("threads")))

# data.table::fread cannot open files whose path contains non-ASCII characters on Windows
# (error 123). Such files are copied once into the scratch folder with base R (which can open
# them) and read from there; reading only, no value is changed.
fread_any <- function(path, ...) {
  if (grepl("[^ -~]", path, perl = TRUE)) {
    local <- file.path(SCRATCH, "nonascii_input_copies", basename(path))
    if (!file.exists(local) || file.mtime(local) < file.mtime(path)) {
      dir.create(dirname(local), recursive = TRUE, showWarnings = FALSE)
      file.copy(path, local, overwrite = TRUE)
    }
    path <- local
  }
  fread(path, ...)
}

qc <- fread_any(in_path("mdd_ptsd_merged"))                       # merged GWAS table
exp_all <- fread(file.path(OUT, "exposure_all.tsv"))              # script 01
step2 <- fread(in_path("eqtl_coloc_results"))                     # 07_eqtl_coloc, script 03
pairs <- unique(step2[PP.H4 > 0.7, .(gene_id, symbol, tissue)])
CLUMP_DIR <- file.path(SCRATCH, "clump")                          # script 02

METHODS <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode", "mr_simple_mode")
OUTCOMES <- list(MDD  = list(b = "beta_mdd", se = "se_mdd", fr = "freq_mdd", p = "p_mdd", N = 500190),
                 PTSD = list(b = "beta_ptsd", se = "se_ptsd", fr = "freq_ptsd", p = "p_ptsd", N = 1235102))

steiger_test <- function(bx, sex, Nx, by, sey, Ny) {
    ok <- is.finite(bx) & is.finite(by) & (sex > 0) & (sey > 0)
    if (sum(ok) < 1) return(list(dir = NA, p = NA, n = 0))
    rx2 <- bx[ok]^2 / (bx[ok]^2 + Nx * sex[ok]^2)
    ry2 <- by[ok]^2 / (by[ok]^2 + Ny * sey[ok]^2)
    if (length(rx2) < 2) return(list(dir = mean(rx2) > mean(ry2), p = NA_real_, n = 1))
    tt <- t.test(rx2, ry2, paired = TRUE)
    list(dir = mean(rx2) > mean(ry2), p = tt$p.value, n = sum(ok))
}
grab <- function(df, method, col) {
    v <- df[[col]][df$method == method]
    if (length(v) == 0 || all(is.na(v))) NA_real_ else v[1]
}

res_rows <- list()
detail <- list()
method_rows <- list()
for (i in seq_len(nrow(pairs))) {
    gene <- pairs$gene_id[i]; sym <- pairs$symbol[i]; tissue <- pairs$tissue[i]
    pair_id <- paste0(sym, "_", tissue)
    clump_f <- file.path(CLUMP_DIR, paste0(pair_id, ".clumped"))
    if (!file.exists(clump_f)) next
    cl <- fread(clump_f)
    snps <- cl$SNP
    if (length(snps) == 0) next
    exp_ok <- exp_all[pair == pair_id & SNP %in% snps][order(pval)]
    if (nrow(exp_ok) == 0) next
    for (oc in names(OUTCOMES)) {
        o <- OUTCOMES[[oc]]
        out <- qc[match(exp_ok$SNP, rsid)][!is.na(rsid)]
        exp_ok2 <- exp_ok[match(out$rsid, exp_ok$SNP)]
        exp_df <- data.frame(SNP = exp_ok2$SNP, beta = exp_ok2$beta, se = exp_ok2$se,
                             eaf = exp_ok2$eaf, effect_allele = exp_ok2$EA,
                             other_allele = exp_ok2$OA, pval = exp_ok2$pval,
                             samplesize = exp_ok2$N[1], exposure = pair_id)
        out_df <- data.frame(SNP = out$rsid, beta = out[[o$b]], se = out[[o$se]],
                             effect_allele = out$a1, other_allele = out$a2,
                             eaf = out[[o$fr]], pval = out[[o$p]],
                             samplesize = o$N, outcome = oc)
        exp_f <- format_data(as.data.frame(exp_df), type = "exposure")
        out_f <- format_data(out_df, type = "outcome")
        dat <- tryCatch(harmonise_data(exposure_dat = exp_f, outcome_dat = out_f, action = 2),
                        error = function(e) NULL)
        if (is.null(dat) || nrow(dat) == 0) {
            res_rows[[length(res_rows) + 1]] <- data.frame(pair = pair_id, gene = gene,
                symbol = sym, region = tissue, outcome = oc, nSNP = 0)
            next
        }
        if (nrow(dat) == 1) {
            r <- mr(dat, method_list = c("mr_wald_ratio"))
            ivw_name <- "Wald ratio"
        } else {
            r <- mr(dat, method_list = METHODS)
            ivw_name <- "Inverse variance weighted"
        }
        het <- mr_heterogeneity(dat, method_list = c("mr_ivw", "mr_egger_regression"))
        pleio <- mr_pleiotropy_test(dat)
        sg <- steiger_test(dat$beta.exposure, dat$se.exposure, exp_ok2$N[1],
                           dat$beta.outcome, dat$se.outcome, o$N)
        loo <- mr_leaveoneout(dat)
        row <- data.frame(pair = pair_id, gene = gene, symbol = sym, region = tissue,
                          outcome = oc, nSNP = nrow(dat),
                          IVW_b = grab(r, ivw_name, "b"),
                          IVW_se = grab(r, ivw_name, "se"),
                          IVW_p = grab(r, ivw_name, "pval"),
                          WM_b = grab(r, "Weighted median", "b"),
                          WM_p = grab(r, "Weighted median", "pval"),
                          Egger_b = grab(r, "MR Egger", "b"),
                          Egger_p = grab(r, "MR Egger", "pval"),
                          Egger_int_p = if (nrow(pleio)) pleio$pval[1] else NA_real_,
                          Q_ivw_p = grab(het, "Inverse variance weighted", "Q_pval"),
                          Q_egger_p = grab(het, "MR Egger", "Q_pval"),
                          steiger_dir = sg$dir, steiger_p = sg$p, steiger_n = sg$n,
                          LOO_min_b = min(loo$b), LOO_max_b = max(loo$b),
                          LOO_min_p = min(loo$p))
        res_rows[[length(res_rows) + 1]] <- row
        detail[[paste(pair_id, oc)]] <- list(dat = dat, res = r, het = het, pleio = pleio, loo = loo)
        if (is.data.frame(r) && nrow(r) > 0) {
            method_rows[[length(method_rows) + 1]] <- data.frame(
                pair = pair_id, gene = gene, symbol = sym, region = tissue,
                outcome = oc, nSNP = nrow(dat), method = r$method, b = r$b, se = r$se, pval = r$pval)
        }
    }
}

all <- rbindlist(res_rows, fill = TRUE)
all[, OR_IVW := exp(IVW_b)]
setorder(all, outcome, IVW_p)
fwrite(all, file.path(OUT, "eqtl_mr_full_results.tsv"), sep = "\t")
saveRDS(detail, file.path(OUT, "eqtl_mr_detail.rds"))
cat("rows:", nrow(all), "\n")
cat("IVW significant (p<0.05) by outcome: MDD", sum(all[outcome == "MDD"]$IVW_p < 0.05, na.rm = TRUE),
    "| PTSD", sum(all[outcome == "PTSD"]$IVW_p < 0.05, na.rm = TRUE), "\n")
cat("steiger correct-direction rows:", sum(all$steiger_dir, na.rm = TRUE), "/", nrow(all), "\n")
print(all[, .(symbol, region, outcome, nSNP, round(IVW_b, 4), signif(IVW_p, 2),
              signif(Egger_int_p, 2), signif(Q_ivw_p, 2), steiger_dir, signif(steiger_p, 2),
              signif(LOO_min_p, 2))])
mrows <- rbindlist(method_rows, fill = TRUE)
fwrite(mrows, file.path(OUT, "eqtl_mr_methods.tsv"), sep = "\t")
cat("method rows:", nrow(mrows), "\n")
