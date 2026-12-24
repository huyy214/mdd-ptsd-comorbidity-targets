# MR redo, step 3 (2026-12-18): main analysis, sensitivity analyses and Steiger test for every unit x disease
# with at least one instrument, from the harmonised instrument table of steps 1-2 (instruments_final.tsv).
# Methods 2.6: 1 instrument -> Wald ratio; >= 2 -> IVW (multiplicative random effects); >= 2 -> Cochran Q and
# leave-one-out; >= 3 -> weighted median, weighted mode, MR-Egger and its intercept; all -> Steiger.
# Steiger uses the variance actually explained: exposure side sqrt(2 f (1-f) beta^2), outcome side get_r_from_lor
# with the published case / control numbers and the lifetime prevalences MDD 14.6 %, PTSD 6.1 %.
# Outcome sample sizes as in Methods 2.1: MDD 500,190 (118,811 cases); PTSD 1,222,882 (137,136 cases).
# Usage: "D:/R-4.6.0/bin/Rscript.exe" 03_mr.R
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")
sink(file.path(OUT, "03_mr.out.txt"), split = TRUE)
suppressMessages(library(TwoSampleMR))
cat("TwoSampleMR", as.character(packageVersion("TwoSampleMR")), "| R", R.version.string, "\n")
ins <- read.delim(file.path(OUT, "instruments_final.tsv"), stringsAsFactors = FALSE, check.names = FALSE)
ins <- ins[ins$decision == "kept", ]
NC <- list(MDD = c(118811, 381379), PTSD = c(137136, 1085746))
K <- c(MDD = 0.146, PTSD = 0.061)
grab <- function(df, method, col) {
  v <- df[[col]][df$method == method]
  if (length(v) == 0 || all(is.na(v))) NA_real_ else v[1]
}
res <- list()
harm <- list()
for (unit in sort(unique(ins$unit))) {
  for (oc in c("MDD", "PTSD")) {
    d <- ins[ins$unit == unit & ins$outcome == oc, ]
    d <- d[order(d$pval, d$rsid), ]
    exp_df <- data.frame(SNP = d$rsid, beta = d$beta, se = d$se, effect_allele = d$alt, other_allele = d$ref,
                         eaf = as.numeric(d$eaf_eur), pval = d$pval, samplesize = d$N_eqtl[1], exposure = unit)
    N_out <- sum(NC[[oc]])
    out_df <- data.frame(SNP = d$rsid, beta = as.numeric(d$beta_outcome), se = as.numeric(d$se_outcome),
                         effect_allele = d$a1, other_allele = d$a2, eaf = as.numeric(d$freq_outcome),
                         pval = as.numeric(d$p_outcome), samplesize = N_out, outcome = oc)
    e <- format_data(exp_df, type = "exposure")
    o <- format_data(out_df, type = "outcome")
    dat <- harmonise_data(e, o, action = 2)
    stopifnot(nrow(dat) == nrow(d), !any(dat$remove))
    n <- nrow(dat)
    if (n == 1) {
      r <- mr(dat, method_list = "mr_wald_ratio"); main <- "Wald ratio"
    } else {
      r <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode"))
      main <- "Inverse variance weighted"
    }
    b <- grab(r, main, "b"); se <- grab(r, main, "se")
    rec <- data.frame(unit = unit, outcome = oc, n_instruments = n, instruments = paste(dat$SNP, collapse = ";"),
                      method = main, b = b, se = se, p = grab(r, main, "pval"), OR = exp(b),
                      OR_lci = exp(b - 1.96 * se), OR_uci = exp(b + 1.96 * se),
                      Q = NA_real_, Q_df = NA_real_, Q_p = NA_real_, LOO_OR_min = NA_real_, LOO_OR_max = NA_real_,
                      LOO_max_p = NA_real_, LOO_min_p = NA_real_, WM_b = NA_real_, WM_se = NA_real_, WM_p = NA_real_,
                      WMo_b = NA_real_, WMo_se = NA_real_, WMo_p = NA_real_, Egger_b = NA_real_, Egger_se = NA_real_,
                      Egger_p = NA_real_, Egger_int_p = NA_real_, steiger_dir = NA, steiger_p = NA_real_,
                      R2_exposure = NA_real_, R2_outcome = NA_real_, stringsAsFactors = FALSE)
    if (n >= 2) {
      h <- mr_heterogeneity(dat, method_list = "mr_ivw")
      rec$Q <- grab(h, main, "Q"); rec$Q_df <- grab(h, main, "Q_df"); rec$Q_p <- grab(h, main, "Q_pval")
      loo <- mr_leaveoneout(dat)
      rec$LOO_OR_min <- exp(min(loo$b)); rec$LOO_OR_max <- exp(max(loo$b)); rec$LOO_max_p <- max(loo$p)
      rec$LOO_min_p <- min(loo$p)
    }
    if (n >= 3) {
      set.seed(12345)
      r2 <- mr(dat, method_list = c("mr_weighted_median", "mr_weighted_mode"))
      rec$WM_b <- grab(r2, "Weighted median", "b"); rec$WM_se <- grab(r2, "Weighted median", "se"); rec$WM_p <- grab(r2, "Weighted median", "pval")
      rec$WMo_b <- grab(r2, "Weighted mode", "b"); rec$WMo_se <- grab(r2, "Weighted mode", "se"); rec$WMo_p <- grab(r2, "Weighted mode", "pval")
      pl <- mr_pleiotropy_test(dat)
      rec$Egger_int_p <- if (nrow(pl)) pl$pval[1] else NA_real_
    }
    rec$Egger_b <- grab(r, "MR Egger", "b"); rec$Egger_se <- grab(r, "MR Egger", "se"); rec$Egger_p <- grab(r, "MR Egger", "pval")
    # Steiger with the variance actually explained
    dat$ncase.outcome <- NC[[oc]][1]; dat$ncontrol.outcome <- NC[[oc]][2]
    dat$r.exposure <- sqrt(as.numeric(d$r2_total))
    dat$r.outcome <- get_r_from_lor(lor = dat$beta.outcome, af = dat$eaf.outcome, ncase = dat$ncase.outcome,
                                    ncontrol = dat$ncontrol.outcome, prevalence = K[[oc]])
    st <- directionality_test(dat)
    rec$steiger_dir <- st$correct_causal_direction; rec$steiger_p <- st$steiger_pval
    rec$R2_exposure <- sum(dat$r.exposure^2); rec$R2_outcome <- st$snp_r2.outcome
    res[[length(res) + 1]] <- rec
    dat$unit <- unit
    dat$disease <- oc
    harm[[length(harm) + 1]] <- dat
  }
}
out <- do.call(rbind, res)
out$adj_p <- p.adjust(out$p, method = "BH")
write.table(out, file.path(OUT, "mr_results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
hd <- do.call(rbind, harm)
write.table(hd, file.path(OUT, "mr_harmonised.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
cat(sprintf("%-30s %-4s %2s %-9s %-24s %-11s %-11s %-7s %-7s %-7s %-6s %-7s %s\n", "unit", "out", "n", "method", "OR (95% CI)",
            "P", "BH P", "WM P", "WMo P", "Eg P", "EgInt", "Q P", "Steiger"))
for (i in seq_len(nrow(out)))
  cat(sprintf("%-30s %-4s %2d %-9s %.3f (%.3f-%.3f)  %-10.3g %-10.3g %-7s %-7s %-7s %-6s %-7s %s (P=%s)\n",
              out$unit[i], out$outcome[i], out$n_instruments[i], ifelse(out$n_instruments[i] == 1, "Wald", "IVW"),
              out$OR[i], out$OR_lci[i], out$OR_uci[i], out$p[i], out$adj_p[i],
              ifelse(is.na(out$WM_p[i]), "--", formatC(out$WM_p[i], format = "g", digits = 3)),
              ifelse(is.na(out$WMo_p[i]), "--", formatC(out$WMo_p[i], format = "g", digits = 3)),
              ifelse(is.na(out$Egger_p[i]), "--", formatC(out$Egger_p[i], format = "g", digits = 3)),
              ifelse(is.na(out$Egger_int_p[i]), "--", formatC(out$Egger_int_p[i], format = "g", digits = 3)),
              ifelse(is.na(out$Q_p[i]), "--", formatC(out$Q_p[i], format = "g", digits = 3)),
              out$steiger_dir[i], ifelse(is.na(out$steiger_p[i]), "na", formatC(out$steiger_p[i], format = "g", digits = 3))))
cat("\ntests:", nrow(out), "| BH over all tests | both disorders BH < 0.05 in >= 1 unit, by gene:\n")
for (g in sort(unique(sub("_.*$", "", out$unit)))) {
  m <- grepl(paste0("^", g, "_"), out$unit)
  ok <- any(out$adj_p[m & out$outcome == "MDD"] < 0.05 & out$adj_p[m & out$outcome == "PTSD"] < 0.05)
  cat(sprintf("  %-9s %s\n", g, ifelse(ok, "both disorders", "not both")))
}
cat("Steiger correct direction:", sum(out$steiger_dir), "of", nrow(out), "| P < 0.05:", sum(out$steiger_p < 0.05, na.rm = TRUE), "\n")
sink()
