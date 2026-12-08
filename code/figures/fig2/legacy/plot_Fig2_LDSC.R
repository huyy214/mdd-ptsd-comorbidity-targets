# =====================================================================
# SUPERSEDED first draft of Fig 2: five panels, Times New Roman, y = mean chi1*chi2.
# Ported from: C:/gpa_run/plot_Fig2_LDSC.R (version of 2026-11-24)
#
# Inputs : data/figures/fig2/ldsc_binned_scatter.tsv
#        : data/figures/fig2/ldsc_log_estimates.tsv
#        : <tools.ld_ref> (sum of M_5_50)
# Outputs: results/figures/fig2/legacy/Fig2_LDSC.tiff, Fig2_LDSC_preview.png
# Config : tools.ld_ref
# Changes: paths only. Never used for the final figure. The code is kept exactly as it was
#          (docs/reproducibility/fig2.md says what happens when it is run).
# Run from the folder legacy/:  Rscript plot_Fig2_LDSC.R
# =====================================================================

.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# ---- port block: paths only (everything below 'end of port block' is the original code) ----
invisible(data.table::setDTthreads(1))                # single-threaded run
OUT  <- file.path(REPO, "results", "figures", STEP, "legacy")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DATA <- file.path(REPO, "data", "figures", STEP)       # committed figure source tables
SCRATCH <- file.path(P("scratch"), "figures", STEP)     # large intermediates
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
# ---- end of port block ----

# ---- LDSC cross-trait regression figure (PLOS ONE, Fig 2) ----
# Panel A = MDD x PTSD (target pair); B-E = each disorder x each negative control.
# Points : mean LD score vs mean chi1*chi2 per LD-score bin (200 bins)   [ldsc_binned_scatter.tsv]
# Line   : the OFFICIAL LDSC regression line, rebuilt from the log:
#          slope = gencov / M  and  intercept = gcov_int, with M = sum(M_5_50) over chr1-22.
#          (LDSC regresses E[chi1*chi2] = intercept + slope * LDscore on all merged SNPs.)
# Text   : rg (SE) and intercept (SE) exactly as reported in the logs        [ldsc_log_estimates.tsv]
suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })

D  <- DATA  # (original: C:/gpa_run/ldsc_fig)
REF <- P("tools.ld_ref")
# OUT is set in the port block (original: <project>/fig)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

FS_BODY <- 8; FS_SUB <- 9; FS_AXIS <- 10          # user PLOS type scale
windowsFonts(`Times New Roman` = windowsFont("Times New Roman")); FF <- "Times New Roman"
COL_TGT <- c("#3B6E9C", "#1F3F5C")                 # point / line, target pair
COL_CTL <- c("#C05A4F", "#7E2B23")                 # point / line, controls

M_total <- sum(sapply(list.files(REF, pattern = "^[0-9]+\\.l2\\.M_5_50$", full.names = TRUE),
                      function(f) as.numeric(readLines(f))))
cat("M (sum M_5_50, chr1-22) =", format(M_total, big.mark = ","), "\n")

bins <- fread(file.path(D, "ldsc_binned_scatter.tsv"))
est  <- fread(file.path(D, "ldsc_log_estimates.tsv"))
lab  <- c(MDD = "MDD", PTSD = "PTSD", AMD = "AMD", CATARACT = "Cataract")
plab <- function(p1, p2) paste0(lab[p1], " \u00D7 ", lab[p2])

theme_ldsc <- theme_bw(base_family = FF) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.25, colour = "grey88"),
        axis.text   = element_text(size = FS_BODY, colour = "black"),
        axis.title  = element_text(size = FS_AXIS),
        plot.title  = element_text(size = FS_SUB, face = "bold", hjust = 0),
        plot.tag    = element_text(size = FS_SUB + 1, face = "bold"),
        plot.margin = margin(5, 6, 5, 5, "pt"))

one_panel <- function(p1, p2, cols, tag, big = FALSE, ylab_on = TRUE) {
  d <- bins[p1 == p1_char & p2 == p2_char]
  stopifnot(nrow(d) > 0)
  e <- est[p1 == p1_char & p2 == p2_char]
  slope <- e$gencov / M_total
  ln <- data.table(ldscore = range(d$ldscore))
  ln[, y := e$gcov_int + slope * ldscore]
  # sanity: does the rebuilt line match the binned points? (report, don't hide)
  rss <- sqrt(mean((e$gcov_int + slope * d$ldscore - d$mean_chi1_chi2)^2))
  cat(sprintf("%-18s rg=%.3f  slope=%.3e  int=%.4f  RMS(line vs bins)=%.3f  y-range=%.2f-%.2f\n",
              plab(p1, p2), e$rg, slope, e$gcov_int, rss, min(d$mean_chi1_chi2), max(d$mean_chi1_chi2)))

  star <- if (e$p < 0.05) "*" else " (n.s.)"
  annot <- sprintf("r[g] == %.2f * \"(%.2f)\"%s", e$rg, e$se, if (e$p < 0.05) "" else "~(n.s.)")
  ggplot(d, aes(ldscore, mean_chi1_chi2)) +
    geom_line(data = ln, aes(ldscore, y), colour = cols[2], linewidth = if (big) 0.6 else 0.45) +
    geom_point(aes(size = n), shape = 21, stroke = if (big) 0.3 else 0.2,
               fill = scales::alpha(cols[1], 0.8), colour = "grey20") +
    scale_size_continuous(range = c(0.2, if (big) 2.2 else 1.4), guide = "none") +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("italic(r[g]) == %.2f * '(' * %.2f * ')' * '%s'", e$rg, e$se,
                             if (e$p < 0.05) "" else "~(n.s.)"),
             hjust = 1.06, vjust = 1.4, family = FF, size = FS_BODY / .pt, parse = TRUE) +
    labs(x = "LD score",
         y = if (ylab_on) expression("Mean " * chi[1]^2 * chi[2]^2) else NULL, tag = tag) +
    theme_ldsc
}

p1_char <- "MDD"; p2_char <- "PTSD"
A <- one_panel(p1_char, p2_char, COL_TGT, "A", big = TRUE) +
  ggtitle(plab("MDD", "PTSD"))

ctrl <- list(c("MDD", "AMD", "B"), c("MDD", "CATARACT", "C"), c("PTSD", "AMD", "D"), c("PTSD", "CATARACT", "E"))
mk <- function(x, ylab_on) {
  p1_char <<- x[1]; p2_char <<- x[2]
  g <- one_panel(x[1], x[2], COL_CTL, x[3], big = FALSE, ylab_on = ylab_on)
  # panel title top-left, annotation bottom-right (keeps the near-flat cloud clear)
  g + ggtitle(plab(x[1], x[2])) +
    annotate("text", x = -Inf, y = Inf,
             label = sprintf("italic(r[g]) == %.2f * '(' * %.2f * ')' * '%s'",
                             est[p1 == x[1] & p2 == x[2]]$rg, est[p1 == x[1] & p2 == x[2]]$se,
                             if (est[p1 == x[1] & p2 == x[2]]$p < 0.05) "" else "~(n.s.)"),
             hjust = -0.04, vjust = 1.8, family = FF, size = FS_BODY / .pt, parse = TRUE)
}
B <- mk(ctrl[[1]], TRUE);  C <- mk(ctrl[[2]], FALSE)
E <- mk(ctrl[[4]], TRUE);  Dp <- mk(ctrl[[3]], FALSE)

fig <- (A | (B | C) / (Dp | E)) + plot_layout(widths = c(1.35, 1))
ggsave(file.path(OUT, "Fig2_LDSC.tiff"), fig, width = 183, height = 120, units = "mm",
       dpi = 300, device = "tiff", compression = "lwb" )
ggsave(file.path(OUT, "Fig2_LDSC.tiff"), fig, width = 183, height = 120, units = "mm",
       dpi = 300, device = "tiff", compression = "lzw", bg = "white")
ggsave(file.path(OUT, "Fig2_LDSC_preview.png"), fig, width = 183, height = 120, units = "mm",
       dpi = 220, bg = "white")
cat("\nsaved ->", OUT, "| tiff MB:", round(file.size(file.path(OUT, "Fig2_LDSC.tiff")) / 1e6, 2), "\n")
