# =====================================================================
# Fig S2: the 17 LocusCompare panels that are not in Fig 3, 43 x 42 mm each,
# exported as SVG and 600 dpi PNG. A-N are the colocalized loci left after the
# eight of Fig 3 D-K, ordered by decreasing PP.H4; O-Q are the three loci with
# PP.H3 > 0.7, ordered by decreasing PP.H3.
# Ported from: <project>/fig/placo/Fig3_panels.R (version of 2026-11-27). The
# original script draws all 25 LocusCompare panels in one loop; its board script
# (C:/gpa_run/_assemble_fig3.py, not part of the repository) put eight into Fig 3
# and the other seventeen into the supplementary figure, in the order used here.
# The drawing code (base_theme, export, mk_lc) is copied unchanged from that script.
#
# Inputs : data/figures/fig3/fig3_lc_data.tsv (same table as Fig 3 D-K, written by fig3/01_lc_prep.py)
# Outputs: results/figures/figS_loci/FigS2_LC_<letter>_<chr>_<end>.svg / .png, letter = A..Q
# Config : none (reads the committed table)
# Run from this folder:  Rscript 03_figS_loci_panels.R
# =====================================================================
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# ---- port block (paths; the panel selection at the end is written for this figure) ----
invisible(data.table::setDTthreads(1))                # single-threaded run
OUT  <- file.path(REPO, "results", "figures", STEP)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DATA <- file.path(REPO, "data", "figures", STEP)       # committed figure source tables
SCRATCH <- file.path(P("scratch"), "figures", STEP)     # large intermediates
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
# ---- end of port block ----

library(ggplot2)
library(data.table)

windowsFonts(Arial = windowsFont("Arial"))

pt <- 1 / .pt
FS_BODY <- 8; FS_LEGEND <- 10
base_theme <- theme_classic(base_size = FS_BODY, base_family = "Arial") +
  theme(axis.text  = element_text(size = FS_BODY, colour = "black", family = "Arial"),
        axis.title = element_text(size = FS_BODY, family = "Arial"),
        axis.line  = element_line(linewidth = 1 * pt, colour = "black"),
        axis.ticks = element_line(linewidth = 1 * pt, colour = "black"),
        plot.title = element_text(size = FS_BODY, face = "bold", hjust = 0.5, family = "Arial",
                                  margin = margin(b = 0.5, unit = "mm")),
        plot.margin = margin(2, 3, 2, 3, "mm"),
        legend.position = "none")

export <- function(p, file, wmm, hmm, res, do_svg = TRUE) {
  if (do_svg) {
    svg(file.path(OUT, paste0(file, ".svg")), width = wmm / 25.4, height = hmm / 25.4, family = "Arial")
    print(p); dev.off()
  }
  png(file.path(OUT, paste0(file, ".png")), width = wmm, height = hmm, units = "mm", res = res,
      family = "Arial", type = "windows", bg = "white")
  print(p); dev.off()
}

## ---------------- LocusCompare (drawing code of Fig3_panels.R, unchanged) ----------------
lc <- fread(file.path(REPO, "data", "figures", "fig3", "fig3_lc_data.tsv"))
meta <- lc[, .(n = .N), by = .(locus, cls, featured, pp, index_snp)]

mk_lc <- function(s, m) {
  chr_n <- as.integer(sub(":.*", "", m$locus))
  st <- as.numeric(sub("-.*", "", sub("^\\d+:", "", m$locus))) / 1e6
  en <- as.numeric(sub(".*-", "", m$locus)) / 1e6
  ttl1 <- sprintf("chr%d:%.2f-%.2f Mb", chr_n, st, en)
  ttl2 <- if (m$cls == "H4") sprintf("PP.H4 = %.2f", m$pp) else sprintf("PP.H3 = %.2f", m$pp)
  ggplot(s, aes(x = -log10(pmax(p_mdd, 1e-300)), y = -log10(pmax(p_ptsd, 1e-300)))) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey55") +
    geom_point(aes(colour = r2), shape = 16, size = 0.5, alpha = 0.85) +
    geom_point(data = s[rsid == m$index_snp], shape = 21, colour = "black",
               fill = NA, stroke = 0.5 * pt, size = 1.6) +
    scale_colour_gradientn(colours = c("grey75", "#F7DC6F", "#E67E22", "#CB4335", "#7B241C"),
                           values = c(0, 0.2, 0.5, 0.8, 1), limits = c(0, 1)) +
    labs(title = paste(ttl1, ttl2, sep = "\n"),
         x = "MDD -log10(P)", y = "PTSD -log10(P)") +
    base_theme +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5, lineheight = 1.1))
}

## ---------------- panel selection of the supplementary board ----------------
# The eight colocalized loci with the highest PP.H4 are in Fig 3 D-K; of the rest,
# the H4 loci follow PP.H4 descending and the H3 loci follow PP.H3 descending.
h4  <- meta[cls == "H4"][order(-pp)]
rest <- rbind(h4[9:.N], meta[cls == "H3"][order(-pp)])
stopifnot(nrow(h4) == 22, nrow(rest) == 17)

for (i in seq_len(nrow(rest))) {
  m <- rest[i]
  s <- lc[locus == m$locus]
  f <- sprintf("FigS2_LC_%s_%s_%s", LETTERS[i], sub(":.*", "", m$locus),
               sub(".*-(.*)", "\\1", m$locus))
  export(mk_lc(s, m), f, 43, 42, 600)
  cat(sprintf("%s  %-22s %s  n = %5d  index SNP %s\n", LETTERS[i], m$locus, m$cls, nrow(s), m$index_snp))
}
cat("done:", nrow(rest), "LocusCompare panels of Fig S2\n")
