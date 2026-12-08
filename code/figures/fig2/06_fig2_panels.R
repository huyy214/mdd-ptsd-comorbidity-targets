# =====================================================================
# Fig 2: the six LDSC panels A-F, each 55 x 50 mm, exported as SVG, 600 dpi PNG and WMF.
# Ported from: <project>/fig/LDSC/Fig2_panels.R (version of 2026-11-24; the script of the final panels)
#
# Inputs : data/figures/fig2/ldsc_binned_scatter.tsv
#        : data/figures/fig2/ldsc_log_estimates.tsv
# Outputs: results/figures/fig2/Fig2_panel_<A..F>.svg / .png / .wmf (the board uses the PNG files;
#        :   panel letters A-F are text boxes of the board, not part of the panels)
# Config : none (reads the committed tables)
# Changes: paths only. The SVG device is the base svg() of the original, not svglite.
# Run from this folder:  Rscript 06_fig2_panels.R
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

# =====================================================================
#  Fig2 (part 1): the six LDSC panels exported separately (final route of 2026-11-24).
#  Each panel 55 x 50 mm, exported as SVG (vector deliverable) + PNG (600 dpi backup)
#  + WMF (Windows GDI vector, used when assembling the board).
#  Panel letters A-F are not part of the panels: they are separate text boxes on the board.
#  Every panel carries a full x axis (ticks + title) and a full y axis (ticks + title).
#  Assembly geometry: 2 x 3 grid, panel origins (2,2)(64,2)(126,2)(2,59)(64,59)(126,59),
#  whole figure 183 x 111 mm (3*55+2*7+2*2 = 183; 2*50+7+2*2 = 111).
# =====================================================================
library(ggplot2)
library(data.table)

d   <- fread(file.path(DATA, "ldsc_binned_scatter.tsv"))
est <- fread(file.path(DATA, "ldsc_log_estimates.tsv"))

est[, p_int := 2 * pnorm(-abs(gcov_int / gcov_int_se))]
est[, q_rg  := p.adjust(p,     "BH")]
est[, q_int := p.adjust(p_int, "BH")]

qtxt <- function(q) {
  if (q == 0) return("> 300**")
  v <- sprintf("%.1f", -log10(q))
  star <- if (q < 0.01) "**" else if (q < 0.05) "*" else " ns"
  paste0("= ", v, star)
}

disp <- c(MDD = "MDD", PTSD = "PTSD", AMD = "AMD", CATARACT = "Cataract")
want <- list(c("MDD", "PTSD"), c("MDD", "AMD"), c("MDD", "CATARACT"),
             c("PTSD", "AMD"), c("PTSD", "CATARACT"), c("AMD", "CATARACT"))
pal  <- c("#0098B6", "#F8D05B", "#F08072", "#F8B6B9", "#98A880", "#D090C5")
pt   <- 1 / .pt

base_theme <- theme_classic(base_size = 8, base_family = "sans") +
  theme(axis.text  = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 8),
        axis.line  = element_line(linewidth = 1 * pt, colour = "black"),
        axis.ticks = element_line(linewidth = 1 * pt, colour = "black"),
        plot.title = element_text(size = 8, face = "bold", hjust = 0.5,
                                  margin = margin(b = 1, unit = "mm")),
        plot.margin = margin(2, 2, 2, 2, "mm"))

mk <- function(i) {
  a <- want[[i]]
  s <- d[p1 == a[1] & p2 == a[2]][ldscore <= 100]
  e <- est[p1 == a[1] & p2 == a[2]]
  lab <- sprintf("rg = %.3f (SE %.3f)\n-log10(q) %s\nint. = %.3f (SE %.3f)\n-log10(q) %s",
                 e$rg, e$se, qtxt(e$q_rg), e$gcov_int, e$gcov_int_se, qtxt(e$q_int))
  ggplot(s, aes(ldscore, mean_z1z2)) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey55", linewidth = 0.3 * pt) +
    geom_point(shape = 16, size = 0.6, colour = pal[i], alpha = 0.85) +
    geom_smooth(aes(weight = n), method = "lm", se = FALSE,
                colour = "black", linewidth = 1 * pt) +
    annotation_custom(grid::rectGrob(x = 1, y = 1, width = 0.78, height = 0.42,
                                     just = c("right", "top"),
                                     gp = grid::gpar(col = NA, fill = "white", alpha = 0.85)),
                      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.6,
             size = 8 / .pt, lineheight = 0.95, family = "sans", label = lab) +
    scale_x_continuous(breaks = seq(0, 100, 20), limits = c(0, 100)) +
    labs(title = sprintf("%s \u00d7 %s", disp[a[1]], disp[a[2]]),
         x = "LD score",
         y = expression(Mean~z[1]%.%z[2])) +
    base_theme
}

W <- 55 / 25.4   # 55 mm
H <- 50 / 25.4   # 50 mm
for (i in 1:6) {
  p <- mk(i)
  f <- sprintf("Fig2_panel_%s", LETTERS[i])
  svg(file.path(OUT, paste0(f, ".svg")), width = W, height = H, family = "sans")
  print(p); dev.off()
  png(file.path(OUT, paste0(f, ".png")), width = 55, height = 50, units = "mm", res = 600,
      family = "sans", type = "windows", bg = "white")
  print(p); dev.off()
  tryCatch({ win.metafile(file.path(OUT, paste0(f, ".wmf")), width = W, height = H)
             print(p); dev.off() },
           error = function(e) message("WMF export failed for panel ", LETTERS[i]))
  cat("exported", f, "\n")
}
cat("done: 6 panels x (svg + png + wmf)\n")
