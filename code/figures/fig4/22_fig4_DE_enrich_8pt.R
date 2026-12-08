# =====================================================================
#  Fig4-D / Fig4-E  enrichment of the 10 protein targets (bar-chart
#  version, author's final style)
#  8 PT RESTYLE OF 2026-11-27 -- NOT the version in the submitted figure.
#  It belongs to the board "Fig4_183x220mm" that was built after the
#  plotting standard (8 pt, Arial, SVG) had been fixed; the final Fig4.tif
#  was exported from the older board with the bitmaps of
#  12_fig4_DE_enrich_submitted.R.
#
#  Ported from the project's gene-figure folder:
#  fig/<gene-figure folder>/Fig4_D_10.R (version of 2026-11-27 18:40).
#  Changes to the original: the input path comes from the repository
#  configuration and the outputs go to results/figures/fig4/restyle_8pt.
#  The plotting code is unchanged.
#
#  Left D = GO 115 x 114 mm | right E = KEGG 62 x 114 mm
#  Bar length = gene ratio (n / 10); bar colour = -log10(adjP)
#  Right of the bar: number of genes hit + red * for adjP < 0.05
#  White background, no grid
#  Fonts (checked against the plotting standard on 2026-11-27): Arial 8 pt
#  throughout (before: pathway names 4.2 pt, legend 5.4/5.8 pt, ticks 6 pt,
#  etc.), colour-bar ticks 10 pt. At 8 pt the pathway names no longer fit on
#  one line, therefore:
#    - GO pathway names are wrapped by their measured width (each line <= 60 mm)
#      and every row is as high as its number of lines (numeric y axis +
#      facets BP/CC/MF whose heights follow their content);
#    - the bar thickness is the same for all GO rows (0.52 text-line heights)
#      instead of following the row height.
#    Measured: one line of 8 pt text (lineheight = 1) is 3.0 mm; GO has 31 text
#    lines, line-spacing factor 0.84, 0.18 line between rows; a 114-mm-high
#    panel is needed.
#  Output: svglite SVG (inserted through PowerPoint COM) + 600 dpi PNG preview
#
#  Input : fig4.enrichr_10_all_tsv  enrichr_10_all.tsv
#  Output: results/figures/fig4/restyle_8pt/Fig4_D_GO10.svg / _preview.png     (panel D)
#          results/figures/fig4/restyle_8pt/Fig4_D_KEGG10.svg / _preview.png   (panel E)
#  Run: cd code/figures/fig4 && Rscript 22_fig4_DE_enrich_8pt.R
# =====================================================================
# ---- repository configuration loader (code/_common/repo_config.R) ----------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# Figure scripts keep their outputs under results/figures/<figure>
# (the shared loader points OUT to results/<STEP>).
OUT <- file.path(REPO, "results", "figures", STEP)
OUT <- file.path(OUT, "restyle_8pt")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SCRATCH <- file.path(P("scratch"), "figures", STEP)
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)

# Config values are either absolute paths or relative to the repository root
repo_path <- function(v) if (grepl("^[A-Za-z]:/", v) || startsWith(v, "/")) v else file.path(REPO, v)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(svglite)})
windowsFonts(Arial = windowsFont("Arial"))

E <- fread(repo_path(P("fig4.enrichr_10_all_tsv")))

FS <- 8; FSL <- 10; FF <- "Arial"; pt <- 1 / .pt     # body / legend ticks / family

clean <- function(x) trimws(sub("\\s*\\(GO:\\d+\\)$", "", x))

# ---- wrap by real text width (Arial 8 pt bold), measured on a Windows device ----
png(tempfile(fileext = ".png"), width = 600, height = 400, res = 300, type = "windows", family = "Arial")
tw <- function(s) grid::convertWidth(
  grid::grobWidth(grid::textGrob(s, gp = grid::gpar(fontfamily = FF, fontface = "bold", fontsize = FS))),
  "mm", valueOnly = TRUE)
wrapmm <- function(x, maxmm) vapply(x, function(str) {
  if (is.na(str) || !nzchar(str)) return("")
  words <- strsplit(str, " ", fixed = TRUE)[[1]]; lines <- character(0); cur <- ""
  for (w in words) {
    t <- if (nzchar(cur)) paste(cur, w) else w
    if (!nzchar(cur) || tw(t) <= maxmm) cur <- t else { lines <- c(lines, cur); cur <- w }
  }
  paste(c(lines, cur), collapse = "\n")
}, character(1), USE.NAMES = FALSE)
nlines <- function(x) lengths(strsplit(x, "\n", fixed = TRUE))

theme_bar <- function() theme_minimal(base_size = FS, base_family = FF) +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        axis.text.y = element_text(size = FS, colour = "black", lineheight = 0.84, face = "bold",
                                   family = FF),
        axis.text.x = element_text(size = FS, colour = "black", family = FF),
        axis.title.x = element_text(size = FS, family = FF),
        axis.line.x  = element_line(linewidth = 0.5 / .pt, colour = "black"),
        axis.ticks.x = element_line(linewidth = 0.4 / .pt, colour = "black"),
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        legend.text = element_text(size = FSL, family = FF),
        legend.title = element_text(size = FS, family = FF),
        legend.key.size = unit(2.4, "mm"),
        legend.key.height = unit(4.2, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(1.5, 1, 1, 1, "mm"))

grad <- function(barheight) scale_fill_gradientn(
  colours = c("#FBE3DE", "#F2A79B", "#E8796B", "#5FA8C0", "#00708A"),
  values = c(0, 0.25, 0.45, 0.75, 1),
  name = expression(-log[10](adjP)),
  # legend fonts come from the plot theme (ggplot2 >= 3.5 ignores label.theme / title.theme)
  guide = guide_colorbar(barwidth = unit(1.5, "mm"), barheight = unit(barheight, "mm")))

# ---------------- left: GO ----------------
go <- E[ont %in% c("BP", "CC", "MF")][order(adjP)]
go[, term := clean(term)]
go[, fold := n / query]
go[, nlogq := -log10(pmax(adjP, 1e-4))]
go[, sig := adjP < 0.05]
NSHOW <- 8
go10 <- go[, head(.SD, NSHOW), by = ont]
setorder(go10, ont, -nlogq)
go10[, lab := wrapmm(gsub("G protein-coupled receptor", "GPCR", term), 60)]

# layout: one text line = 1 unit; every row gets its number of lines plus a small padding
PAD <- 0.18
OFF <- c(BP = 0, CC = 1000, MF = 2000)        # keep the three blocks' y values disjoint
lay <- rbindlist(lapply(c("BP", "CC", "MF"), function(o) {
  s <- go10[ont == o][order(-nlogq)]           # top -> bottom
  h  <- nlines(s$lab) + PAD
  tot <- sum(h) + 2 * PAD
  yb <- tot - PAD - cumsum(h) + h / 2          # centre of each row, top row first
  data.table(ont = o, lab = s$lab, fold = s$fold, nlogq = s$nlogq, sig = s$sig, n = s$n,
             y = OFF[o] + yb, lo = OFF[o], hi = OFF[o] + tot)
}))
lay[, ont := factor(ont, levels = c("BP", "CC", "MF"))]
cat("GO lines per block:", paste(names(OFF), lay[, .(l = sum(nlines(lab))), by = ont]$l, collapse = " | "), "\n")

BAR <- 0.26                                     # half bar thickness (uniform, in line units)
p_go <- ggplot(lay) +
  geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi), fill = NA, colour = NA) +   # fixes facet height
  geom_rect(aes(xmin = 0, xmax = fold, ymin = y - BAR, ymax = y + BAR, fill = nlogq),
            colour = "black", linewidth = 0.25 / .pt) +
  geom_text(aes(x = 0.315, y = y, label = n), hjust = 0, size = FS / .pt,
            family = FF, colour = "grey25") +
  geom_text(data = lay[sig == TRUE], aes(x = 0.365, y = y, label = "*"), hjust = 0,
            size = FS / .pt, family = FF, colour = "#D62728", fontface = "bold") +
  geom_text(data = lay[sig == FALSE], aes(x = 0.365, y = y, label = "ns"), hjust = 0,
            size = FS / .pt, family = FF, colour = "grey45") +
  grad(28) +
  facet_grid(ont ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_continuous(breaks = lay$y, labels = lay$lab, expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 0.42), breaks = c(0, 0.1, 0.2, 0.3),
                     labels = function(v) format(v, nsmall = 1, trim = TRUE)) +
  labs(x = "Gene ratio (of 10 targets)", y = NULL, title = "GO enrichment (10 protein targets)",
       subtitle = "numbers = genes hit;  * adjP < 0.05") +
  theme_bar() +
  theme(strip.background = element_blank(),
        strip.text.y.left = element_text(size = FS, angle = 90, face = "bold", family = FF,
                                         margin = margin(r = 1, unit = "mm")),
        strip.placement = "outside",
        panel.spacing.y = unit(1, "mm"),
        plot.title = element_text(size = FS, face = "bold", hjust = 0, family = FF,
                                  margin = margin(b = 0.3, unit = "mm")),
        plot.subtitle = element_text(size = FS, hjust = 0, colour = "grey30", family = FF,
                                     margin = margin(b = 1.2, unit = "mm")),
        # titles start at the left edge of the whole plot: aligned with the panel edge, the
        # 51-mm KEGG title would run off the 62-mm picture
        plot.title.position = "plot", plot.subtitle.position = "plot",
        legend.position = "right")

# ---------------- right: KEGG ----------------
ke <- E[ont == "KEGG"][order(adjP)][1:10]
ke[, `:=`(fold = n / query, nlogq = -log10(pmax(adjP, 1e-4)), sig = adjP < 0.05)]
ke[, lab := wrapmm(term, 25)]
ke[, yid := factor(lab, levels = rev(lab))]
invisible(dev.off())                            # all labels measured; close the measuring device
cat("KEGG lines:", nlines(ke$lab), "\n")

p_kegg <- ggplot(ke, aes(fold, yid, fill = nlogq)) +
  geom_col(width = 0.52, colour = "black", linewidth = 0.25 / .pt) +
  geom_text(aes(x = 0.21, label = n), hjust = 0, size = FS / .pt,
            family = FF, colour = "grey25") +
  geom_text(data = ke[sig == TRUE], aes(x = 0.265, label = "*"), hjust = 0,
            size = FS / .pt, family = FF, colour = "#D62728", fontface = "bold") +
  geom_text(data = ke[sig == FALSE], aes(x = 0.265, label = "ns"), hjust = 0,
            size = FS / .pt, family = FF, colour = "grey45") +
  grad(22) +
  scale_x_continuous(limits = c(0, 0.31), breaks = c(0, 0.1, 0.2),
                     labels = function(v) format(v, nsmall = 1, trim = TRUE)) +
  labs(x = "Gene ratio (of 10 targets)", y = NULL, title = "KEGG enrichment (10 protein targets)",
       subtitle = "numbers = genes hit;  * adjP < 0.05") +
  theme_bar() +
  theme(plot.title = element_text(size = FS, face = "bold", hjust = 0, family = FF,
                                  margin = margin(b = 0.3, unit = "mm")),
        plot.subtitle = element_text(size = FS, hjust = 0, colour = "grey30", family = FF,
                                     margin = margin(b = 1.2, unit = "mm")),
        # titles start at the left edge of the whole plot: aligned with the panel edge, the
        # 51-mm KEGG title would run off the 62-mm picture
        plot.title.position = "plot", plot.subtitle.position = "plot",
        legend.position = "right")

save2 <- function(p, f, wmm, hmm) {
  svglite(file.path(OUT, paste0(f, ".svg")), width = wmm / 25.4, height = hmm / 25.4, bg = "white")
  print(p); dev.off()
  png(file.path(OUT, paste0(f, "_preview.png")), width = wmm, height = hmm, units = "mm", res = 600,
      family = "Arial", type = "windows", bg = "white")
  print(p); dev.off()
}
save2(p_go,   "Fig4_D_GO10",   115, 114)
save2(p_kegg, "Fig4_D_KEGG10",  62, 114)
cat("done\n")
