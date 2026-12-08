# =====================================================================
#  Fig4-B  gene x brain-region PP.H4 heatmap (plain colour scale)
#  8 PT RESTYLE OF 2026-11-27 -- NOT the version in the submitted figure.
#  It belongs to the board "Fig4_183x220mm" that was built after the
#  plotting standard (8 pt, Arial, SVG) had been fixed; the final Fig4.tif
#  was exported from the older board with the bitmaps of 10_fig4_B_heatmap_submitted.R.
#
#  Ported from the project's gene-figure folder:
#  fig/<gene-figure folder>/Fig4_B_heatmap.R (version of 2026-11-27 18:17).
#  Changes to the original: the input path comes from the repository
#  configuration and the outputs go to results/figures/fig4/restyle_8pt.
#  The plotting code is unchanged.
#
#  10 protein targets x 13 GTEx v8 brain regions, fill = PP.H4
#  colour scale: #0098B6 (teal, PP = 0) -> #F08072 (coral, PP = 1), author's final choice
#  PP.H4 > 0.7 cells get "*"; NA = grey cell
#  rows ordered by the number of significant brain regions (descending);
#  columns in anatomical groups
#  Fonts (checked against the plotting standard on 2026-11-27): Arial throughout;
#  axis labels 8 pt (before: x 6 / y 7.5 pt); colour-bar ticks 10 pt (before 6 pt);
#  colour-bar title 8 pt.
#  Labels vertical (at 8 pt, 45-degree labels need a column pitch of at least
#  4 mm to avoid overlap; 13 columns do not fit). Size 68 x 57 mm (slot B).
#  Output: svglite SVG (vector, inserted through PowerPoint COM) + 600 dpi PNG preview
#
#  Input : fig4.coloc_results_tsv  step2_eqtl_coloc_results.tsv
#  Output: results/figures/fig4/restyle_8pt/Fig4_B_heatmap.svg
#          results/figures/fig4/restyle_8pt/Fig4_B_heatmap_preview.png
#  Run: cd code/figures/fig4 && Rscript 20_fig4_B_heatmap_8pt.R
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

d <- fread(repo_path(P("fig4.coloc_results_tsv")))
target10 <- c("CD40","SLC12A5","DRD2","TRAF3","LRFN5",
              "TMEM106B","BAG5","B3GALTL","CNTF","MED19")
d <- d[symbol %in% target10]

all_tissues <- c("Amygdala","Anterior_cingulate_cortex_BA24","Caudate_basal_ganglia",
                 "Cerebellar_Hemisphere","Cerebellum","Cortex","Frontal_Cortex_BA9",
                 "Hippocampus","Hypothalamus","Nucleus_accumbens_basal_ganglia",
                 "Putamen_basal_ganglia","Spinal_cord_cervical_c-1","Substantia_nigra")
grid <- CJ(symbol = target10, tissue = all_tissues)
d <- merge(grid, d[, .(symbol, tissue, PP.H4)], by = c("symbol","tissue"), all.x = TRUE)

d[, sig := PP.H4 > 0.7]
ord <- d[, .(n_sig = sum(sig, na.rm = TRUE)), by = symbol][order(-n_sig, symbol)]
d[, symbol := factor(symbol, levels = ord$symbol)]

grp <- c(
  "Cortex", "Frontal_Cortex_BA9", "Anterior_cingulate_cortex_BA24",
  "Hippocampus", "Amygdala",
  "Caudate_basal_ganglia", "Putamen_basal_ganglia", "Nucleus_accumbens_basal_ganglia",
  "Cerebellum", "Cerebellar_Hemisphere",
  "Hypothalamus",
  "Spinal_cord_cervical_c-1", "Substantia_nigra")
d[, tissue := factor(tissue, levels = grp)]

lab <- c("Cortex", "Frontal BA9", "ACC BA24",
         "Hippocampus", "Amygdala",
         "Caudate", "Putamen", "N. accumbens",
         "Cerebellum", "Cbl. hemis.",
         "Hypothalamus", "Spinal cord", "Subst. nigra")
names(lab) <- grp

FS <- 8; FSL <- 10; FF <- "Arial"          # body text / legend ticks / font family
pt <- 1 / .pt
TEAL <- "#0098B6"; CORAL <- "#F08072"; GREY_NA <- "#E8E8E8"
MID <- "#7A9EC4"  # mid tone between teal and coral (greyish blue)

p <- ggplot(d, aes(tissue, symbol, fill = PP.H4)) +
  geom_tile(colour = "white", linewidth = 0.5 * pt) +
  geom_tile(data = d[is.na(PP.H4)], fill = GREY_NA, colour = "white",
            linewidth = 0.5 * pt) +
  # significant cells: "*" only (no numbers)
  geom_text(data = d[sig == TRUE], aes(label = "*"),
            size = FS / .pt, family = FF, colour = "white",
            fontface = "bold", show.legend = FALSE) +
  scale_fill_gradientn(
    colours = c(TEAL, MID, CORAL),
    values = c(0, 0.5, 1),
    limits = c(0, 1), na.value = GREY_NA,
    name = expression(PP.H[4]),
    # legend fonts go through the plot theme (ggplot2 >= 3.5 ignores label.theme / title.theme)
    guide = guide_colorbar(
      barwidth = unit(1.5, "mm"), barheight = unit(30, "mm"),
      direction = "vertical", title.position = "top")) +
  # no expansion around the grid: the full width is needed for the 13 columns
  scale_x_discrete(labels = lab, expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "PP.H4 by brain region") +
  theme_classic(base_size = FS, base_family = FF) +
  theme(axis.text.x = element_text(size = FS, colour = "black", angle = 90,
                                   hjust = 1, vjust = 0.5, lineheight = 0.9, family = FF),
        axis.text.y = element_text(size = FS, colour = "black", face = "bold", family = FF),
        axis.line  = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(size = FS, face = "bold", hjust = 0, family = FF,
                                  margin = margin(b = 1, unit = "mm")),
        legend.position = "right",
        legend.justification = "center",
        legend.text = element_text(size = FSL, colour = "black", family = FF),
        legend.title = element_text(size = FS, colour = "black", family = FF),
        legend.margin = margin(0, 0, 0, 0, "mm"),
        legend.box.margin = margin(0, 0, 0, 0, "mm"),
        plot.margin = margin(1.5, 1, 1, 1, "mm"))

W <- 68; H <- 57
svglite(file.path(OUT, "Fig4_B_heatmap.svg"), width = W / 25.4, height = H / 25.4, bg = "white")
print(p); dev.off()
png(file.path(OUT, "Fig4_B_heatmap_preview.png"), width = W, height = H, units = "mm", res = 600,
    family = "Arial", type = "windows", bg = "white")
print(p); dev.off()
cat("done. sig cells:", d[!is.na(PP.H4) & PP.H4 > 0.7, .N],
    "| NA cells:", d[is.na(PP.H4), .N], "| total:", nrow(d), "\n")
