# =====================================================================
#  Fig4-B  gene x brain-region PP.H4 heatmap (plain colour scale)
#  SUBMITTED VERSION: this is the script that produced the bitmap of
#  panel B in the final figure (Fig4.tif, exported 2026-12-08 from the
#  board "Fig4_183x172mm_new" as 74 x 56 mm PNG).
#
#  Ported from the project's gene-figure folder, backup copy
#  fig/_backup_20261127_before_8pt/<gene-figure folder>/Fig4_B_heatmap.R
#  (version of 2026-11-25 16:03).  The later version of the same script
#  (2026-11-27, 8 pt, svglite SVG, vertical labels) is ported as
#  20_fig4_B_heatmap_8pt.R; it did not go into the submitted figure.
#
#  Changes to the original: the input path comes from the repository
#  configuration and the outputs go to results/figures/fig4/submitted.
#  The plotting code is unchanged (font family "sans", sizes 6-8 pt,
#  cairo svg() + 600 dpi png, 74 x 56 mm).
#
#  10 protein targets x 13 GTEx v8 brain regions, fill = PP.H4
#  colour scale: #0098B6 (teal, PP = 0) -> #F08072 (coral, PP = 1)
#  PP.H4 > 0.7 cells get "*"; NA = grey cell
#  rows ordered by the number of significant brain regions (descending);
#  columns in anatomical groups, labels at 45 degrees
#
#  Input : fig4.coloc_results_tsv  step2_eqtl_coloc_results.tsv
#  Output: results/figures/fig4/submitted/Fig4_B_heatmap.svg  (cairo; the
#          device turns text into glyph references, not usable as vector art)
#          results/figures/fig4/submitted/Fig4_B_heatmap.png  (600 dpi; the
#          file that was inserted into the figure board)
#  Run: cd code/figures/fig4 && Rscript 10_fig4_B_heatmap_submitted.R
# =====================================================================
# ---- repository configuration loader (code/_common/repo_config.R) ----------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# Figure scripts keep their outputs under results/figures/<figure>
# (the shared loader points OUT to results/<STEP>).
OUT <- file.path(REPO, "results", "figures", STEP)
OUT <- file.path(OUT, "submitted")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SCRATCH <- file.path(P("scratch"), "figures", STEP)
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)

# Config values are either absolute paths or relative to the repository root
repo_path <- function(v) if (grepl("^[A-Za-z]:/", v) || startsWith(v, "/")) v else file.path(REPO, v)
# ---------------------------------------------------------------------------
library(ggplot2); library(data.table); library(scales)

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

pt <- 1 / .pt
TEAL <- "#0098B6"; CORAL <- "#F08072"; GREY_NA <- "#E8E8E8"
MID <- "#7A9EC4"  # mid tone between teal and coral (greyish blue)

p <- ggplot(d, aes(tissue, symbol, fill = PP.H4)) +
  geom_tile(colour = "white", linewidth = 0.5 * pt) +
  geom_tile(data = d[is.na(PP.H4)], fill = GREY_NA, colour = "white",
            linewidth = 0.5 * pt) +
  # significant cells: "*" only (no numbers)
  geom_text(data = d[sig == TRUE], aes(label = "*"),
            size = 10 / .pt, family = "sans", colour = "white",
            fontface = "bold", show.legend = FALSE) +
  scale_fill_gradientn(
    colours = c(TEAL, MID, CORAL),
    values = c(0, 0.5, 1),
    limits = c(0, 1), na.value = GREY_NA,
    name = expression(PP.H[4]),
    guide = guide_colorbar(
      barwidth = unit(1.5, "mm"), barheight = unit(30, "mm"),
      ticks.colour = "black", frame.colour = "black",
      label.size = 6 / .pt, label.theme = element_text(size = 6, family = "sans"),
      direction = "vertical", title.position = "top",
      title.theme = element_text(size = 7, family = "sans"))) +
  scale_x_discrete(labels = lab) +
  labs(x = NULL, y = NULL, title = "PP.H4 by brain region") +
  theme_classic(base_size = 8, base_family = "sans") +
  theme(axis.text.x = element_text(size = 6, colour = "black", angle = 45,
                                    hjust = 1, vjust = 1, lineheight = 0.9),
        axis.text.y = element_text(size = 7.5, colour = "black", face = "bold"),
        axis.line  = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(size = 8, face = "bold", hjust = 0,
                                  margin = margin(b = 1, unit = "mm")),
        legend.position = "right",
        legend.justification = "center",
        plot.margin = margin(2, 1, 2, 1, "mm"))

svg(file.path(OUT, "Fig4_B_heatmap.svg"), width = 74 / 25.4, height = 56 / 25.4, family = "sans")
print(p); dev.off()
tryCatch({
  png(file.path(OUT, "Fig4_B_heatmap.png"), width = 74, height = 56, units = "mm", res = 600,
      family = "sans", type = "windows", bg = "white")
  print(p); dev.off()
}, error = function(e) message("PNG: ", conditionMessage(e)))
cat("done. sig cells:", d[!is.na(PP.H4) & PP.H4 > 0.7, .N],
    "| NA cells:", d[is.na(PP.H4), .N], "| total:", nrow(d), "\n")
