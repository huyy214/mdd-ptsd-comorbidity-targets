# ---- repository config loader -------------------------------------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")
INDIR <- file.path(REPO, "data", "figures", "fig5ae")
# -------------------------------------------------------------------
# =====================================================================
#  Fig5-E  SLC12A5 x 8 constituents: one-row heatmap strip (binding energy)
#  8 tiles ordered by binding strength (most negative first). Tile fill = the
#  coral-to-teal docking-score gradient; the gradient legend bar sits below the
#  strip on the board (the colour encodes the binding energy).
#  2026-12-09: axis expansion fixed (add = 0.5) so the end tile and its label
#  are no longer clipped; the phase bands in panels G/J were removed.
#  Output: Fig5_E_dockstrip.svg (svglite, Arial) + PNG, 157 x 16 mm
#  The 8 PyMOL renders are inserted separately below the strip (python-pptx),
#  aligned tile-by-tile to the heatmap columns.
#  NOTE: keep comments in English (Rscript reads .R as GBK on this machine);
#        Greek letters must be written as \u escapes, never as literal UTF-8.
# =====================================================================
suppressMessages({library(ggplot2); library(svglite)})
windowsFonts(Arial = windowsFont("Arial"))

lev <- c("\u03b4-Cadinene", "\u03b4-Cadinol", "Myrcene", "Cyclofenchene",
         "\u03b2-Pinene", "\u03b1-Pinene", "(+)-Limonene", "Germacrene D")
d <- data.frame(lig = factor(lev, levels = lev),   # left = strongest
                dg = c(-6.79, -6.41, -5.53, -5.42, -5.33, -5.30, -5.29, -4.05))

TEAL <- "#0098B6"; CORAL <- "#F08072"; MID <- "#E8E2DA"

p <- ggplot(d, aes(lig, fill = dg)) +
  geom_tile(aes(y = 0.5), colour = "white", linewidth = 0.8, height = 1) +
  geom_text(aes(y = 0.5, label = sprintf("%.2f", dg)), size = 8 / .pt, family = "Arial",
            colour = "black", fontface = "bold") +
  scale_fill_gradient2(low = CORAL, mid = MID, high = TEAL,
                       midpoint = -5.25, limits = c(-7, -3.5),
                       oob = scales::squish, na.value = "grey90",
                       guide = "none") +
  scale_x_discrete(expand = expansion(mult = 0, add = 0.5)) +   # flush tiles, end labels inboard
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8, base_family = "Arial") +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        axis.text.x.bottom = element_text(size = 8, colour = "black", family = "Arial"),
        axis.text.y = element_blank(),        # the 0.00..1.00 tick numbers carry no meaning
        axis.ticks = element_blank(),
        axis.line = element_blank(),
        legend.position = "none",
        plot.margin = margin(1, 4, 1, 1, "mm"))   # right margin: "Germacrene D" overhangs its tile

W <- 175; H <- 12     # full E-zone width, one row of 8 tiles (12 mm for the 219.5 board)
svglite(file.path(OUT, "Fig5_E_dockstrip.svg"), width = W / 25.4, height = H / 25.4, bg = "white")
print(p); dev.off()
png(file.path(OUT, "Fig5_E_dockstrip.png"), width = W, height = H, units = "mm", res = 600,
    family = "Arial", type = "windows", bg = "white")
print(p); dev.off()
cat("done\n")
