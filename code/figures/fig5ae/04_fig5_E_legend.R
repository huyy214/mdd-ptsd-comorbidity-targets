# ---- repository config loader -------------------------------------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")
INDIR <- file.path(REPO, "data", "figures", "fig5ae")
# -------------------------------------------------------------------
# =====================================================================
#  Fig5-E colour legend: horizontal bar for the docking-energy strip
#  coral (strong, <= -7) -> light grey -> teal (weak, >= -3.5)
#  Same scale as Fig5_E_dockstrip.R. Output: Fig5_E_legend.svg, 70 x 13 mm
#  The legend is extracted from a throw-away plot with cowplot::get_legend(),
#  so no stray panel area is drawn.
#  NOTE: keep comments in English; Greek/special chars as \u escapes
# =====================================================================
suppressMessages({library(ggplot2); library(svglite); library(cowplot); library(grid)})
windowsFonts(Arial = windowsFont("Arial"))

TEAL <- "#0098B6"; CORAL <- "#F08072"; MID <- "#E8E2DA"
d <- data.frame(x = seq(-7, -3.5, length.out = 900), y = 1)

p <- ggplot(d, aes(x, y, fill = x)) +
  geom_tile() +
  scale_fill_gradient2(
    low = CORAL, mid = MID, high = TEAL, midpoint = -5.25, limits = c(-7, -3.5),
    breaks = c(-7, -6, -5, -3.5),
    labels = c("\u2264\u22127", "\u22126", "\u22125", "\u2265\u22123.5"),
    name = "\u0394G (kcal/mol)",   # plain string: plotmath fails on the implicit pdf device
  guide = guide_colourbar(barwidth = unit(150, "mm"), barheight = unit(2.0, "mm"),
                          ticks = FALSE, display = "raster", nbin = 300,   # smooth gradient; text/ticks stay vector
                          frame.colour = "black", frame.linewidth = 0.3,
                          title.position = "top", title.hjust = 0.5)) +
  scale_x_continuous(limits = c(-7, -3.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.5, 1.5), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8, base_family = "Arial") +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(), axis.ticks = element_blank(),
        legend.position = "bottom",
        # colour-bar tick labels are "legend ticks" -> 10 pt (plotting standard); title stays 8 pt
        legend.text = element_text(size = 10, family = "Arial", colour = "black"),
        legend.title = element_text(size = 8, family = "Arial", colour = "black"),
        legend.key.height = unit(2.0, "mm"),
        legend.key.width = unit(150, "mm"),
        legend.box.margin = margin(0, 0, 0, 0, "mm"),
        legend.margin = margin(0, 0, 0, 0, "mm"))

# get_legend() measures text, so it needs an Arial-capable device open
png(tempfile(fileext = ".png"), width = 800, height = 600, res = 150,
    type = "windows", family = "Arial")
leg <- cowplot::get_legend(p)          # legend grob only
invisible(dev.off())
W <- 175; H <- 12     # full E-zone width; 12 mm slot on the 219.5 board
# draw inside an explicitly opened device (each device measures its own text);
# plotmath titles fail on an implicitly opened pdf device ("PDF CID font")
svglite(file.path(OUT, "Fig5_E_legend.svg"), width = W / 25.4, height = H / 25.4, bg = "white")
grid.newpage(); grid.draw(leg); dev.off()
png(file.path(OUT, "Fig5_E_legend.png"), width = W, height = H, units = "mm", res = 600,
    family = "Arial", type = "windows", bg = "white")
grid.newpage(); grid.draw(leg); dev.off()
cat("done\n")
