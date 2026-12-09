# =====================================================================
#  Fig5 MD panels I & J  ((+)-limonene @ SLC12A5, 50 ns)
#    I  RMSD: protein backbone + ligand internal      56.3 x 29 mm
#    J  relocation timeline                           56.3 x 29 mm
#  Same style as panels F / G (delta-cadinene); labels adapted to this
#  trajectory: the ligand occupies its docking cleft for ~10.6 ns, moves
#  to an adjacent groove until ~37.5 ns, then shuttles between the two
#  sites (returns at ~40 and ~49-50 ns; the last frame is back in the
#  docking cleft).  Min. distance 0.30-0.43 nm in every frame.
#  NOTE: keep comments in English (Rscript reads .R as GBK); \u escapes.
# =====================================================================
# ---- repository config loader -------------------------------------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")
# -------------------------------------------------------------------
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(svglite); library(grid)})
windowsFonts(Arial = windowsFont("Arial"))

DAT <- P("fig5fk.data_lim_dir")   # analysis tables of the (+)-limonene system (step 13_md)
TEAL <- "#0098B6"; CORAL <- "#F08072"
W <- 56.3; H <- 24
T_LEAVE <- 10.7; T_BACK <- 38.0          # leaves docking cleft / starts shuttling back

fr <- fread(file.path(DAT, "frames.tsv"))

base <- theme_minimal(base_size = 8, base_family = "Arial") +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        axis.text = element_text(size = 8, colour = "black", family = "Arial"),
        axis.title = element_text(size = 8, colour = "black", family = "Arial"),
        axis.line = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        axis.ticks.length = unit(1, "mm"),
        plot.margin = margin(1, 2, 1, 1, "mm"))

# ---- I: RMSD (limonene is more flexible: internal RMSD up to 0.14 nm) ----
pI <- ggplot(fr, aes(t_ns)) +
  geom_line(aes(y = rmsd_backbone_nm), colour = TEAL, linewidth = 0.7) +
  geom_line(aes(y = lig_rmsd_internal_nm), colour = CORAL, linewidth = 0.7) +
  annotate("text", x = 1.5, y = 0.144, hjust = 0, label = "Ligand",
           size = 8 / .pt, family = "Arial", colour = CORAL) +
  annotate("text", x = 49, y = 0.040, hjust = 1, label = "Backbone",
           size = 8 / .pt, family = "Arial", colour = TEAL) +
  scale_x_continuous(limits = c(0, 50), breaks = c(0, 25, 50), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(0, 0.15), breaks = c(0, 0.05, 0.10), expand = c(0, 0),
                     labels = function(v) sprintf("%.2f", v)) +
  labs(x = "Time (ns)", y = "RMSD (nm)") + base

# ---- J: relocation timeline ----
pJ <- ggplot(fr, aes(t_ns)) +
  annotate("rect", xmin = T_LEAVE, xmax = T_BACK - 0.5, ymin = 0, ymax = 1.6,
           fill = TEAL, alpha = 0.12) +
  annotate("segment", x = c(T_LEAVE, T_BACK), xend = c(T_LEAVE, T_BACK), y = 0, yend = 1.5,
           linetype = "dashed", colour = "grey30", linewidth = 0.3) +
  geom_line(aes(y = dist_to_docked_pocket_nm), colour = TEAL, linewidth = 0.7) +
  geom_line(aes(y = min_dist_to_protein_nm), colour = CORAL, linewidth = 0.7) +
  annotate("text", x = 0.8, y = 1.38, hjust = 0, label = "Docking site",
           size = 8 / .pt, family = "Arial", colour = TEAL) +
  annotate("text", x = 12.3, y = 0.90, hjust = 0, label = "Adjacent groove",
           size = 8 / .pt, family = "Arial", colour = "grey20") +
  annotate("text", x = 49.3, y = 1.42, hjust = 1, label = "Returns",
           size = 8 / .pt, family = "Arial", colour = "grey20") +
  annotate("text", x = 49.5, y = 0.50, hjust = 1, label = "Min. to protein",
           size = 8 / .pt, family = "Arial", colour = CORAL) +
  scale_x_continuous(limits = c(0, 50), breaks = c(0, 25, 50), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(0, 1.6), breaks = c(0, 0.5, 1.0, 1.5), expand = c(0, 0)) +
  labs(x = "Time (ns)", y = "Distance (nm)") + base

# ---- axis alignment of I / J (same routine as F / G) ----
measure <- function(pl) {
  png(tempfile(fileext = ".png"), width = W, height = H, units = "mm", res = 600,
      type = "windows", family = "Arial")
  on.exit(dev.off(), add = TRUE)
  g <- ggplotGrob(pl)
  i <- g$layout$l[g$layout$name == "panel"][1]
  j <- g$layout$b[g$layout$name == "panel"][1]
  c(left   = sum(convertWidth(g$widths[seq_len(i - 1)], "mm", TRUE)),
    bottom = sum(convertHeight(g$heights[(j + 1):length(g$heights)], "mm", TRUE)))
}
mI <- measure(pI); mJ <- measure(pJ)
TGT <- pmax(mI, mJ)
pad <- function(pl, m) theme(plot.margin = margin(1, 2, 1 + max(0, TGT["bottom"] - m["bottom"]),
                                                  1 + max(0, TGT["left"] - m["left"]), "mm"))
pI <- pI + pad(pI, mI); pJ <- pJ + pad(pJ, mJ)
cat(sprintf("regions (mm): I left=%.2f bottom=%.2f | J left=%.2f bottom=%.2f\n",
            measure(pI)[["left"]], measure(pI)[["bottom"]], measure(pJ)[["left"]], measure(pJ)[["bottom"]]))

save_both <- function(pl, f) {
  svglite(file.path(OUT, paste0(f, ".svg")), width = W / 25.4, height = H / 25.4, bg = "white")
  print(pl); dev.off()
  png(file.path(OUT, paste0(f, ".png")), width = W, height = H, units = "mm", res = 600,
      family = "Arial", type = "windows", bg = "white")
  print(pl); dev.off()
}
save_both(pI, "Fig5_I_rmsd")
save_both(pJ, "Fig5_J_timeline")
cat("done\n")
