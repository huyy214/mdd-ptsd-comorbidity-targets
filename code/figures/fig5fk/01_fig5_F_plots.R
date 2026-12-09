# =====================================================================
#  Fig5 MD panels F & G  (delta-cadinene @ SLC12A5, 50 ns)
#    F  RMSD: protein backbone + ligand internal      56.3 x 29 mm
#    G  relocation timeline                           56.3 x 29 mm
#  Panel H = PyMOL binding-site render (F3_render.py + F3_crop.py).
#  The MD zone has two rows of three 56.3 x 29 mm panels:
#    F/G/H = delta-cadinene,  I/J/K = (+)-limonene (reserved, pending).
#  The occupancy bars were retired: per-residue occupancy is reported
#  in the text and as a supplementary table instead.
#  At 29 mm panel height a legend block does not fit, so the lines are
#  labelled directly in the plot (colour-matched text).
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

DAT <- P("fig5fk.data_dir")   # analysis tables of the delta-cadinene system (step 13_md)
TEAL <- "#0098B6"; CORAL <- "#F08072"
W <- 56.3; H <- 24

fr <- fread(file.path(DAT, "frames.tsv"))
ph <- fread(file.path(DAT, "phases.tsv"))
t_leave <- ph[phase == "docked_pocket", t_end_ns]
t_res   <- ph[phase == "final_groove", t_start_ns]
t_end   <- ph[phase == "final_groove", t_end_ns]

base <- theme_minimal(base_size = 8, base_family = "Arial") +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        axis.text = element_text(size = 8, colour = "black", family = "Arial"),
        axis.title = element_text(size = 8, colour = "black", family = "Arial"),
        axis.line = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        axis.ticks.length = unit(1, "mm"),
        plot.margin = margin(1, 2, 1, 1, "mm"))

# ---- F: RMSD ----
pF <- ggplot(fr, aes(t_ns)) +
  geom_line(aes(y = rmsd_backbone_nm), colour = TEAL, linewidth = 0.7) +
  geom_line(aes(y = lig_rmsd_internal_nm), colour = CORAL, linewidth = 0.7) +
  annotate("text", x = 49, y = 0.0715, hjust = 1, label = "Backbone",
           size = 8 / .pt, family = "Arial", colour = TEAL) +
  annotate("text", x = 26, y = 0.051, hjust = 1, label = "Ligand",
           size = 8 / .pt, family = "Arial", colour = CORAL) +
  scale_x_continuous(limits = c(0, 50), breaks = c(0, 25, 50), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(0, 0.08), breaks = c(0, 0.04, 0.08), expand = c(0, 0),
                     labels = function(v) sprintf("%.2f", v)) +
  labs(x = "Time (ns)", y = "RMSD (nm)") + base

# ---- G: relocation timeline ----
pG <- ggplot(fr, aes(t_ns)) +
  annotate("rect", xmin = t_res, xmax = t_end, ymin = 0, ymax = 3.1, fill = TEAL, alpha = 0.12) +
  annotate("segment", x = c(t_leave, t_res), xend = c(t_leave, t_res), y = 0, yend = 2.2,
           linetype = "dashed", colour = "grey30", linewidth = 0.3) +
  geom_line(aes(y = dist_to_docked_pocket_nm), colour = TEAL, linewidth = 0.7) +
  geom_line(aes(y = min_dist_to_protein_nm), colour = CORAL, linewidth = 0.7) +
  annotate("text", x = 1.5, y = 2.55, hjust = 0, label = "Pocket",
           size = 8 / .pt, family = "Arial", colour = TEAL) +
  annotate("text", x = t_res + 1.5, y = 2.08, hjust = 0, label = "Settles in groove",
           size = 8 / .pt, family = "Arial", colour = "grey20") +
  annotate("text", x = 49, y = 0.72, hjust = 1, label = "Min. to protein",
           size = 8 / .pt, family = "Arial", colour = CORAL) +
  scale_x_continuous(limits = c(0, 50), breaks = c(0, 25, 50), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(0, 3.1), breaks = 0:3, expand = c(0, 0)) +
  labs(x = "Time (ns)", y = "Distance (nm)") + base

# ---- axis alignment of F / G ----
# side-by-side panels: align the plot areas (y-axis line and x-axis baseline)
measure <- function(pl) {
  png(tempfile(fileext = ".png"), width = W, height = H, units = "mm", res = 600,
      type = "windows", family = "Arial")
  on.exit(dev.off(), add = TRUE)
  g <- ggplotGrob(pl)
  i <- g$layout$l[g$layout$name == "panel"][1]      # ggplot2 4.x: layout is a data.frame
  j <- g$layout$b[g$layout$name == "panel"][1]
  c(left   = sum(convertWidth(g$widths[seq_len(i - 1)], "mm", TRUE)),
    bottom = sum(convertHeight(g$heights[(j + 1):length(g$heights)], "mm", TRUE)))
}
mF <- measure(pF); mG <- measure(pG)
TGT <- pmax(mF, mG)
pad <- function(pl, m) theme(plot.margin = margin(1, 2, 1 + max(0, TGT["bottom"] - m["bottom"]),
                                                  1 + max(0, TGT["left"] - m["left"]), "mm"))
pF <- pF + pad(pF, mF); pG <- pG + pad(pG, mG)
aF <- measure(pF); aG <- measure(pG)
cat(sprintf("regions (mm): F left=%.2f bottom=%.2f | G left=%.2f bottom=%.2f\n",
            aF["left"], aF["bottom"], aG["left"], aG["bottom"]))

# ---- save ----
save_both <- function(pl, f) {
  svglite(file.path(OUT, paste0(f, ".svg")), width = W / 25.4, height = H / 25.4, bg = "white")
  print(pl); dev.off()
  png(file.path(OUT, paste0(f, ".png")), width = W, height = H, units = "mm", res = 600,
      family = "Arial", type = "windows", bg = "white")
  print(pl); dev.off()
}
save_both(pF, "Fig5_F_rmsd")
save_both(pG, "Fig5_G_timeline")
# remove the retired panel files so no stale SVG lingers
for (f in c("Fig5_F1_rmsd", "Fig5_F2_timeline", "Fig5_F3_occupancy")) {
  for (e in c(".svg", ".png")) { p <- file.path(OUT, paste0(f, e)); if (file.exists(p)) file.remove(p) }
}
cat("done\n")
