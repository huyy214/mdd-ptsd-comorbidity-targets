# compare_reps_by_rep.R - the supplement figures of the three MD replicates, ONE FIGURE PER REPLICATE (2026-12-23).
# Rows = (+)-Limonene and delta-Cadinol; columns = backbone RMSD, minimum ligand-protein heavy-atom distance, ligand
# RMSD to the docked pose, ligand centroid to the centre of pocket 1, heavy atoms of the ligand within 3 A of an alpha
# sphere of pocket 1 (dashed line = half of the heavy atoms, the cut of section 2.9). The y limits are the same in the
# three figures and equal to those of the joint comparison figure, so that the figures can be read side by side.
# 170 mm wide (the width at which the figures of the supplementary docx sit), Arial 8 pt, single line per panel.
# Output names ASCII only: Rscript reads this file as GBK (pitfall of 2026-12-23).
# Run: "D:/R-4.6.0/bin/Rscript.exe" compare_reps_by_rep.R     (comments in English only)
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(svglite); library(patchwork)})
windowsFonts(Arial = windowsFont("Arial"))
B <- "C:/gpa_run/repo_work/md_b3glct"
DIRS <- c("Rep. 1" = "analysis", "Rep. 2" = "analysis_rep2", "Rep. 3" = "analysis_rep3")
TEAL <- "#0098B6"; GREY <- "#4D4D4D"
FS <- 8
LIGS <- list(list(name = "limonene", label = "(+)-Limonene", n = 10L), list(name = "dcadinol", label = "\u03b4-Cadinol", n = 16L))
base <- theme_minimal(base_size = FS, base_family = "Arial") +
  theme(panel.grid = element_blank(), panel.background = element_rect(fill = "white", colour = NA),
        axis.text = element_text(size = FS, colour = "black", family = "Arial"),
        axis.title = element_text(size = FS, colour = "black", family = "Arial"),
        axis.line = element_line(colour = "black", linewidth = 0.4), axis.ticks = element_line(colour = "black", linewidth = 0.4),
        axis.ticks.length = unit(1, "mm"), plot.margin = margin(3, 1.5, 2, 2, "mm"),
        plot.title = element_text(size = FS, colour = "black", family = "Arial", hjust = 0, margin = margin(b = 1.5, unit = "mm")),
        legend.position = "none")
# Axis titles are the plain words with their real meaning, no abbreviations or coined short forms (the user, 2026-12-23:
# "Min. distance" and "Ligand RMSD" said neither what was measured nor what it was measured against); the exact
# definitions go into the captions of the supplementary figures.
PANELS <- list(
  list("rmsd_backbone_nm", "Backbone RMSD (nm)", 0.30, c(0, 0.15, 0.30)),
  list("min_dist_to_protein_nm", "Distance to protein (nm)", 0.50, c(0, 0.25, 0.50)),
  list("ligand_rmsd_to_docked_pose_A", "RMSD to docked pose (nm)", 1.4, c(0, 0.5, 1.0)),
  list("ligand_centroid_to_pocket1_centroid_A", "Centroid to pocket 1 (nm)", 1.4, c(0, 0.5, 1.0)),
  list("n_heavy_in_pocket1", "Heavy atoms in pocket 1", NA, NA))
for (i in seq_along(DIRS)) {
  plots <- list()
  for (L in LIGS) {
    fr <- fread(file.path(B, DIRS[[i]], L$name, "frames.tsv"))
    ip <- fread(file.path(B, DIRS[[i]], L$name, "in_pocket.tsv"))
    stopifnot(nrow(fr) == nrow(ip), all(fr$t_ns == ip$t_ns))
    d <- copy(ip)
    d[, `:=`(rmsd_backbone_nm = fr$rmsd_backbone_nm, min_dist_to_protein_nm = fr$min_dist_to_protein_nm)]
    for (k in seq_along(PANELS)) {
      p <- PANELS[[k]]
      col <- p[[1]]
      if (grepl("_A$", col)) set(d, j = col, value = d[[col]] / 10)            # A to nm
      lim <- p[[3]]; brk <- p[[4]]
      if (is.na(lim)) { lim <- L$n; brk <- c(0, L$n / 2, L$n) }
      g <- ggplot(d, aes(t_ns, .data[[col]])) +
        { if (!is.na(p[[3]])) geom_line(colour = TEAL, linewidth = 0.4, lineend = "round") else
          geom_hline(yintercept = L$n / 2, linetype = "dashed", colour = GREY, linewidth = 0.3) } +
        { if (is.na(p[[3]])) geom_line(colour = TEAL, linewidth = 0.4, lineend = "round") } +
        scale_x_continuous(limits = c(0, 50), breaks = c(0, 25, 50), expand = expansion(mult = c(0.015, 0.015))) +
        scale_y_continuous(limits = c(0, lim), breaks = brk, expand = expansion(mult = c(0, 0))) +
        labs(x = "Time (ns)", y = p[[2]]) + base
      if (k == 1) g <- g + labs(title = L$label)
      plots[[length(plots) + 1]] <- g
    }
  }
  g <- wrap_plots(plots, ncol = 5)
  for (ext in c("svg", "png")) {
    if (ext == "svg") svglite(file.path(B, "analysis_rep3", sprintf("si_rep%d.svg", i)), width = 170 / 25.4, height = 100 / 25.4, bg = "white")
    else png(file.path(B, "analysis_rep3", sprintf("si_rep%d.png", i)), width = 170, height = 100, units = "mm", res = 600,
             family = "Arial", type = "windows", bg = "white")
    print(g); dev.off()
  }
  cat(sprintf("replicate %d: si_rep%d written 170 x 100 mm\n", i, i))
}
cat("done\n")
