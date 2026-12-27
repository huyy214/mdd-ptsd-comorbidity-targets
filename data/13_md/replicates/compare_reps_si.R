# compare_reps_si.R - the three MD replicates drawn together for the SUPPLEMENT (2026-12-23):
# same panels as compare_reps.R, but 170 mm wide, the width at which the figures of the supplementary docx sit
# (page 215.9 x 279.4 mm, text width 183.9 mm, existing figures 170 and 168 mm). Fonts stay Arial 8 pt.
# Output names ASCII only: Rscript reads this file as GBK and mangles non-ASCII paths (2026-12-23).
# Top: rows = ligands, columns = backbone RMSD, minimum heavy-atom distance ligand-protein, ligand RMSD to the
# docked pose, distance of the ligand centroid to the centre of pocket 1, heavy atoms of the ligand within 3 A of an
# alpha sphere of pocket 1. Bottom: for every replicate the frames in which the ligand is in pocket 1 (grey: outside).
# Replicate 1 = analysis/, replicate 2 = analysis_rep2/, replicate 3 = analysis_rep3/.
# Run (cwd anywhere): D:/R-4.6.0/bin/Rscript.exe compare_reps.R     (comments in English only)
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(svglite); library(cowplot); library(patchwork)})
windowsFonts(Arial = windowsFont("Arial"))
B <- "C:/gpa_run/repo_work/md_b3glct"
DIRS <- c("Replicate 1" = "analysis", "Replicate 2" = "analysis_rep2", "Replicate 3" = "analysis_rep3")
COLS <- c("Replicate 1" = "#F08072", "Replicate 2" = "#0098B6", "Replicate 3" = "#6A3D9A")
OUTSIDE <- "#D9D9D9"
FS <- 8
LIGS <- list(list(name = "limonene", label = "(+)-Limonene", n = 10L), list(name = "dcadinol", label = "\u03b4-Cadinol", n = 16L))
blank_axis <- theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())
base <- theme_minimal(base_size = FS, base_family = "Arial") +
  theme(panel.grid = element_blank(), panel.background = element_rect(fill = "white", colour = NA),
        axis.text = element_text(size = FS, colour = "black", family = "Arial"),
        axis.title = element_text(size = FS, colour = "black", family = "Arial"),
        axis.line = element_line(colour = "black", linewidth = 0.4), axis.ticks = element_line(colour = "black", linewidth = 0.4),
        axis.ticks.length = unit(1, "mm"), plot.margin = margin(3, 1.5, 2, 2, "mm"),
        plot.title = element_text(size = FS, colour = "black", family = "Arial", hjust = 0, margin = margin(b = 1.5, unit = "mm")),
        legend.position = "none", legend.direction = "horizontal", legend.text = element_text(size = FS, family = "Arial"),
        legend.key.width = unit(4, "mm"), legend.key.height = unit(3, "mm"), legend.title = element_blank())
# scales are made anew for every plot (a scale object keeps the state of the plot it was used in)
xs <- function() scale_x_continuous(limits = c(0, 50), breaks = c(0, 25, 50), expand = expansion(mult = c(0.015, 0.015)))
cols <- function() scale_colour_manual(values = COLS, breaks = names(COLS), name = "replicates")

load <- function(name) rbindlist(lapply(names(DIRS), function(r) {
  d <- fread(file.path(B, DIRS[[r]], name, "in_pocket.tsv"))
  f <- fread(file.path(B, DIRS[[r]], name, "frames.tsv"))
  stopifnot(nrow(d) == nrow(f), all(d$t_ns == f$t_ns))
  d[, `:=`(rep = r, rmsd_backbone_nm = f$rmsd_backbone_nm, min_dist_to_protein_nm = f$min_dist_to_protein_nm)]
}), use.names = TRUE)

# column = list(data column, label, upper limit, breaks); the same limits for the two ligands
PANELS <- list(
  list("rmsd_backbone_nm", "Backbone RMSD (nm)", 0.30, c(0, 0.15, 0.30)),
  list("min_dist_to_protein_nm", "Min. distance (nm)", 0.50, c(0, 0.25, 0.50)),
  list("ligand_rmsd_to_docked_pose_A", "Ligand RMSD (nm)", 1.4, c(0, 0.5, 1.0)),
  list("ligand_centroid_to_pocket1_centroid_A", "Centroid to pocket 1 (nm)", 1.4, c(0, 0.5, 1.0)),
  list("n_heavy_in_pocket1", "Heavy atoms in pocket 1", NA, NA))
plots <- list(); strips <- list()
for (L in LIGS) {
  both <- load(L$name)
  both[, rep := factor(rep, levels = names(DIRS))]
  both[, inside := factor(ifelse(in_pocket1 == 1, as.character(rep), "outside pocket 1"), levels = c(names(DIRS), "outside pocket 1"))]
  for (k in seq_along(PANELS)) {
    p <- PANELS[[k]]
    col <- p[[1]]
    d <- copy(both)
    if (grepl("_A$", col)) set(d, j = col, value = d[[col]] / 10)            # A to nm
    lim <- p[[3]]; brk <- p[[4]]
    if (is.na(lim)) { lim <- L$n; brk <- c(0, L$n / 2, L$n) }
    g <- ggplot(d, aes(t_ns, .data[[col]], colour = rep)) + geom_line(linewidth = 0.4, lineend = "round") + cols() + xs() +
      scale_y_continuous(limits = c(0, lim), breaks = brk, expand = expansion(mult = c(0, 0))) +
      labs(x = "Time (ns)", y = p[[2]]) + base
    if (k == 1) g <- g + labs(title = L$label)
    plots[[length(plots) + 1]] <- g
  }
  # the frames in pocket 1 of every replicate, one strip each
  last <- identical(L, LIGS[[length(LIGS)]])
  s <- ggplot(both, aes(t_ns, rep, fill = inside)) +
    geom_tile(width = 0.1, height = 0.7) +
    scale_fill_manual(values = c(COLS, "outside pocket 1" = OUTSIDE), drop = FALSE) +
    scale_y_discrete(limits = rev(names(DIRS)), labels = rev(sub("Replicate", "Rep.", names(DIRS)))) + xs() +
    labs(x = "Time (ns)", y = NULL, title = L$label) + base +
    theme(axis.line = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(size = 7),
          axis.text.x = if (last) element_text(size = FS, colour = "black", family = "Arial") else element_blank(),
          axis.title.x = if (last) element_text(size = FS, colour = "black", family = "Arial") else element_blank(),
          axis.ticks.x = element_line(colour = "black", linewidth = 0.4), axis.line.x = element_line(colour = "black", linewidth = 0.4),
          axis.line.y = element_blank(), panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.4))
  strips[[length(strips) + 1]] <- s
}
# the legend of the whole figure: the replicates as lines and "outside pocket 1" as a grey square, side by side.
# It is drawn from a small table of its own (a level that does not occur in the data gets an empty key) with two scales
# of different names (so that the legends are not merged) in one plot (so that nested layouts keep both).
key <- data.table(t_ns = c(1, 2, 3), y = 0.5, rep = factor(names(COLS), levels = names(COLS)),
                  inside = factor(c("Replicate 1", "outside pocket 1", "Replicate 3"), levels = c(names(COLS), "outside pocket 1")))
leg <- get_legend(ggplot(key, aes(t_ns, y)) +
  geom_tile(aes(fill = inside), width = 0.1, height = 1) +
  geom_line(aes(colour = rep), linewidth = 0.8) + cols() +
  scale_fill_manual(values = c(COLS, "outside pocket 1" = OUTSIDE), limits = c(names(COLS), "outside pocket 1"),
                    breaks = "outside pocket 1", labels = c("outside pocket 1" = "Outside pocket 1"), drop = FALSE,
                    name = "in pocket 1") +
  base + theme(legend.position = "top", legend.box = "horizontal", legend.spacing.x = unit(6, "mm"),
               plot.margin = margin(0, 0, 0, 0, "mm")) + blank_axis)
pw <- (wrap_plots(plots, ncol = 5) / strips[[1]] / strips[[2]]) + plot_layout(heights = c(10, 1.15, 1.6))
g <- plot_grid(leg, pw, ncol = 1, align = "none", axis = "none", rel_heights = c(1, 36))
svglite(file.path(B, "analysis_rep3", "rep1_rep2_rep3_si170.svg"), width = 170 / 25.4, height = 115 / 25.4, bg = "white")
print(g); dev.off()
png(file.path(B, "analysis_rep3", "rep1_rep2_rep3_si170.png"), width = 170, height = 115, units = "mm", res = 600,
    family = "Arial", type = "windows", bg = "white")
print(g); dev.off()
cat("done\n")
