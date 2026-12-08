# =====================================================================
#  Supplementary Fig S3-S9: per-community GO/KEGG enrichment bar charts
#  (seven STRING communities, two panels each)
#
#  Ported from C:/gpa_run/md/fig/FigS_communities_bars.R (version of
#  2026-11-30, seven communities).  The copy of the script archived in the
#  project folder (fig/MD/FigS_communities_bars.R, 2026-11-28) is the older
#  six-community version; it did not produce the figures of the paper.
#
#  Changes to the original: paths come from the repository configuration,
#  outputs go to results/figures/figS, the selected terms of every panel
#  are written as TSV (for the checks), and the session info is written.
#  The selection and plotting code is unchanged.
#
#  Style = Fig4-D/E final: bar chart with gradient fill, BP / CC / MF
#  facets + KEGG panel side by side.  One figure per STRING community
#  (community 1 = Fig S3, ..., community 7 = Fig S9):
#    left  GO: facets BP / CC / MF, top 8 terms each (by p_BH)
#    right KEGG: top 10 terms
#  bars = gene ratio (hits / community size), fill = -log10(p_BH),
#  numbers = genes hit at bar end, * adjP < 0.05 (grey ns otherwise).
#  Data: data/figures/figS/annotation/comm{cid}_annotation_full.tsv (Enrichr).
#  Style: Arial 8 pt (legend text 10 pt), svglite SVG + 600 dpi PNG preview.
#  Output (results/figures/figS/):
#    FigS_comm{cid}_GO.svg      (105 x H mm)   left panel
#    FigS_comm{cid}_KEGG.svg    (75 x H mm)    right panel
#    FigS_comm{cid}_GO_preview.png, FigS_comm{cid}_KEGG_preview.png (600 dpi)
#    FigS_comm{cid}_plotted_data.tsv          terms and values of both panels
#    sessionInfo_02_figS_communities_bars.txt
#
#  Needs the Windows GDI graphics device (png type = "windows"), which is
#  used to measure the width of the term labels.
#  NOTE: keep comments in English (Rscript reads .R as GBK); \u escapes.
# =====================================================================
# ---- repository configuration loader (code/_common/repo_config.R) ----------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# Figure scripts keep their outputs under results/figures/<figure>
# (the shared loader points OUT to results/<STEP>).
OUT <- file.path(REPO, "results", "figures", STEP)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Config values are either absolute paths or relative to the repository root
repo_path <- function(v) if (grepl("^[A-Za-z]:/", v) || startsWith(v, "/")) v else file.path(REPO, v)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({library(ggplot2); library(data.table); library(svglite); library(grid)})
windowsFonts(Arial = windowsFont("Arial"))

ANN <- repo_path(P("figS.annotation_dir"))    # comm*_annotation_full.tsv, one per community
SIZE <- c("1" = 9, "2" = 16, "3" = 17, "4" = 26, "5" = 9, "6" = 9, "7" = 3)
FS <- 8; FSL <- 10; FF <- "Arial"; pt <- 1 / .pt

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
        plot.margin = margin(1, 1, 1, 1, "mm"),
        plot.title = element_text(size = FS, face = "bold", hjust = 0, family = FF,
                                  margin = margin(b = 0.3, unit = "mm")),
        plot.subtitle = element_text(size = FS, hjust = 0, colour = "grey30", family = FF,
                                     margin = margin(b = 1.2, unit = "mm")),
        plot.title.position = "plot", plot.subtitle.position = "plot")

# GO: horizontal colorbar below the panel (frees count space); KEGG: no legend
grad_go <- scale_fill_gradientn(
  colours = c("#FBE3DE", "#F2A79B", "#E8796B", "#5FA8C0", "#00708A"),
  values = c(0, 0.25, 0.45, 0.75, 1),
  limits = c(0, NA), breaks = scales::breaks_width(1),
  name = expression(-log[10](adjP)),
  guide = guide_colorbar(barwidth = unit(38, "mm"), barheight = unit(3, "mm")))
grad_ke <- scale_fill_gradientn(
  colours = c("#FBE3DE", "#F2A79B", "#E8796B", "#5FA8C0", "#00708A"),
  values = c(0, 0.25, 0.45, 0.75, 1),
  limits = c(0, NA), breaks = scales::breaks_width(1),
  name = expression(-log[10](adjP)),
  guide = guide_colorbar(barwidth = unit(24, "mm"), barheight = unit(3, "mm")))

# ---- label wrapping by real text width (device must be open) ----------------
png(tempfile(fileext = ".png"), width = 800, height = 600, res = 300,
    type = "windows", family = "Arial")
tw <- function(s, bold = TRUE) grid::convertWidth(
  grid::grobWidth(grid::textGrob(s, gp = grid::gpar(fontfamily = FF, fontface = if (bold) "bold" else "plain",
                                                    fontsize = FS))), "mm", valueOnly = TRUE)
wrapmm <- function(x, maxmm, bold = TRUE) vapply(x, function(str) {
  if (is.na(str) || !nzchar(str)) return("")
  words <- strsplit(str, " ", fixed = TRUE)[[1]]; lines <- character(0); cur <- ""
  for (w in words) {
    t <- if (nzchar(cur)) paste(cur, w) else w
    if (!nzchar(cur) || tw(t, bold) <= maxmm) cur <- t else { lines <- c(lines, cur); cur <- w }
  }
  paste(c(lines, cur), collapse = "\n")
}, character(1), USE.NAMES = FALSE)
nlines <- function(x) lengths(strsplit(x, "\n", fixed = TRUE))

# strip GO ids from terms (Enrichr adds "(GO:0001234)" suffixes)
strip_go <- function(x) vapply(x, function(s) {
  i <- regexpr("(GO:", s, fixed = TRUE)
  if (i > 0) trimws(substr(s, 1, i - 1)) else trimws(s)
}, character(1), USE.NAMES = FALSE)

PAD <- 0.18                                          # padding around each block, in line units
prep <- function(d, size, top_go, top_kegg, w_go, w_kegg) {
  d[, ont := fifelse(lib == "KEGG", "KEGG",
              fifelse(lib == "GO BP", "BP",
              fifelse(lib == "GO CC", "CC", "MF")))]
  d[, n := overlap_n]                               # geom_text count label
  d[, nlogq := -log10(pmax(p_BH, 1e-4))]             # cap: "p<1e-4" all share top colour
  d[, sig := p_BH < 0.05]
  d[, fold := overlap_n / size]
  out <- rbindlist(list(
    d[ont != "KEGG"][order(p_BH), head(.SD, top_go), by = ont],
    d[ont == "KEGG"][order(p_BH), head(.SD, top_kegg), by = ont]),
    use.names = TRUE)                                 # bind by column NAME, not position
  m_go <- max(out[ont != "KEGG"]$fold); m_ke <- max(out[ont == "KEGG"]$fold)
  out[ont != "KEGG", `:=`(x_cnt = m_go * 1.10, x_star = m_go * 1.28)]
  out[ont == "KEGG", `:=`(x_cnt = m_ke * 1.12, x_star = m_ke * 1.42)]
  out[ont == "KEGG", lab := wrapmm(strip_go(term), w_kegg, FALSE)]
  out[ont != "KEGG", lab := wrapmm(strip_go(term), w_go)]
  out[]
}
blocks <- function(dt, offs) {
  rbindlist(lapply(sort(unique(dt$ont)), function(o) {
    s <- dt[ont == o][order(-nlogq)]
    h <- nlines(s$lab) + PAD
    tot <- sum(h) + 2 * PAD
    yb <- tot - PAD - cumsum(h) + h / 2
    data.table(ont = o, lab = s$lab, fold = s$fold, n = s$n, nlogq = s$nlogq, sig = s$sig,
               x_cnt = s$x_cnt, x_star = s$x_star, y = offs[[o]] + yb, block_h = tot)
  }))
}

res <- list()
for (cid in names(SIZE)) {
  size <- SIZE[[cid]]
  d <- fread(file.path(ANN, sprintf("comm%d_annotation_full.tsv", as.integer(cid))))
  setnames(d, "library", "lib")   # column name `library` collides with base function in j-exprs
  d <- prep(d, size, top_go = 8, top_kegg = 10, w_go = 60, w_kegg = 40)
  lay <- blocks(d, offs = c(BP = 0, CC = 1000, MF = 2000, KEGG = 3000))
  # `sel = d` was added for the repository (plotted-data table below); it does not affect the plots
  res[[cid]] <- list(lay = lay, size = size, sel = d)
}
invisible(dev.off())                                 # all labels measured; close the device

BAR <- 0.26                                          # bar half-thickness, in line units
for (cid in names(SIZE)) {
  size <- SIZE[[cid]]
  L <- res[[cid]]$lay
  G <- L[ont != "KEGG"]; K <- L[ont == "KEGG"]
  m_go <- max(G$fold); m_ke <- max(K$fold)
  xg_max <- m_go * 1.62; xg_cnt <- m_go * 1.10; xg_star <- m_go * 1.30
  xk_max <- m_ke * 1.75; xk_cnt <- m_ke * 1.12; xk_star <- m_ke * 1.34

  p_go <- ggplot(G) +
    geom_rect(aes(xmin = 0, xmax = fold, ymin = y - BAR, ymax = y + BAR, fill = nlogq),
              colour = "black", linewidth = 0.25 / .pt) +
    geom_text(aes(x = x_cnt, y = y, label = n), hjust = 0, size = FS / .pt,
              family = FF, colour = "grey25") +
    geom_text(data = G[sig == TRUE], aes(x = x_star, y = y, label = "*"), hjust = 0,
              size = FS / .pt, family = FF, colour = "#D62728", fontface = "bold") +
    geom_text(data = G[sig == FALSE], aes(x = x_star, y = y, label = "ns"), hjust = 0,
              size = FS / .pt, family = FF, colour = "grey45") +
    grad_go +
    facet_grid(ont ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_y_continuous(breaks = G$y, labels = G$lab,
                       expand = expansion(mult = c(0.015, 0.015))) +
    scale_x_continuous(limits = c(0, xg_max), breaks = pretty(c(0, xg_max)),
                       labels = function(v) format(v, nsmall = 1, trim = TRUE)) +
    labs(x = "Gene ratio",
         y = NULL, title = sprintf("GO enrichment (%d community genes)", size),
         subtitle = "numbers = genes hit;  * adjP < 0.05") +
    theme_bar() +
    theme(strip.background = element_blank(),
          strip.text.y.left = element_text(size = FS, angle = 90, face = "bold", family = FF,
                                           margin = margin(r = 1, unit = "mm")),
          strip.placement = "outside",
          panel.spacing.y = unit(1.2, "mm"),
          legend.position = "bottom")

  p_ke <- ggplot(K) +
    geom_rect(aes(xmin = 0, xmax = fold, ymin = y - BAR, ymax = y + BAR, fill = nlogq),
              colour = "black", linewidth = 0.25 / .pt) +
    geom_text(aes(x = x_cnt, y = y, label = n), hjust = 0, size = FS / .pt,
              family = FF, colour = "grey25") +
    geom_text(data = K[sig == TRUE], aes(x = x_star, y = y, label = "*"), hjust = 0,
              size = FS / .pt, family = FF, colour = "#D62728", fontface = "bold") +
    geom_text(data = K[sig == FALSE], aes(x = x_star, y = y, label = "ns"), hjust = 0,
              size = FS / .pt, family = FF, colour = "grey45") +
    grad_ke +
    scale_x_continuous(limits = c(0, xk_max), breaks = pretty(c(0, xk_max)),
                       labels = function(v) format(v, nsmall = 1, trim = TRUE)) +
    scale_y_continuous(breaks = K$y, labels = K$lab,
                       expand = expansion(mult = c(0.015, 0.015))) +
    labs(x = "Gene ratio",
         y = NULL, title = sprintf("KEGG enrichment (%d community genes)", size),
         subtitle = "numbers = genes hit;  * adjP < 0.05") +
    theme_bar() +
    theme(legend.position = "bottom", legend.justification = "right")
  res[[cid]]$go <- p_go; res[[cid]]$ke <- p_ke
}

# ---- save: GO and KEGG panels as separate svglite SVGs (proven render path), plus
# ---- 600 dpi PNG previews; the supplementary figure combines them side by side ----
for (cid in names(SIZE)) {
  bhs <- res[[cid]]$lay[, .(bh = block_h[1]), by = ont]   # per-block totals
  H_go <- round(sum(bhs[ont != "KEGG"]$bh) * 3.0 + 30)
  H_ke <- round(bhs[ont == "KEGG"]$bh * 3.0 + 30)
  svglite(file.path(OUT, sprintf("FigS_comm%s_GO.svg", cid)),
          width = 105 / 25.4, height = H_go / 25.4, bg = "white")
  print(res[[cid]]$go); dev.off()
  svglite(file.path(OUT, sprintf("FigS_comm%s_KEGG.svg", cid)),
          width = 75 / 25.4, height = H_ke / 25.4, bg = "white")
  print(res[[cid]]$ke); dev.off()
  png(file.path(OUT, sprintf("FigS_comm%s_GO_preview.png", cid)),
      width = 105, height = H_go, units = "mm", res = 600,
      family = "Arial", type = "windows", bg = "white")
  print(res[[cid]]$go); dev.off()
  png(file.path(OUT, sprintf("FigS_comm%s_KEGG_preview.png", cid)),
      width = 75, height = H_ke, units = "mm", res = 600,
      family = "Arial", type = "windows", bg = "white")
  print(res[[cid]]$ke); dev.off()
  cat("comm", cid, "H_go =", H_go, " H_ke =", H_ke, "mm\n")
}

# ---- added for the repository: terms and values of every bar, in plotted order ----
# ---- (top to bottom); does not affect the figures ---------------------------------
for (cid in names(SIZE)) {
  d <- res[[cid]]$sel; L <- res[[cid]]$lay
  pd <- rbindlist(lapply(sort(unique(d$ont)), function(o) {
    s <- d[ont == o][order(-nlogq)]                   # same order as blocks()
    stopifnot(identical(s$lab, L[ont == o]$lab))
    data.table(figure = sprintf("Fig S%d", as.integer(cid) + 2), community = as.integer(cid),
               community_size = SIZE[[cid]], panel = if (o == "KEGG") "KEGG" else "GO", ontology = o,
               term = s$term, label = s$lab, overlap_n = s$overlap_n,
               overlap_genes = s$overlap_genes, gene_ratio = s$fold,
               p = sprintf("%.17g", s$p), p_BH = sprintf("%.17g", s$p_BH),   # full precision
               neg_log10_p_BH = s$nlogq, significant = s$sig, y = L[ont == o]$y)
  }))
  fwrite(pd, file.path(OUT, sprintf("FigS_comm%s_plotted_data.tsv", cid)), sep = "\t")
}

writeLines(capture.output(sessionInfo()),
           file.path(OUT, "sessionInfo_02_figS_communities_bars.txt"))
cat("done: 7 x (GO svg + KEGG svg + previews) ->", OUT, "\n")
