# =====================================================================
# SUPERSEDED version of Fig 3 A-C: the three Manhattan tracks in one patchwork figure.
# Ported from: <project>/fig/placo/Fig3_manhattan.R (version of 2026-11-24)
#
# Inputs : <fig3.placo_results_full>
#        : data/figures/fig3/fuma_loci.tsv
#        : data/figures/fig3/key_shared_snvs.tsv
# Outputs: results/figures/fig3/legacy/Fig3_manhattan.tiff, Fig3_manhattan_preview.png
# Config : fig3.placo_results_full
# Changes: paths and the text of one error message. Not used for the final figure.
# Run from the folder legacy/:  Rscript Fig3_manhattan.R
# =====================================================================

.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# ---- port block: paths only (everything below 'end of port block' is the original code) ----
invisible(data.table::setDTthreads(1))                # single-threaded run
OUT  <- file.path(REPO, "results", "figures", STEP, "legacy")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DATA <- file.path(REPO, "data", "figures", STEP)       # committed figure source tables
SCRATCH <- file.path(P("scratch"), "figures", STEP)     # large intermediates
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
# ---- end of port block ----

# =====================================================================
#  Fig3: three stacked Manhattan tracks (layout of Gong 2023 eFigure1B).
#    top: GWAS of MDD (p1) | middle: PLACO (p_placo, main track) | bottom: GWAS of PTSD (p2)
#  Same SNP set (the PLACO analysis set of 6.27M, MHC excluded), shared genomic x axis.
#  Middle-track markers: lead SNV of the 30 independent loci = black diamond; best SNV of the 22 colocalizing loci = coral dot.
#  Arial (sans) 8 pt; 183 x 125 mm; PNG 600 dpi + TIFF 300 dpi.
#  Note: an SVG of 6.27M points per track would exceed 100 MB, so the Manhattan tracks are bitmaps (stated in the paper).
# =====================================================================
library(ggplot2)
library(data.table)
library(patchwork)

# Non-ASCII absolute paths break under a GBK-locale Rscript: always run with relative paths.
PLACO_TSV <- P("fig3.placo_results_full")
if (!file.exists(PLACO_TSV)) stop("PLACO results file not found: ", PLACO_TSV)

d   <- fread(PLACO_TSV, select = c("rsid", "chr", "pos", "p1", "p2", "p_placo"))
loc <- fread(file.path(DATA, "fuma_loci.tsv"))
key <- fread(file.path(DATA, "key_shared_snvs.tsv"))

setorder(d, chr, pos)
GAP <- 1e7
base <- d[, .(m = max(pos)), by = chr][order(chr)]
base[, off := cumsum(as.numeric(m) + GAP) - (as.numeric(m) + GAP)]
d[base, on = "chr", x := pos + i.off]
mids <- base[, .(chr, mid = off + m / 2)]

d[, l1  := -log10(pmax(p1, 1e-300))]
d[, l2  := -log10(pmax(p2, 1e-300))]
d[, lp  := -log10(pmax(p_placo, 1e-300))]
d[, grp := factor(chr %% 2)]
d[, m30 := rsid %chin% loc$lead_rsid]

# Representative SNP of the 22 colocalizing loci: those not in the PLACO analysis set (palindromic/MHC removed, e.g. rs8180817)
# fall back to the lead_rsid of the locus - the coral circles mark the locus, the representative SNP is replaceable (footnote).
key[, chr := as.integer(sub(":.*", "", locus))]
key[, st  := as.integer(sub("-.*", "", sub("^\\d+:", "", locus)))]
key[loc, on = c("chr", "st" = "start"), lead := i.lead_rsid]
key[, mark_rsid := fifelse(best_shared_snp %chin% d$rsid, best_shared_snp, lead)]
cat("coloc marker fallback used for:",
    key[best_shared_snp != mark_rsid, paste(best_shared_snp, "->", mark_rsid, collapse = "; ")], "\n")
d[, m22 := rsid %chin% key$mark_rsid]
cat("markers: lead30 =", sum(d$m30), "| coloc22 =", sum(d$m22), "\n")

# ---- display thinning (rendering all 6.27M points takes 30 min+): keep every SNP with -log10P >= 2 in any track,
#      sample 2% of the rest as background. No signal point is lost; at print resolution the density is unchanged.
set.seed(42)
keep <- d[, l1 >= 2 | l2 >= 2 | lp >= 2 | sample(.N) < .N * 0.02]
d <- d[keep]
cat("rows after thinning:", nrow(d), "(kept all -log10P>=2 + 2% background)\n")

pt <- 1 / .pt
base_theme <- theme_classic(base_size = 8, base_family = "sans") +
  theme(axis.text  = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 8),
        axis.line  = element_line(linewidth = 1 * pt, colour = "black"),
        axis.ticks = element_line(linewidth = 1 * pt, colour = "black"),
        plot.title = element_text(size = 8, face = "bold", hjust = 0,
                                  margin = margin(b = 0.5, unit = "mm")),
        plot.margin = margin(2, 3, 2, 3, "mm"),
        legend.position = "none")

mk <- function(ycol, ylim, ttl, cols, marks = FALSE, xlab = FALSE) {
  g <- ggplot(d, aes(x = x)) +
    geom_point(aes(y = .data[[ycol]], colour = grp), shape = 16, size = 0.25, alpha = 0.55) +
    scale_colour_manual(values = c(`0` = cols[1], `1` = cols[2])) +
    geom_hline(yintercept = -log10(5e-8), linetype = "dashed",
               colour = "grey35", linewidth = 0.3 * pt) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, ylim)) +
    labs(title = ttl, y = expression(-log[10](P)),
         x = if (xlab) "Chromosome" else NULL) +
    base_theme
  if (xlab) g <- g +
    scale_x_continuous(breaks = mids$mid, labels = mids$chr, expand = expansion(mult = 0.005))
  else g <- g +
    scale_x_continuous(breaks = mids$mid, labels = NULL, expand = expansion(mult = 0.005)) +
    theme(axis.text.x = element_blank())
  if (marks) g <- g +
    geom_point(data = d[m30 == TRUE], aes(x = x, y = .data[[ycol]]),
               shape = 18, size = 1.0, colour = "black") +
    geom_point(data = d[m22 == TRUE], aes(x = x, y = .data[[ycol]]),
               shape = 16, size = 1.0, colour = "#F08072") +
    annotate("label", x = -Inf, y = Inf, hjust = -0.02, vjust = 1.3,   # funnel statistics box
             label = "1,985 pleiotropic SNVs \u2192 30 independent loci \u2192 22 colocalized",
             size = 8 / .pt, family = "sans", fill = "white",
             label.size = NA, label.padding = grid::unit(0.3, "mm"))
  g
}

GREY   <- c("#454545", "#9E9E9E")
TEAL   <- c("#0098B6", "#AADBE7")

p <- mk("l1", 18.5, "GWAS of MDD", GREY) /
     mk("lp", 14.2, "PLACO", TEAL, marks = TRUE) /
     mk("l2", 16.0, "GWAS of PTSD", GREY, xlab = TRUE)

png(file.path(OUT, "Fig3_manhattan_preview.png"), width = 183, height = 125, units = "mm",
    res = 300, family = "sans", type = "windows", bg = "white")
print(p); dev.off()

tiff(file.path(OUT, "Fig3_manhattan.tiff"), width = 183, height = 125, units = "mm", res = 300,
     compression = "lzw", family = "sans", type = "windows", bg = "white")
print(p); dev.off()
cat("done\n")
