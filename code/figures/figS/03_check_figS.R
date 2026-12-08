# =====================================================================
# Fig S3-S9, step 3: checks of the re-run against the paper.
# (Added for the repository; it is not part of the original analysis and
#  it does not change any figure.)
#
#  1. Table S11  (paper values: figS.table_s11_tsv).  Per community and
#     library, the number of tested terms, the number of significant terms
#     (BH-adjusted P < 0.05) and the best term are recomputed from the
#     per-community annotation tables.
#  2. Caption of Fig S3-S9: seven communities of 9, 16, 17, 26, 9, 9 and 3
#     genes; left panel = GO with the facets BP / CC / MF and the 8 terms of
#     lowest BH-adjusted P in each; right panel = KEGG with the first 10 terms.
#  3. Plotted values (FigS_comm{cid}_plotted_data.tsv): gene ratio = genes hit
#     / community size, colour value = -log10(p_BH), star or ns flag, and the
#     values are those of the annotation tables.
#  4. Re-run SVG panels: real text elements only, Arial only, font sizes
#     8 pt (text) and 10 pt (colour bar labels; 5.6 pt = subscript of the
#     legend title), widths 105 mm (GO) and 75 mm (KEGG); the term labels,
#     gene counts, significance marks, bar lengths and bar colours written in
#     the SVG are those of the plotted-data table.  Properties that are
#     reported without pass / fail (notes): text reaching outside the canvas,
#     the raster colour bar, the spacing of the x tick labels.
#  5. Optional: comparison with the original panels of the 2026-11-30 run
#     (figS.archived_svg_dir), when that folder exists: byte-identical files
#     or at least the same text elements and the same bars.
#
# Input : data/figures/figS/annotation/comm{cid}_annotation_full.tsv
#         data/figures/figS/Table_S11_reference.tsv (values printed in the paper)
#         results/figures/figS/  (outputs of 02_figS_communities_bars.R)
# Output: results/figures/figS/figS_check_report.txt     all check rows
#         results/figures/figS/figS_check_tableS11.tsv   paper vs re-run, Table S11
#         results/figures/figS/figS_check_panels.tsv     one row per SVG panel
# The script stops with an error (exit status 1) when a check does not match.
#
# Run: cd code/figures/figS && Rscript 03_check_figS.R
# =====================================================================
# ---- repository configuration loader (code/_common/repo_config.R) ----------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# Figure scripts keep their outputs under results/figures/<figure>
# (the shared loader points OUT to results/<STEP>).
OUT <- file.path(REPO, "results", "figures", STEP)

# Config values are either absolute paths or relative to the repository root
repo_path <- function(v) if (grepl("^[A-Za-z]:/", v) || startsWith(v, "/")) v else file.path(REPO, v)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(data.table))

ANN <- repo_path(P("figS.annotation_dir"))
SIZE <- c("1" = 9, "2" = 16, "3" = 17, "4" = 26, "5" = 9, "6" = 9, "7" = 3)   # captions of Fig S3-S9
N_GO <- 8; N_KEGG <- 10                       # terms per GO ontology / per KEGG panel (caption)
LIB_ONT <- c("GO BP" = "BP", "GO CC" = "CC", "GO MF" = "MF", "KEGG" = "KEGG")
LIB_PAPER <- c("GO BP" = "GO Biological Process", "GO CC" = "GO Cellular Component",
               "GO MF" = "GO Molecular Function", "KEGG" = "KEGG Pathway")
COLS <- c("#FBE3DE", "#F2A79B", "#E8796B", "#5FA8C0", "#00708A")   # fill gradient of the panels
VALS <- c(0, 0.25, 0.45, 0.75, 1)

# ---- helpers ----------------------------------------------------------------
rows <- list()
add <- function(section, item, expected, got, ok) {
  rows[[length(rows) + 1]] <<- data.table(
    section = section, item = item, expected = as.character(expected),
    rerun = as.character(got), result = if (isTRUE(ok)) "MATCH" else "MISMATCH")
}
note <- function(section, item, text) {
  rows[[length(rows) + 1]] <<- data.table(section = section, item = item, expected = "",
                                          rerun = as.character(text), result = "NOTE")
}
num1 <- function(x, pat) {                     # first capture group of a regular expression, NA if absent
  m <- regmatches(x, gregexpr(pat, x, perl = TRUE))
  out <- rep(NA_real_, length(x))
  for (i in which(lengths(m) > 0)) out[i] <- as.numeric(sub(pat, "\\1", m[[i]][1], perl = TRUE))
  out
}
xml_unescape <- function(x) {
  x <- gsub("&lt;", "<", x, fixed = TRUE); x <- gsub("&gt;", ">", x, fixed = TRUE)
  x <- gsub("&quot;", "\"", x, fixed = TRUE); x <- gsub("&apos;", "'", x, fixed = TRUE)
  gsub("&amp;", "&", x, fixed = TRUE)
}
parse_svg <- function(f) {
  s <- paste(readLines(f, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  h <- regmatches(s, regexpr("<svg[^>]*>", s))
  tt <- regmatches(s, gregexpr("<text\\b[^>]*>[^<]*</text>", s))[[1]]
  at <- sub("^<text\\b([^>]*)>.*$", "\\1", tt)
  rt <- regmatches(s, gregexpr("<rect\\b[^>]*/>", s))[[1]]
  list(
    text = tt,
    content = xml_unescape(sub("^<text\\b[^>]*>([^<]*)</text>$", "\\1", tt)),
    x = num1(at, "\\bx='([-0-9.]+)'"),
    tl = num1(at, "textLength='([-0-9.]+)px'"),
    fs = num1(at, "font-size: ([0-9.]+)px"),
    fam = sub(".*font-family: \"([^\"]*)\".*", "\\1", at),
    bold = grepl("font-weight: bold", at, fixed = TRUE),
    rotated = grepl("transform=", at, fixed = TRUE),
    anchor = ifelse(grepl("text-anchor='end'", at, fixed = TRUE), "end",
                    ifelse(grepl("text-anchor='middle'", at, fixed = TRUE), "middle", "start")),
    fill = ifelse(grepl("fill: #", at, fixed = TRUE),
                  toupper(sub(".*fill: (#[0-9A-Fa-f]{6}).*", "\\1", at)), NA_character_),
    width_pt = as.numeric(sub(".*width='([0-9.]+)pt'.*", "\\1", h)),
    height_pt = as.numeric(sub(".*height='([0-9.]+)pt'.*", "\\1", h)),
    n_use = sum(gregexpr("<use\\b", s)[[1]] > 0),
    n_image = sum(gregexpr("<image\\b", s)[[1]] > 0),
    n_tspan = sum(gregexpr("<tspan\\b", s)[[1]] > 0),
    bars = rt[grepl("stroke-linejoin: miter", rt, fixed = TRUE)])
}

# ---- inputs -----------------------------------------------------------------
cids <- seq_along(SIZE)
ann <- rbindlist(lapply(cids, function(i) {
  d <- fread(file.path(ANN, sprintf("comm%d_annotation_full.tsv", i)))
  data.table(community = i, lib = d$library, term = d$term, overlap_n = d$overlap_n,
             overlap_genes = d$overlap_genes, p = d$p, p_BH = d$p_BH)
}))
stopifnot(all(ann$lib %in% names(LIB_ONT)), !anyDuplicated(ann[, .(community, lib, term)]))

files <- c(sprintf("FigS_comm%d_GO.svg", cids), sprintf("FigS_comm%d_KEGG.svg", cids),
           sprintf("FigS_comm%d_GO_preview.png", cids), sprintf("FigS_comm%d_KEGG_preview.png", cids),
           sprintf("FigS_comm%d_plotted_data.tsv", cids))
miss <- files[!file.exists(file.path(OUT, files))]
if (length(miss)) stop("outputs of 02_figS_communities_bars.R are missing in ", OUT, ":\n  ",
                       paste(miss, collapse = "\n  "), "\nRun 02_figS_communities_bars.R first.")

# ---- 1. Table S11 -------------------------------------------------------------
s11 <- fread(repo_path(P("figS.table_s11_tsv")))
add("Table S11", "rows (community x library)", 28, nrow(s11), nrow(s11) == 28)
add("Table S11", "annotation rows = tested terms added over Table S11", sum(s11$tested), nrow(ann),
    nrow(ann) == sum(s11$tested))
rec <- ann[, .(tested = .N, significant = sum(p_BH < 0.05), top_term = term[which.min(p_BH)]),
           by = .(community, lib)]
rec[, lib := unname(LIB_PAPER[lib])]
setnames(rec, "lib", "library")
x <- merge(s11, rec, by = c("community", "library"), suffixes = c("_paper", ""))
fmt <- function(tested, significant, top) sprintf("tested %d, significant %d, best '%s'", tested, significant, top)
for (r in seq_len(nrow(x))) {
  what <- sprintf("community %d, %s", x$community[r], x$library[r])
  add("Table S11", what, fmt(x$tested_paper[r], x$significant_paper[r], x$top_term_paper[r]),
      fmt(x$tested[r], x$significant[r], x$top_term[r]),
      x$tested[r] == x$tested_paper[r] && x$significant[r] == x$significant_paper[r] &&
        x$top_term[r] == x$top_term_paper[r])
  add("Table S11", paste(what, "genes in the community"), x$n_genes[r], SIZE[as.character(x$community[r])],
      x$n_genes[r] == SIZE[as.character(x$community[r])])
}
fwrite(x[order(community, library)], file.path(OUT, "figS_check_tableS11.tsv"), sep = "\t")

# ---- 2. caption: seven figures, terms per panel -------------------------------
pd_all <- rbindlist(lapply(cids, function(i) {
  d <- fread(file.path(OUT, sprintf("FigS_comm%d_plotted_data.tsv", i)))
  d[, community := i]; d[]
}))
add("Caption", "figures (communities)", 7, length(unique(pd_all$figure)), length(unique(pd_all$figure)) == 7)
add("Caption", "panels per figure", "GO, KEGG", paste(sort(unique(pd_all$panel)), collapse = ", "),
    identical(sort(unique(pd_all$panel)), c("GO", "KEGG")))
add("Caption", "GO facets", "BP, CC, MF", paste(unique(pd_all[panel == "GO"]$ontology), collapse = ", "),
    identical(unique(pd_all[panel == "GO"]$ontology), c("BP", "CC", "MF")))
sel <- list()
for (i in cids) for (lb in names(LIB_ONT)) {
  ont <- LIB_ONT[[lb]]
  top <- ann[community == i & lib == lb][order(p_BH)]
  n_exp <- min(if (lb == "KEGG") N_KEGG else N_GO, nrow(top))
  got <- pd_all[community == i & ontology == ont][order(-y)]
  sel[[as.character(i)]][[ont]] <- got
  what <- sprintf("Fig S%d, %s", i + 2, ont)
  add("Caption", paste(what, "terms"),
      sprintf("%d (%d tested; the %d terms of lowest BH-adjusted P)", n_exp, nrow(top), n_exp),
      sprintf("%d plotted", nrow(got)),
      nrow(got) == n_exp && !anyDuplicated(got$term) && setequal(got$term, top$term[seq_len(n_exp)]))
  add("Caption", paste(what, "order"), "top to bottom = decreasing -log10(p_BH)",
      if (nrow(got) > 1) sprintf("largest increase %.3g", max(diff(got$neg_log10_p_BH))) else "single term",
      nrow(got) < 2 || all(diff(got$neg_log10_p_BH) <= 1e-12))
  add("Caption", paste(what, "community size in the title"), SIZE[as.character(i)],
      paste(sort(unique(got$community_size)), collapse = ","),
      all(got$community_size == SIZE[as.character(i)]))
}
n_show <- ifelse(s11$library == "KEGG Pathway", N_KEGG, N_GO)
add("Caption", "bars in the 14 panels = sum over Table S11 of min(terms per panel, tested)",
    sum(pmin(n_show, s11$tested)), nrow(pd_all), nrow(pd_all) == sum(pmin(n_show, s11$tested)))

# ---- 3. plotted values ---------------------------------------------------------
m <- merge(pd_all, ann, by = c("community", "term"), suffixes = c("", "_ann"))
add("Values", "plotted rows join the annotation tables (one row each)", nrow(pd_all), nrow(m), nrow(m) == nrow(pd_all))
add("Values", "figure = community number + 2", "Fig S3 to Fig S9",
    paste(sort(unique(m$figure)), collapse = ", "), all(m$figure == sprintf("Fig S%d", m$community + 2)))
add("Values", "gene ratio = genes hit / community size", 0,
    max(abs(m$gene_ratio - m$overlap_n / m$community_size)),
    all(abs(m$gene_ratio - m$overlap_n / m$community_size) < 1e-12))
add("Values", "colour value = -log10(p_BH), p_BH capped at 1e-4", 0,
    max(abs(m$neg_log10_p_BH + log10(pmax(m$p_BH, 1e-4)))),
    all(abs(m$neg_log10_p_BH + log10(pmax(m$p_BH, 1e-4))) < 1e-12))
add("Values", "star = p_BH < 0.05, ns otherwise", 0, sum(m$significant != (m$p_BH < 0.05)),
    all(m$significant == (m$p_BH < 0.05)))
for (v in c("p", "p_BH", "overlap_n", "overlap_genes")) {
  add("Values", sprintf("plotted '%s' equals the annotation table", v), 0,
      sum(m[[v]] != m[[paste0(v, "_ann")]]), all(m[[v]] == m[[paste0(v, "_ann")]]))
}
add("Values", "facet of a plotted term = library of the annotation table", 0,
    sum(m$ontology != unname(LIB_ONT[m$lib])), all(m$ontology == unname(LIB_ONT[m$lib])))

# ---- 4. SVG panels of the re-run -----------------------------------------------
pal <- scales::gradient_n_pal(colours = COLS, values = VALS)
panels <- list()
for (i in cids) for (pn in c("GO", "KEGG")) {
  s <- parse_svg(file.path(OUT, sprintf("FigS_comm%d_%s.svg", i, pn)))
  tag <- sprintf("Fig S%d %s", i + 2, pn)
  onts <- if (pn == "GO") c("BP", "CC", "MF") else "KEGG"
  g <- rbindlist(lapply(onts, function(o) sel[[as.character(i)]][[o]]))
  lab_lines <- unlist(strsplit(g$label, "\n", fixed = TRUE))
  is_lab <- s$bold & s$anchor == "end" & !s$rotated
  is_cnt <- !is.na(s$fill) & s$fill == "#404040" & !s$rotated
  is_mark <- !is.na(s$fill) & s$fill %in% c("#D62728", "#737373") & !s$rotated
  add("SVG", paste(tag, "term labels"), length(lab_lines), sum(is_lab), identical(s$content[is_lab], lab_lines))
  add("SVG", paste(tag, "gene counts at the bar ends"), nrow(g), sum(is_cnt),
      identical(s$content[is_cnt], as.character(g$overlap_n)))
  add("SVG", paste(tag, "stars / ns"), sum(g$significant), sum(s$content[is_mark] == "*"),
      identical(s$content[is_mark], ifelse(g$significant, "*", "ns")))
  titles <- c(sprintf("%s enrichment (%d community genes)", pn, SIZE[as.character(i)]),
              "numbers = genes hit;  * adjP < 0.05", "Gene ratio", if (pn == "GO") c("BP", "CC", "MF"))
  add("SVG", paste(tag, "titles"), paste(titles, collapse = " | "),
      sprintf("%d of %d found", sum(titles %in% s$content), length(titles)),
      all(titles %in% s$content))
  # bars: one per plotted term; length proportional to the gene ratio; colour = gradient of the colour value
  bw <- num1(s$bars, "width='([-0-9.]+)'")
  bfill <- toupper(sub(".*fill: (#[0-9A-Fa-f]{6}).*", "\\1", s$bars))
  k <- max(bw) / max(g$gene_ratio)              # pt per unit of gene ratio, from the widest bar
  resid <- bw - k * g$gene_ratio                # coordinates are written with 2 decimals
  col_exp <- toupper(pal(scales::rescale(g$neg_log10_p_BH, from = c(0, max(g$neg_log10_p_BH)))))
  add("SVG", paste(tag, "bars"), nrow(g), length(s$bars), length(s$bars) == nrow(g))
  add("SVG", paste(tag, "bar length = gene ratio"), sprintf("one scale for all bars (%.2f pt per unit)", k),
      sprintf("largest deviation %.3f pt", max(abs(resid))), length(s$bars) == nrow(g) && max(abs(resid)) < 0.02)
  add("SVG", paste(tag, "bar colour = -log10(p_BH)"), 0, sum(bfill != col_exp),
      length(s$bars) == nrow(g) && all(bfill == col_exp))
  add("SVG", paste(tag, "size"), sprintf("%.0f mm wide", if (pn == "GO") 105 else 75),
      sprintf("%.2f x %.2f mm", s$width_pt / 72 * 25.4, s$height_pt / 72 * 25.4),
      abs(s$width_pt / 72 * 25.4 - if (pn == "GO") 105 else 75) < 0.01)
  add("SVG", paste(tag, "text elements / glyph references / subscripts"), "> 0 / 0 / 0",
      sprintf("%d / %d / %d", length(s$text), s$n_use, s$n_tspan),
      length(s$text) > 0 && s$n_use == 0 && s$n_tspan == 0)
  add("SVG", paste(tag, "font family"), "Arial", paste(sort(unique(s$fam)), collapse = ","),
      all(s$fam == "Arial"))
  add("SVG", paste(tag, "font sizes (pt)"), "8 (text), 10 (colour bar labels), 5.6 (subscript of the legend title)",
      paste(sort(unique(s$fs)), collapse = ", "), all(s$fs %in% c(8, 10, 5.6)))
  # properties of the original design, reported without pass / fail
  ext <- !s$rotated & !is.na(s$tl)
  left <- s$x[ext] - ifelse(s$anchor[ext] == "middle", s$tl[ext] / 2,
                            ifelse(s$anchor[ext] == "end", s$tl[ext], 0))
  right <- left + s$tl[ext]
  out <- s$content[ext][right > s$width_pt + 0.01 | left < -0.01]
  note("SVG", paste(tag, "text reaching outside the canvas"),
       if (length(out)) sprintf("%d (%s), by up to %.2f pt", length(out), paste(out, collapse = "|"),
                                max(0, max(right - s$width_pt), -min(left))) else "none")
  note("SVG", paste(tag, "raster image inside the SVG"),
       sprintf("%d (the colour bar; ggplot2 draws colour bars as a raster by default)", s$n_image))
  tk <- !s$rotated & s$anchor == "middle" & grepl("^[0-9]\\.[0-9]$", s$content)
  if (sum(tk) > 1) {
    gap <- min(diff(s$x[tk])) - max(s$tl[tk])
    note("SVG", paste(tag, "x tick labels"),
         sprintf("%d labels; smallest gap between neighbouring labels %.2f pt%s", sum(tk), gap,
                 if (gap < 0.5) " (touching or overlapping)" else ""))
  }
  panels[[tag]] <- data.table(
    figure = sprintf("Fig S%d", i + 2), community = i, panel = pn,
    title = titles[1], n_terms = nrow(g), n_significant = sum(g$significant),
    terms_per_facet = paste(onts, sapply(onts, function(o) nrow(sel[[as.character(i)]][[o]])), sep = ":", collapse = ","),
    width_mm = round(s$width_pt / 72 * 25.4, 2), height_mm = round(s$height_pt / 72 * 25.4, 2),
    n_text = length(s$text), n_use = s$n_use, n_image = s$n_image,
    font_sizes_pt = paste(sort(unique(s$fs)), collapse = "/"),
    font_family = paste(sort(unique(s$fam)), collapse = ","))
}

# ---- 5. optional comparison with the original panels ---------------------------
archived <- if (!is.null(CFG$figS$archived_svg_dir)) CFG$figS$archived_svg_dir else ""
archived <- repo_path(archived)
if (nzchar(archived) && dir.exists(archived)) {
  for (i in cids) for (pn in c("GO", "KEGG")) {
    tag <- sprintf("Fig S%d %s", i + 2, pn)
    for (ext in c(".svg", "_preview.png")) {
      fn <- sprintf("FigS_comm%d_%s%s", i, pn, ext)
      fa <- file.path(archived, fn); fr <- file.path(OUT, fn)
      if (!file.exists(fa)) {
        add("Original panels", paste(tag, fn), "file in figS.archived_svg_dir", "missing", FALSE); next
      }
      same <- unname(tools::md5sum(fa)) == unname(tools::md5sum(fr))
      if (same) {
        got <- "byte-identical file"
      } else if (ext == ".svg") {                # not byte-identical: compare the drawn elements
        a <- parse_svg(fa); b <- parse_svg(fr)
        same_text <- identical(a$text, b$text); same_bars <- identical(a$bars, b$bars)
        got <- sprintf("text elements %s, bars %s (%d vs %d)", if (same_text) "same" else "DIFFERENT",
                       if (same_bars) "same" else "DIFFERENT", length(a$bars), length(b$bars))
        same <- same_text && same_bars
      } else got <- "different file"
      add("Original panels", paste(tag, fn), "same panel as in the 2026-11-30 run", got, same)
      if (ext == ".svg") panels[[tag]][, `:=`(archived_file = fn, archived = got)]
    }
  }
} else {
  note("Original panels", "figS.archived_svg_dir",
       if (nzchar(archived)) "folder not found; comparison skipped" else "not configured; comparison skipped")
}

# ---- report ---------------------------------------------------------------------
chk <- rbindlist(rows, fill = TRUE)
fwrite(chk, file.path(OUT, "figS_check_report.txt"), sep = "\t")
pn_tab <- rbindlist(panels, fill = TRUE)
fwrite(pn_tab, file.path(OUT, "figS_check_panels.tsv"), sep = "\t")

cat(sprintf("Fig S3-S9 panels of the re-run (%d SVG files):\n", nrow(pn_tab)))
print(pn_tab[, .(figure, panel, n_terms, n_significant, terms_per_facet, width_mm, height_mm, font_sizes_pt)],
      nrows = 50)
cat("\nChecks by section:\n")
print(chk[result != "NOTE", .(result = paste(names(table(result)), table(result), sep = " = ", collapse = ", ")),
          by = section])
cat("\nNotes:\n")
for (r in which(chk$result == "NOTE")) cat(sprintf("  %-16s %-64s %s\n", chk$section[r], chk$item[r], chk$rerun[r]))
bad <- chk[result == "MISMATCH"]
if (nrow(bad)) {
  cat("\nMISMATCHES:\n")
  for (r in seq_len(nrow(bad))) cat(sprintf("  [%s] %s\n     paper / expected: %s\n     re-run:          %s\n",
                                            bad$section[r], bad$item[r], bad$expected[r], bad$rerun[r]))
  stop("figS check failed: ", nrow(bad), " mismatch(es); see ", file.path(OUT, "figS_check_report.txt"))
}
cat(sprintf("\nfigS check passed: %d checks matched, %d notes; report in %s\n",
            nrow(chk[result == "MATCH"]), nrow(chk[result == "NOTE"]), OUT))
