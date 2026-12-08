# 07_eqtl_coloc, script 03: eQTL colocalization (PLACO pleiotropy x GTEx v8 brain eQTL),
# attribution step 2. Ported from run_step2_eqtl_coloc.R (2026-11-15).
# Origin and changes: see README.md.
# STEP 2 final: eQTL colocalization (PLACO pleiotropy x GTEx v8 brain eQTL)
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

suppressMessages(library(coloc))
suppressMessages(library(data.table))
set.seed(1); t0 <- Sys.time()

# input path from the configuration; a relative path is resolved against the repository root
in_path <- function(key) {
  v <- P(key)
  if (grepl("^([A-Za-z]:|/|\\\\)", v)) v else normalizePath(file.path(REPO, v), mustWork = FALSE)
}
if (nzchar(P("threads"))) data.table::setDTthreads(as.integer(P("threads")))

# data.table::fread cannot open files whose path contains non-ASCII characters on Windows
# (error 123). Such files are copied once into the scratch folder with base R (which can open
# them) and read from there; reading only, no value is changed.
fread_any <- function(path, ...) {
  if (grepl("[^ -~]", path, perl = TRUE)) {
    local <- file.path(SCRATCH, "nonascii_input_copies", basename(path))
    if (!file.exists(local) || file.mtime(local) < file.mtime(path)) {
      dir.create(dirname(local), recursive = TRUE, showWarnings = FALSE)
      file.copy(path, local, overwrite = TRUE)
    }
    path <- local
  }
  fread(path, ...)
}

cand <- fread(file.path(OUT, "step1_candidate_genes.tsv"))                 # script 01
cand <- cand[protein_coding == "Y" & !is.na(gene_id) & gene_id != ""]

gwas <- fread_any(in_path("placo_results"), select = c("rsid", "p_placo"))
merged <- fread_any(in_path("mdd_ptsd_merged"), select = c("rsid", "freq_mdd"))
gwas <- merge(gwas, merged, by = "rsid")
gwas[, maf := ifelse(freq_mdd > 0.5, 1 - freq_mdd, freq_mdd)]
gwas <- gwas[!is.na(maf) & maf > 0.005 & !is.na(p_placo) & p_placo > 0 & p_placo < 1]

BRAIN_N <- c("Amygdala"=129, "Anterior_cingulate_cortex_BA24"=147, "Caudate_basal_ganglia"=194,
  "Cerebellar_Hemisphere"=175, "Cerebellum"=209, "Cortex"=205, "Frontal_Cortex_BA9"=175,
  "Hippocampus"=165, "Hypothalamus"=170, "Nucleus_accumbens_basal_ganglia"=202,
  "Putamen_basal_ganglia"=184, "Spinal_cord_cervical_c-1"=126, "Substantia_nigra"=116)

EQTL_DIR <- P("gtex_eqtl_dir")
N_PLACO <- 867646
genes <- unique(cand$gene_id)

# variant_id -> rsID map (script 02); a configured path replaces the default location
rsmap_file <- file.path(SCRATCH, "variant_rsid_map.tsv")
if (nzchar(P("variant_rsid_map"))) rsmap_file <- P("variant_rsid_map")
rsmap <- fread(rsmap_file, header = FALSE,
               colClasses = c("character", "character"),
               col.names = c("variant_id", "rs_id"))
cat("rsID map size:", nrow(rsmap), "\n")

gwide <- gwas[, .(rsid, maf, p_placo)]
all_res <- list()

for (br in names(BRAIN_N)) {
  f <- file.path(EQTL_DIR, paste0("Brain_", br, ".v8.signif_variant_gene_pairs.txt.gz"))
  if (!file.exists(f)) { cat("MISSING:", br, "\n"); next }
  eq <- tryCatch(fread(f, select = c("variant_id", "gene_id", "maf", "slope", "slope_se"),
                       colClasses = list(character = c("variant_id", "gene_id"))),
                 error = function(e) {cat("read fail", br, conditionMessage(e), "\n"); NULL})
  if (is.null(eq)) next
  eq[, gene_id := sub("\\..*$", "", gene_id)]
  eq <- merge(eq, rsmap, by = "variant_id", all.x = FALSE, all.y = FALSE)
  eq <- eq[gene_id %in% genes & rs_id %in% gwas$rsid]
  cat(br, ": pairs for", uniqueN(eq$gene_id), "candidate genes\n")
  if (nrow(eq) == 0) next
  setkey(eq, gene_id)
  nskip <- nlow <- 0
  for (gid in unique(eq$gene_id)) {
    d <- merge(eq[gene_id == gid], gwide, by.x = "rs_id", by.y = "rsid")
    d <- unique(d, by = "rs_id")
    if (nrow(d) < 10) { nlow <- nlow + 1; next }
    sym <- cand[gene_id == gid, symbol][1]
    res <- tryCatch(suppressMessages(coloc.abf(
      list(pvalues = d$p_placo, MAF = d$maf.y, N = N_PLACO, type = "quant", snp = d$rs_id),
      list(beta = d$slope, varbeta = d$slope_se^2, MAF = d$maf.x,
           N = BRAIN_N[[br]], type = "quant", snp = d$rs_id))),
      error = function(e) { if (nskip < 3) cat("   ERR[", br, sym, "]:", conditionMessage(e), "\n"); NULL })
    if (is.null(res)) { nskip <- nskip + 1; next }
    pp <- res$summary
    best <- res$results[which.max(res$results$SNP.PP.H4), ]
    all_res[[length(all_res) + 1]] <- data.table(
      symbol = sym, gene_id = gid, tissue = br, n_snps = nrow(d),
      PP.H3 = round(pp[["PP.H3.abf"]], 3), PP.H4 = round(pp[["PP.H4.abf"]], 3),
      best_snp = as.character(best$snp), snp_pp_h4 = round(best$SNP.PP.H4, 3))
  }
  cat("  ", br, ": skipped(too few snps)=", nlow, " coloc-failed=", nskip, "\n")
}

results <- rbindlist(all_res)
if (nrow(results) == 0) stop("no coloc results at all - check inputs")
setorder(results, -PP.H4)
fwrite(results, file.path(OUT, "step2_eqtl_coloc_results.tsv"), sep = "\t")
cat("\ntested gene-tissue combos:", nrow(results), "(", uniqueN(results$symbol), "genes )\n")
cat("convicted (PP.H4>0.7):", nrow(results[PP.H4 > 0.7]), "rows /", uniqueN(results[PP.H4 > 0.7, symbol]), "genes\n")
cat("excluded  (PP.H3>0.7):", nrow(results[PP.H3 > 0.7]), "rows /", uniqueN(results[PP.H3 > 0.7, symbol]), "genes\n")
cat("\n=== TOP 30 by PP.H4 ===\n"); print(head(results, 30))
cat("elapsed:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
