# =====================================================================
# Shared repository configuration loader for R scripts.
#
# First lines of every R script in code/<step>/:
#   .local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
#   .here <- dirname(normalizePath(.local, mustWork = TRUE))
#   while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
#   source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")
#
# Always start scripts from their own directory (`cd code/<step>` then
# `Rscript script.R`): Rscript exits with a segfault instead of an error when
# the script path does not exist.
#
# Provides: REPO, STEP, CFG (list), P("a.b") (path from config, with
# {project_dir} expanded), OUT (results/<STEP>) and SCRATCH.
# =====================================================================
# STEP = the folder directly under code/ (scripts may sit in nested sub-folders of it)
.step_dir <- dirname(.script_path <- normalizePath(.local, mustWork = TRUE))
REPO <- .step_dir
while (!basename(dirname(REPO)) %in% c("code", "figures") && dirname(REPO) != REPO) REPO <- dirname(REPO)
STEP <- basename(REPO)
REPO <- .step_dir
while (!file.exists(file.path(REPO, "config", "config.json"))) REPO <- dirname(REPO)
rm(.script_path)

CFG <- jsonlite::read_json(file.path(REPO, "config", "config.json"), simplifyVector = TRUE)
.extra <- file.path(REPO, "config", "extra", paste0(STEP, ".json"))
if (file.exists(.extra)) {
    CFG <- modifyList(CFG, jsonlite::read_json(.extra, simplifyVector = TRUE))
}

P <- function(key) {
    v <- CFG
    for (k in strsplit(key, ".", fixed = TRUE)[[1]]) v <- v[[k]]
    gsub("{project_dir}", CFG$project_dir, v, fixed = TRUE)
}

OUT <- file.path(REPO, "results", STEP)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SCRATCH <- file.path(P("scratch"), STEP)
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
