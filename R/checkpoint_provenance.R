## ===========================================================================
##  checkpoint_provenance.R
##
##  s08/s09 in CKPT were written by a K_STAR = 15 run. You also hold the k = 5
##  outputs. Before swapping anything, establish which is which -- save_ckpt
##  records no provenance, which is how this happened.
##
##  A WARNING ABOUT WHAT THE k = 5 RUN IS
##  -------------------------------------
##  It is not the "correct" run. It is the run whose worst case was taken over
##  three stresses because dropout was missing from the grid -- which is why it
##  returned 5. Both k = 5 and k = 15 are pre-patch draws differing by RNG.
##
##  What that does and does not invalidate:
##    * Core-5's SELECTION rests on the defect. Already reported as such.
##    * Core-5's VALIDATION is unbiased for that panel regardless of how it was
##      chosen, because it was frozen before unsealing. Those numbers stand.
##
##  So: use the k = 5 checkpoints for Core-5's performance, and neither run for
##  any claim about how k was chosen.
##
##      source("checkpoint_provenance.R")
##      inspect_ckpt_dir(CKPT)                       # what you have loaded now
##      inspect_ckpt_dir("path/to/k5/checkpoints")   # the k = 5 set
## ===========================================================================

## === 1. What is in a checkpoint directory? ==================================

inspect_ckpt_dir <- function(dir) {
  cat("\n===", dir, "===\n")
  f8 <- file.path(dir, "s08_india.rds"); f9 <- file.path(dir, "s09_gse37250.rds")
  if (!file.exists(f8)) { cat("  no s08_india.rds here\n"); return(invisible(NULL)) }
  s08 <- readRDS(f8)
  ng <- if (!is.null(s08$model$genes)) length(s08$model$genes) else NA
  cat(sprintf("  s08 model fitted on %s genes: %s\n", ng,
              paste(utils::head(s08$core_sym, 8), collapse = ", ")))
  cat(sprintf("  india_auc %s   modified %s\n",
              signif(s08$india_auc, 4), format(file.mtime(f8), "%Y-%m-%d %H:%M")))
  if (file.exists(f9)) {
    s09 <- readRDS(f9)
    cat(sprintf("  s09 n = %s   auc_z %s   modified %s\n", s09$n, signif(s09$auc_z, 4),
                format(file.mtime(f9), "%Y-%m-%d %H:%M")))
  }
  verdict <- if (isTRUE(ng == 5) && isTRUE(abs(s08$india_auc - 0.879) < 5e-3))
    "*** this is the poster's run ***"
  else if (isTRUE(ng == 5)) "five genes, but india_auc does not match the poster"
  else sprintf("NOT the poster's run (%s genes)", ng)
  cat("  ", verdict, "\n")
  invisible(list(n_genes = ng, auc = s08$india_auc, dir = dir))
}


## === 2. Adopt a directory, stamped so this cannot recur =====================
## Copies a verified set into CKPT and writes a provenance file beside it. Keep
## the k = 15 outputs -- they are evidence of the seed instability and part of
## the audit trail. Never delete a run to make the story tidier.

adopt_checkpoints <- function(from, to = CKPT, note = "k=5 run, poster's panel") {
  stopifnot(dir.exists(from))
  if (!identical(normalizePath(from), normalizePath(to))) {
    bk <- file.path(dirname(to), paste0("checkpoints_superseded_",
                                        format(Sys.Date(), "%Y%m%d")))
    dir.create(bk, showWarnings = FALSE, recursive = TRUE)
    file.copy(list.files(to, full.names = TRUE), bk, overwrite = FALSE)
    cat("existing set preserved in", bk, "\n")
    file.copy(list.files(from, full.names = TRUE), to, overwrite = TRUE)
  }
  s08 <- readRDS(file.path(to, "s08_india.rds"))
  writeLines(c(
    paste("adopted:", Sys.time()),
    paste("source :", from),
    paste("note   :", note),
    paste("s08 model genes:", length(s08$model$genes)),
    paste("s08 core_sym   :", paste(s08$core_sym, collapse = ", ")),
    paste("s08 india_auc  :", signif(s08$india_auc, 5))
  ), file.path(to, "PROVENANCE.txt"))
  cat("wrote", file.path(to, "PROVENANCE.txt"), "\n")
}


## === 3. Stamp every future checkpoint =======================================
## The root cause: save_ckpt overwrites silently and records nothing. Source
## this AFTER the pipeline to wrap it.

stamp_save_ckpt <- function() {
  orig <- get("save_ckpt", envir = globalenv())
  assign("save_ckpt", function(obj, name) {
    if (is.list(obj)) obj$.provenance <- list(
      time = Sys.time(), name = name,
      k_star = if (exists("K_STAR", envir = globalenv())) get("K_STAR", envir = globalenv()) else NA,
      panel  = if (!is.null(obj$core_sym)) obj$core_sym else NULL,
      seed   = if (exists(".Random.seed", .GlobalEnv)) sum(get(".Random.seed", .GlobalEnv)) else NA)
    orig(obj, name)
  }, envir = globalenv())
  cat("save_ckpt now stamps time, K_STAR, panel and RNG state into every object.\n")
}


## === 4. What to redo, and what not to =======================================

redo_plan <- function() {
  cat("
REDO -- these read s08/s09 and used the 15-gene panel as 'Core-5':
  * Core-5 vs Stable-7 paired DeLong, both cohorts      score_core5.R
  * effective dimension of Core-5                       score_core5.R
  * PROJECT_REPORT.md section 10 head-to-head table
  * PROJECT_REPORT.md section 11 mechanism -- WITHDRAW, do not just correct.
    The comparison was 15 genes against 7, so it is confounded with size.
  * poster mechanism panel and the two-panel table
  * STABLE7_RESULTS.md, append a correction; do not edit what is there

KEEP -- none of these touch s08/s09:
  * Q1 seed stability, Q2 identifiability, pi(k), redundancy   stability_cache
  * Stable-7's own validation: India 0.902, GSE37250 0.889
    (its own model and matched matrix, never s08's)
  * the dropout defect, the empty admissible set, the equivalence set
  * everything in design_panel_k.R and the deterministic design work

ORDER:
  1. inspect_ckpt_dir() on both directories; confirm which is the poster's run
  2. adopt_checkpoints(from = <k5 dir>)
  3. rebuild gse37250_matched.rds with the UNION of Core-5 and Stable-7 symbols
  4. score_core5.R  -- both panels, one matrix, one probe mapping
  5. update the report and poster from those numbers
  6. stamp_save_ckpt() before any further pipeline run

NOT REQUIRED: re-running Sections 02-05. The discovery data has not changed
and the stability_cache is unaffected. This is a reporting correction, not a
re-analysis.
")
}
