## ===========================================================================
##  score_core5.R
##
##  The s08/s09 checkpoints were written by a K_STAR = 15 run, not the run that
##  produced the poster: s08$model has 15 genes and india_auc is 0.8661, not
##  0.879. Every "Core-5" figure taken from them is the wrong panel.
##
##  This rebuilds the published five-gene Core-5 and scores it on both cohorts
##  under the pipeline's own procedure, so the head-to-head is between the
##  panels it claims to be between.
##
##  This is RECONSTRUCTION, not a new attempt. Core-5 was frozen before
##  unsealing and its numbers are already published; recovering them is not
##  selection. Nothing new is chosen here.
##
##      source("design_panel_k.R")     # for prepare(), de_pool(), lcpm_test()
##      source("score_core5.R")
##      cmp <- score_core5()
## ===========================================================================

CORE5_SYM  <- c("GBP1", "EPSTI1", "STAT2", "GBP6", "FCGR1A")
STABLE7    <- c("ENSG00000117228","ENSG00000154451","ENSG00000115415",
                "ENSG00000133106","ENSG00000136514","ENSG00000149131",
                "ENSG00000168062")
SEED_FIT   <- 20260819L      # cv.glmnet is seeded here; the earlier run was not

fit_panel <- function(panel, s03) {
  X_raw <- t(s03$logCPM)[, panel, drop = FALSE]
  y     <- factor(s03$disc_meta2$group,  levels = c("LTBI", "ATB"))
  coh   <- factor(s03$disc_meta2$cohort)
  sc    <- fit_cohort_scaler(X_raw, coh)
  set.seed(SEED_FIT)
  m     <- ridge_fit(apply_cohort_scaler(X_raw, coh, sc), y, panel)
  list(model = m, scaler = sc, y = y, cohort = coh)
}

score_india <- function(fit, panel, s03) {
  Xi <- t(cpm(s03$val_counts, log = TRUE))[, panel, drop = FALSE]
  yi <- factor(s03$val_meta$group, levels = c("LTBI", "ATB"))
  list(p = ridge_prob(fit$model, scale(Xi)), y = yi)
}

score_kaforou <- function(fit, panel, panel_sym, matched) {
  Xk <- matched$Xk
  if (all(panel %in% colnames(Xk))) Xk <- Xk[, panel, drop = FALSE]
  else { Xk <- Xk[, panel_sym, drop = FALSE]; colnames(Xk) <- panel }
  list(p = ridge_prob(fit$model, scale(Xk)), y = matched$yk)
}

auc_of_roc <- function(y, p)
  pROC::roc(y, p, levels = c("LTBI", "ATB"), direction = "<", quiet = TRUE)

score_core5 <- function() {
  s03 <- load_ckpt("s03_integrated")
  core5 <- unname(s03$sym2ens[CORE5_SYM])
  if (anyNA(core5)) stop("Core-5 symbols did not all resolve")

  matched <- tryCatch(readRDS(file.path(ROOT, "gse37250_matched.rds")),
                      error = function(e) NULL)
  if (is.null(matched))
    stop("gse37250_matched.rds missing. Rebuild it with the UNION of Core-5\n",
         "  and Stable-7 symbols, or the two panels cannot be scored on the\n",
         "  same matrix:\n    ",
         paste(union(CORE5_SYM, ens2sym(STABLE7)), collapse = ", "))
  have <- colnames(matched$Xk)
  if (!all(CORE5_SYM %in% have) && !all(core5 %in% have))
    stop("the matched matrix holds only Stable-7's genes. Re-run\n",
         "  build_gse37250_matrix.R with PANEL_SYM set to the union above.")

  out <- list()
  for (nm in c("Core-5", "Stable-7")) {
    pan <- if (nm == "Core-5") core5 else STABLE7
    sym <- if (nm == "Core-5") CORE5_SYM else ens2sym(STABLE7)
    f  <- fit_panel(pan, s03)
    ri <- score_india(f, pan, s03)
    rk <- score_kaforou(f, pan, sym, matched)
    out[[nm]] <- list(india = ri, kaforou = rk, panel = pan)
    cat(sprintf("\n%-9s (%d genes)  India %.3f   GSE37250 %.3f\n", nm, length(pan),
                as.numeric(pROC::auc(auc_of_roc(ri$y, ri$p))),
                as.numeric(pROC::auc(auc_of_roc(rk$y, rk$p)))))
  }

  cat("\n--- paired DeLong, the comparison the report claims to make ---\n")
  for (co in c("india", "kaforou")) {
    a <- out[["Core-5"]][[co]]; b <- out[["Stable-7"]][[co]]
    if (!identical(as.character(a$y), as.character(b$y))) {
      cat(sprintf("  %-9s subjects do not align; skipped\n", co)); next
    }
    ra <- auc_of_roc(a$y, a$p); rb <- auc_of_roc(b$y, b$p)
    tt <- pROC::roc.test(rb, ra, method = "delong", paired = TRUE)
    cat(sprintf("  %-9s n=%3d  Core-5 %.3f  Stable-7 %.3f  p = %.4f  %s\n",
                co, length(a$y), as.numeric(pROC::auc(ra)), as.numeric(pROC::auc(rb)),
                tt$p.value,
                if (tt$p.value < 0.05) "distinguishable" else "NOT distinguishable"))
  }

  cat("\n--- effective dimension, same matrix, sizes stated ---\n")
  X <- prepare()$X
  ed <- function(g) { g <- intersect(g, colnames(X))
    e <- eigen(cor(X[, g, drop = FALSE]), symmetric = TRUE)$values
    e <- e[e > 1e-9]; exp(-sum((e/sum(e)) * log(e/sum(e)))) }
  cat(sprintf("  Core-5    %.2f of 5\n  Stable-7  %.2f of 7\n", ed(core5), ed(STABLE7)))
  cat("\n  Effective dimension has a ceiling of the gene count, so it must never\n")
  cat("  be compared across panels of different sizes without saying so. The\n")
  cat("  earlier 2.00-vs-1.32 contrast was a 15-gene set against a 7-gene one.\n")

  cat("\n--- what must change in the write-up ---\n")
  cat("  * every 'Core-5' external figure sourced from s08/s09 was a 15-gene\n")
  cat("    panel. Replace with the numbers above, or relabel honestly.\n")
  cat("  * the dimension-transfer mechanism compared 15 genes with 7, so it is\n")
  cat("    confounded with panel size. Withdraw it until it can be tested at\n")
  cat("    equal k. It is a hypothesis, not a result.\n")
  cat("  * save_ckpt records no provenance, so a later k=15 run silently\n")
  cat("    overwrote the poster's checkpoint. Stamp K_STAR, the panel and a\n")
  cat("    timestamp into every checkpoint from now on.\n")
  invisible(out)
}
