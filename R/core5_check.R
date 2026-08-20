## ===========================================================================
##  core5_check.R
##
##  pool_sweep() printed FIFTEEN d-prime ranks for what was labelled Core-5.
##  s08$core is therefore not a five-gene panel, and every effective-dimension
##  comparison against "Core-5" in this project used it -- with "of 5" printed
##  as a hardcoded string that was never checked against length().
##
##  That comparison became a headline finding. Verify it before anything else.
##
##      source("core5_check.R"); check_core5(); pool_sweep_big()
## ===========================================================================

CORE5_SYMBOLS <- c("GBP1", "EPSTI1", "STAT2", "GBP6", "FCGR1A")   # as published
STABLE7 <- c("ENSG00000117228","ENSG00000154451","ENSG00000115415",
             "ENSG00000133106","ENSG00000136514","ENSG00000149131",
             "ENSG00000168062")

eff_dim_R <- function(R) {
  e <- eigen(R, symmetric = TRUE)$values; e <- e[e > 1e-9]
  exp(-sum((e / sum(e)) * log(e / sum(e))))
}

check_core5 <- function() {
  s08 <- load_ckpt("s08_india"); s03 <- load_ckpt("s03_integrated")
  stored <- s08$core

  cat("\n--- what s08$core actually is ---\n")
  cat("length:", length(stored), "\n")
  cat("genes :", paste(ens2sym(stored), collapse = ", "), "\n")
  if (!is.null(s08$core_sym)) cat("core_sym:", paste(s08$core_sym, collapse = ", "), "\n")
  cat("\nOther panel-shaped fields in s08:\n")
  for (nm in names(s08)) {
    v <- s08[[nm]]
    if (is.character(v) && length(v) %in% 3:20) {
      ## core_sym is already symbols; calling ens2sym on it throws
      lbl <- if (all(grepl("^ENSG", v))) paste(utils::head(ens2sym(v), 8), collapse = ", ")
             else paste(utils::head(v, 8), collapse = ", ")
      cat(sprintf("  %-16s length %2d : %s\n", nm, length(v), lbl))
    }
  }

  ## THE DECISIVE CHECK: how many genes does the stored MODEL actually use?
  ## ridge_fit records its genes, so this says what produced india_prob --
  ## independent of whatever the `core` field is labelled.
  cat("\n--- what the stored MODELS were fitted on ---\n")
  for (nm in c("model", "model_rank")) {
    m <- s08[[nm]]
    if (!is.null(m) && !is.null(m$genes))
      cat(sprintf("  s08$%-11s %2d genes : %s\n", nm, length(m$genes),
                  paste(ens2sym(m$genes), collapse = ", ")))
  }
  s09 <- tryCatch(load_ckpt("s09_gse37250"), error = function(e) NULL)
  if (!is.null(s09)) {
    cat(sprintf("  s09 scored n = %s, AUROC z = %s\n",
                s09$n, signif(s09$auc_z, 4)))
    cat("  s09 has no model of its own; it reuses s08's. So if s08 is the\n")
    cat("  15-gene run, the GSE37250 comparison is against 15 genes too.\n")
  }
  cat(sprintf("\n  poster reports Core-5 India 0.879; s08$india_auc = %s\n",
              if (is.null(s08$india_auc)) "absent" else signif(s08$india_auc, 4)))
  cat("  If that is not 0.879, this checkpoint is not the poster's run and\n")
  cat("  every 'Core-5' number taken from it is the wrong panel.\n")

  ## the published five, resolved from symbols rather than trusting a checkpoint
  c5 <- unname(s03$sym2ens[CORE5_SYMBOLS])
  cat("\npublished Core-5 resolves to", sum(!is.na(c5)), "of 5 Ensembl IDs\n")
  c5 <- c5[!is.na(c5)]

  dat <- prepare(); X <- dat$X
  fmt <- function(lbl, g) {
    g <- intersect(g, colnames(X))
    if (length(g) < 2) { cat(sprintf("  %-28s not enough genes in pool\n", lbl)); return(invisible()) }
    R <- cor(X[, g, drop = FALSE])
    cat(sprintf("  %-28s %2d genes  eff dim %.2f  mean |r| %.3f\n",
                lbl, length(g), eff_dim_R(R), mean(abs(R[upper.tri(R)]))))
  }
  cat("\n--- effective dimension, computed on the SAME matrix, sizes stated ---\n")
  fmt("Core-5 (published five)", c5)
  fmt("s08$core (whatever it is)", stored)
  fmt("Stable-7", STABLE7)
  cat("\nOnly the first line is a fair comparator for a five-gene design.\n")
  cat("If it differs materially from the 1.86 / 2.00 reported earlier, the\n")
  cat("effective-dimension finding must be recomputed everywhere it appears --\n")
  cat("PROJECT_REPORT.md section 11, and the poster's mechanism panel.\n")
  cat("Effective dimension is not comparable across panels of different sizes:\n")
  cat("its ceiling is the gene count, so a 15-gene set will beat a 5-gene set\n")
  cat("almost automatically.\n")
  invisible(list(published = c5, stored = stored))
}


## === push the pool further ==================================================
## Separation plateaued at 4.47 from M = 25 onward while dimension kept rising,
## so widening the pool is free. Find where dimension stops improving.

pool_sweep_big <- function(k = K_DEVICE, Ms = c(50, 60, 70), eps = EPS_D,
                           op = OP_POINT) {
  dat <- prepare(); X <- dat$X; y <- dat$y
  inp <- panel_inputs(X, y)
  dprime <- abs(inp$delta) / sqrt(diag(inp$Sigma))
  ordered <- names(dprime)[order(-dprime, names(dprime))]

  for (M in Ms) {
    nc <- choose(M, k)
    cat(sprintf("\nM = %d : %s panels", M, format(nc, big.mark = ",")))
    t0 <- Sys.time()
    pool <- ordered[seq_len(M)]
    combos <- combn(M, k)
    wd <- apply(combos, 2, function(ii) panel_score(inp, pool[ii], op)$worst)
    ok <- which(wd >= (1 - eps) * max(wd))
    R  <- cor(X[, pool, drop = FALSE])
    ed <- vapply(ok, function(j) eff_dim_R(R[combos[, j], combos[, j]]), numeric(1))
    b  <- ok[which.max(ed)]
    cat(sprintf("  (%s)\n  best D %.2f  best dim %.2f  %s\n",
                format(round(Sys.time() - t0)), max(wd), max(ed),
                paste(ens2sym(pool[combos[, b]]), collapse = " ")))
  }
  cat("\nIf dimension is still climbing at M = 70, the ranking is the problem:\n")
  cat("d-prime orders genes by module membership, which is the opposite of what\n")
  cat("you want when the goal is independence. Ranking candidates on residual\n")
  cat("d-prime after projecting out PC1 would reach the spread genes directly,\n")
  cat("and would be a better-motivated filter than widening M forever.\n")
}
