## ===========================================================================
##  design_diagnostics.R  --  four checks on the deterministic design
##
##      source("design_panel_k.R"); out <- run_design()
##      source("design_diagnostics.R"); diagnose(out)
##
##  Each asks a question the main output cannot answer about itself.
## ===========================================================================

## === 1. Is the analytic D consistent with the actual scores? ================
## D is a modelling claim: linear score, equal within-class covariance,
## Gaussian. If the empirical separation of the panel's own score matches, the
## formula is sound and the gap to 0.977 is pure selection optimism. If the
## empirical value is much lower, Sigma^-1 is inflating on a near-singular
## correlated block and SHRINK must go up.

check_D <- function(out) {
  S <- out$result$panel; w <- out$result$weights
  X <- out$data$X; y <- out$data$y
  s <- as.numeric(X[, S, drop = FALSE] %*% w)
  d <- mean(s[y == "ATB"]) - mean(s[y == "LTBI"])
  sp <- sqrt(((sum(y=="ATB")-1)*var(s[y=="ATB"]) +
              (sum(y=="LTBI")-1)*var(s[y=="LTBI"])) / (length(y)-2))
  emp <- d / sp
  cat(sprintf("\n1. analytic clean D %.2f   empirical D of the score %.2f   %s\n",
              out$result$clean_D, emp,
              if (abs(emp - out$result$clean_D) < 0.5) "consistent"
              else "*** FORMULA INFLATED -- raise SHRINK ***"))
  cat(sprintf("   in-sample AUROC of this score: %.4f\n",
              as.numeric(pROC::auc(pROC::roc(y, s, levels = c("LTBI","ATB"),
                                             direction = "<", quiet = TRUE)))))
  cat("   honest nested AUROC at k = 5 was 0.977. The difference between that\n")
  cat("   and the line above is what selection on 75 samples buys you.\n")
  invisible(emp)
}


## === 2. Which genes carry the equivalence set? ==============================
## An empty intersection across 293 panels says little -- with 5 genes drawn
## from 35, near-total overlap would be surprising. Gene-level frequency is the
## informative summary, and it is the soft version of a stable core.

equiv_genes <- function(out, thresh = 0.5) {
  res <- out$result; eq <- out$equivalence
  cand <- order(-res$scores)[seq_len(length(eq$p))]
  members <- lapply(eq$keep, function(i) res$pool[res$combos[, cand[i]]])
  tab <- sort(table(unlist(members)), decreasing = TRUE) / length(members)
  cat(sprintf("\n2. %d panels in the equivalence set, %d distinct genes used\n",
              length(members), length(tab)))
  print(round(head(setNames(as.numeric(tab), ens2sym(names(tab))), 12), 2))
  cat(sprintf("   genes in >%.0f%% of the set: %s\n", 100*thresh,
              paste(ens2sym(names(tab)[tab > thresh]), collapse = ", ")))
  cat("   That is the honest 'core' -- not the empty strict intersection.\n")
  invisible(tab)
}


## === 3. Does the objective spread across the module? ========================
## Effective dimension = exponentiated entropy of the correlation spectrum: how
## many independent directions the panel actually spans. Core-5 spanned 2.00 of
## 5, Stable-7 1.32 of 7. The objective should beat both without a cap, since
## it penalises redundancy through w'Sigma w rather than by a hard rule.

eff_dim <- function(S, X) {
  g <- intersect(S, colnames(X)); if (length(g) < 2) return(NA_real_)
  e <- eigen(cor(X[, g, drop = FALSE]), symmetric = TRUE)$values
  e <- e[e > 1e-9]; exp(-sum((e/sum(e)) * log(e/sum(e))))
}

check_spread <- function(out) {
  X <- out$data$X; S <- out$result$panel
  core5 <- tryCatch(load_ckpt("s08_india")$core, error = function(e) NULL)
  cat(sprintf("\n3. effective dimension -- designed panel %.2f of %d\n",
              eff_dim(S, X), length(S)))
  if (!is.null(core5) && all(core5 %in% colnames(X)))
    cat(sprintf("                            Core-5 (capped)  %.2f of 5\n",
                eff_dim(core5, X)))
  cat("   If the designed panel spans more, redundancy control fell out of the\n")
  cat("   objective and CORR_CAP is redundant machinery.\n")
}


## === 4. Is the panel a property of the data or of the device spec? ==========
## sigma, p and L are claims about hardware. If the panel flips when they move
## within their plausible range, 'the device determines the panel' is not a
## safe statement and the range must be reported, not a point.

sweep_device <- function(out, k = K_DEVICE, M = POOL_M) {
  X <- out$data$X; y <- out$data$y; base <- out$result$panel
  grid <- list(
    list(lbl = "dropout 10%",  op = modifyList(OP_POINT, list(dropout = 0.10))),
    list(lbl = "dropout 15%",  op = OP_POINT),
    list(lbl = "dropout 20%",  op = modifyList(OP_POINT, list(dropout = 0.20))),
    list(lbl = "noise CV 0.05",op = modifyList(OP_POINT, list(noise   = 0.05))),
    list(lbl = "noise CV 0.20",op = modifyList(OP_POINT, list(noise   = 0.20))),
    list(lbl = "8 levels",     op = modifyList(OP_POINT, list(quantize = 8))),
    list(lbl = "64 levels",    op = modifyList(OP_POINT, list(quantize = 64))))
  cat("\n4. sensitivity of the panel to the device specification\n")
  for (g in grid) {
    r <- design_panel(X, y, k, M, g$op)
    cat(sprintf("   %-14s %-46s %s\n", g$lbl,
                paste(ens2sym(r$panel), collapse = ", "),
                sprintf("%d/%d shared", length(intersect(r$panel, base)), k)))
  }
  cat("   Genes shared with the baseline panel across every setting are the\n")
  cat("   ones the hardware assumptions do not decide.\n")
}


diagnose <- function(out) {
  check_D(out); equiv_genes(out); check_spread(out); sweep_device(out)
  cat("\n---\nNext, and more important than any of the above:\n")
  cat("  run_design(do_loo = TRUE)  -- selection frequency across 75 designs.\n")
  cat("  Determinism says the same data give the same panel. It says nothing\n")
  cat("  about whether different subjects would.\n")
}
