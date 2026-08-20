## ===========================================================================
##  design_maxdim.R
##
##  The diagnostics said three things that force this rewrite:
##
##    * worst_D cannot separate the candidates -- 293 of 300 indistinguishable
##    * the device parameters do not move the argmax at all, because a
##      homogeneous module is uniformly vulnerable, so a near-uniform diagonal
##      inflation leaves the ranking unchanged
##    * maximising Mahalanobis distance REWARDS correlation. Two correlated
##      genes let Sigma^-1 cancel shared noise, so the objective sought
##      redundancy: effective dimension 1.39 of 5, worse than the capped
##      Core-5's 1.86.
##
##  So invert it. Separation becomes a CONSTRAINT (stay within eps of the best
##  achievable, which the bootstrap says is a band of statistically identical
##  panels anyway) and effective dimension becomes the OBJECTIVE -- because it
##  is deterministic, precisely measurable at n = 75, and it is what actually
##  predicted transfer on the 180-subject cohort.
##
##      source("design_panel_k.R"); source("design_maxdim.R")
##      md <- design_maxdim()
## ===========================================================================

EPS_D <- 0.05      # allowed shortfall in worst-case separation, declared here

eff_dim_R <- function(R) {
  e <- eigen(R, symmetric = TRUE)$values; e <- e[e > 1e-9]
  exp(-sum((e / sum(e)) * log(e / sum(e))))
}

design_maxdim <- function(k = K_DEVICE, M = POOL_M, eps = EPS_D, op = OP_POINT) {
  dat <- prepare()
  X <- dat$X; y <- dat$y
  inp <- panel_inputs(X, y)

  dprime <- abs(inp$delta) / sqrt(diag(inp$Sigma))
  pool <- names(dprime)[order(-dprime, names(dprime))][seq_len(min(M, length(dprime)))]
  combos <- combn(length(pool), k)
  cat(sprintf("evaluating %s panels\n", format(ncol(combos), big.mark = ",")))

  Wd <- apply(combos, 2, function(ii) panel_score(inp, pool[ii], op)$worst)
  thr <- (1 - eps) * max(Wd)
  ok <- which(Wd >= thr)
  cat(sprintf("%s panels within %.0f%% of the best separation (D >= %.2f)\n",
              format(length(ok), big.mark = ","), 100 * eps, thr))

  Rall <- cor(X[, pool, drop = FALSE])
  ed <- vapply(ok, function(j) eff_dim_R(Rall[combos[, j], combos[, j]]), numeric(1))

  ## deterministic tie-break: effective dimension, then separation, then the
  ## gene names. Never leave the winner to matrix ordering.
  best <- ok[order(-ed, -Wd[ok],
                   vapply(ok, function(j) paste(sort(pool[combos[, j]]), collapse = ""),
                          character(1)))[1]]
  S <- pool[combos[, best]]
  w <- sep(inp, S, lambda_dropout(inp, S, op$dropout))$w
  sc <- panel_score(inp, S, op)

  cat("\n=============== MAX-DIMENSION PANEL ===============\n")
  cat("genes  :", paste(ens2sym(S), collapse = ", "), "\n")
  cat("weights:", paste(sprintf("%+.2f", w), collapse = "  "), "\n")
  cat(sprintf("effective dimension %.2f of %d   (max-D panel gave 1.39, Core-5 1.86)\n",
              eff_dim_R(cor(X[, S, drop = FALSE])), k))
  cat(sprintf("worst-case D %.2f vs best achievable %.2f  (%.1f%% shortfall, binding %s)\n",
              sc$worst, max(Wd), 100 * (1 - sc$worst / max(Wd)), sc$binding))
  cat(sprintf("max pairwise |r| %.2f\n", max(abs(cor(X[, S, drop = FALSE])[upper.tri(diag(k))]))))

  list(panel = S, weights = setNames(w, S), inputs = inp, pool = pool,
       combos = combos, worstD = Wd, effdim_ok = ed, ok = ok,
       eff_dim = eff_dim_R(cor(X[, S, drop = FALSE])), data = dat)
}


## === Does spread cost anything measurable? ==================================
## The whole argument is that it does not: separation cannot be resolved among
## these panels, so buying dimension with it is buying something for nothing.
## This shows the trade-off explicitly, so the claim can be checked.

dim_vs_D <- function(md, n = 12) {
  d <- data.frame(worst_D = md$worstD[md$ok], eff_dim = md$effdim_ok)
  d <- d[order(-d$eff_dim), ]
  cat("\nthe frontier -- top panels by effective dimension:\n")
  print(round(utils::head(d, n), 3), row.names = FALSE)
  cat(sprintf("\nacross the admissible band: D spans %.2f-%.2f, dimension %.2f-%.2f\n",
              min(d$worst_D), max(d$worst_D), min(d$eff_dim), max(d$eff_dim)))
  cat(sprintf("correlation between the two: %.2f\n", cor(d$worst_D, d$eff_dim)))
  cat("A strong negative correlation is the finding: within panels that are\n")
  cat("statistically equivalent, separation is bought with redundancy. That is\n")
  cat("the suppressor effect, and it is why maximising Mahalanobis distance\n")
  cat("produced a WORSE-transferring panel than a crude correlation cap.\n")
  invisible(d)
}


## === What to do with this ===================================================
##
## Compare three panels on the sealed cohorts, as ONE planned comparison:
##   Core-5        capped greedy      eff dim 1.86
##   max-D         this objective     eff dim 1.39
##   max-dimension inverted objective eff dim ?
##
## If effective dimension orders their external AUROC, you have a prospective
## confirmation of the mechanism, on top of the retrospective Core-5 vs
## Stable-7 result. That is a real methodological claim: on a single-module
## signature, select for spread across the module subject to a separation
## floor, not for separation itself.
##
## If it does not order them, the dimension-transfer link was a coincidence of
## one comparison and should be dropped. Either way declare all three panels
## and the predicted ordering BEFORE running anything, and report the result
## whichever way it falls. You have already done this once and had two of four
## predictions fail; that is what made the last result credible.
