## ===========================================================================
##  pool_limits.R
##
##  Two corrections to what design_maxdim() appeared to show.
##
##  (1) The correlation of 0.05 between separation and effective dimension was
##      measured INSIDE the admissible band -- the top 2.6% of panels, a range
##      5% wide. Range restriction attenuates correlation toward zero almost by
##      construction. Measure it across all 324,632 panels instead.
##
##  (2) The best dimension available anywhere in the band is 1.62; Core-5
##      reaches 1.86. So Core-5's spread is NOT REACHABLE from a pool of the
##      top 35 genes by univariate d-prime -- those are the tightly correlated
##      module core, and the correlation cap got its spread by walking past
##      them. If that is right, the pool truncation is the binding constraint,
##      not the objective, and the fix is to widen or re-rank the pool.
##
##      source("design_panel_k.R"); source("design_maxdim.R"); source("pool_limits.R")
##      full_correlation(md)
##      pool_sweep()
## ===========================================================================

## === 1. The unrestricted relationship =======================================

full_correlation <- function(md, sample_n = 60000) {
  X <- md$data$X; pool <- md$pool; combos <- md$combos
  R <- cor(X[, pool, drop = FALSE])
  idx <- if (ncol(combos) > sample_n)
    round(seq(1, ncol(combos), length.out = sample_n)) else seq_len(ncol(combos))
  cat(sprintf("computing effective dimension for %s panels...\n",
              format(length(idx), big.mark = ",")))
  ed <- vapply(idx, function(j) eff_dim_R(R[combos[, j], combos[, j]]), numeric(1))
  wd <- md$worstD[idx]

  cat(sprintf("\nacross the FULL range: D %.2f-%.2f, dimension %.2f-%.2f\n",
              min(wd), max(wd), min(ed), max(ed)))
  cat(sprintf("correlation: %.2f  (was %.2f inside the 5%% band)\n",
              cor(wd, ed), cor(md$worstD[md$ok], md$effdim_ok)))
  cat(if (cor(wd, ed) < -0.3)
        "  Negative: separation IS bought with redundancy. The suppressor\n  effect is real and the band simply hid it.\n"
      else if (abs(cor(wd, ed)) <= 0.3)
        "  Still near zero: the two are genuinely independent in this pool.\n  Maximising separation does not seek redundancy -- the pool is just\n  uniformly correlated, so nothing on offer is well spread.\n"
      else
        "  Positive: better-separating panels are also better spread, which\n  would mean the original objective needed no inversion at all.\n")
  invisible(data.frame(worst_D = wd, eff_dim = ed))
}


## === 2. Is the pool the constraint? =========================================
## Widen M and ask what dimension becomes reachable. If the ceiling rises with
## M, the truncation was the limit; if it plateaus near 1.6, the gene pool
## itself cannot supply independence and Core-5's 1.86 came from somewhere the
## d-prime ranking does not reach.

pool_sweep <- function(k = K_DEVICE, Ms = c(25, 35, 50), eps = EPS_D,
                       op = OP_POINT, cap_combos = 3e6) {
  dat <- prepare(); X <- dat$X; y <- dat$y
  inp <- panel_inputs(X, y)
  dprime <- abs(inp$delta) / sqrt(diag(inp$Sigma))
  ordered <- names(dprime)[order(-dprime, names(dprime))]

  core5 <- tryCatch(load_ckpt("s08_india")$core, error = function(e) NULL)
  out <- do.call(rbind, lapply(Ms, function(M) {
    pool <- ordered[seq_len(min(M, length(ordered)))]
    nc <- choose(length(pool), k)
    if (nc > cap_combos) {
      cat(sprintf("M = %d skipped: %s panels exceeds the cap\n",
                  M, format(nc, big.mark = ",")))
      return(NULL)
    }
    combos <- combn(length(pool), k)
    wd <- apply(combos, 2, function(ii) panel_score(inp, pool[ii], op)$worst)
    ok <- which(wd >= (1 - eps) * max(wd))
    R  <- cor(X[, pool, drop = FALSE])
    ed <- vapply(ok, function(j) eff_dim_R(R[combos[, j], combos[, j]]), numeric(1))
    best <- ok[which.max(ed)]
    cat(sprintf("M = %-3d  %s panels  best D %.2f  best dimension in band %.2f  (%s)\n",
                M, format(nc, big.mark = ","), max(wd), max(ed),
                paste(ens2sym(pool[combos[, best]]), collapse = " ")))
    data.frame(M = M, n_panels = nc, best_D = max(wd), best_dim = max(ed))
  }))

  if (!is.null(core5)) {
    cat(sprintf("\nCore-5 dimension for comparison: %.2f\n",
                eff_dim_R(cor(X[, intersect(core5, colnames(X)), drop = FALSE]))))
    rk <- match(core5, ordered)
    cat("Core-5's genes sit at d-prime ranks:",
        paste(ifelse(is.na(rk), "not in pool", rk), collapse = ", "), "\n")
    cat("Any rank beyond M is a gene the search could never have considered.\n")
  }
  cat("\nIf best_dim rises with M, the truncation was the constraint and the\n")
  cat("pool should be widened or ranked on something other than d-prime.\n")
  cat("If it plateaus below Core-5, independence is not available at the top\n")
  cat("of the d-prime ranking at all, and the ranking itself is the problem.\n")
  invisible(out)
}


## === 3. If the ranking is the problem, rank differently =====================
## Greedy forward selection that scores a gene by what it ADDS: separation
## gained per unit of correlation with what is already chosen. Deterministic,
## and it can reach genes the d-prime ranking buries.

design_greedy_spread <- function(k = K_DEVICE, M = 200, op = OP_POINT) {
  dat <- prepare(); X <- dat$X; y <- dat$y
  inp <- panel_inputs(X, y)
  dprime <- abs(inp$delta) / sqrt(diag(inp$Sigma))
  pool <- names(dprime)[order(-dprime, names(dprime))][seq_len(min(M, length(dprime)))]
  R <- cor(X[, pool, drop = FALSE])

  keep <- pool[1]
  while (length(keep) < k) {
    cand <- setdiff(pool, keep)
    gain <- vapply(cand, function(g) {
      d_new <- panel_score(inp, c(keep, g), op)$worst
      d_old <- panel_score(inp, keep, op)$worst
      (d_new - d_old) / (1 + max(abs(R[g, keep])))   # gain, discounted by overlap
    }, numeric(1))
    keep <- c(keep, cand[order(-gain, cand)][1])     # deterministic tie-break
  }
  sc <- panel_score(inp, keep, op)
  cat("\n=============== GREEDY SPREAD PANEL ===============\n")
  cat("genes:", paste(ens2sym(keep), collapse = ", "), "\n")
  cat(sprintf("worst-case D %.2f   effective dimension %.2f of %d   max |r| %.2f\n",
              sc$worst, eff_dim_R(cor(X[, keep, drop = FALSE])), k,
              max(abs(cor(X[, keep, drop = FALSE])[upper.tri(diag(k))]))))
  cat("Pool of", M, "genes -- far beyond what exhaustive search can cover, which\n")
  cat("is the point: greedy trades the global optimum for reach.\n")
  invisible(keep)
}
