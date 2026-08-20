## ===========================================================================
##  weighted_dim.R
##
##  Effective dimension as computed so far uses the panel's correlation matrix
##  and ignores the weights entirely. A gene that barely participates in the
##  score still counts as an independent direction. So the objective can buy
##  dimension by adding a near-inert, uncorrelated gene -- which is not the
##  same thing as spanning more of the SIGNAL.
##
##  The suspicion is concrete. In the residual panels:
##      MCEMP1  +0.73  against  +2.66 / +2.88 / +2.68
##      PFKFB3  +0.65  against  +2.78 / +2.65 / +2.47
##  and only STAT2 survives all three floor settings, which is what you would
##  expect if the extra dimension is coming from interchangeable passengers.
##
##  This replaces the metric with one that cannot be gamed that way: the
##  dimension of the score's CONTRIBUTIONS, c_j = w_j * x_j. A gene with a
##  negligible weight contributes a negligible direction, because its
##  contribution has negligible variance.
##
##  If the residual panel still clears Core-5 under this metric, the gain is
##  real. If it collapses toward 1.43, the 2.11 was an artefact -- and note
##  that Core-5's original 1.43-vs-1.25 advantage was measured the same
##  unweighted way, so the mechanism claim would need rechecking too.
##
##      source("design_panel_k.R"); source("design_residual.R")
##      source("weighted_dim.R")
##      audit_dim()
## ===========================================================================

## === 1. The two metrics =====================================================

eff_dim_unweighted <- function(X, S) {
  S <- intersect(S, colnames(X))
  e <- eigen(cor(X[, S, drop = FALSE]), symmetric = TRUE)$values
  e <- e[e > 1e-9]; exp(-sum((e / sum(e)) * log(e / sum(e))))
}

## Weight-aware: eigen-spectrum of the COVARIANCE of the weighted contributions.
## Covariance, not correlation -- correlation would rescale each contribution
## back to unit variance and throw away exactly the weight information this is
## meant to capture.
eff_dim_weighted <- function(X, S, w) {
  S <- intersect(S, colnames(X))
  C <- sweep(X[, S, drop = FALSE], 2, w[S], "*")
  e <- eigen(cov(C), symmetric = TRUE)$values
  e <- e[e > 1e-9]; exp(-sum((e / sum(e)) * log(e / sum(e))))
}

## How much of the score does each gene actually carry? A panel leaning on
## three genes out of five is a three-gene panel wearing a five-well cartridge.
contribution_share <- function(X, S, w) {
  C <- sweep(X[, S, drop = FALSE], 2, w[S], "*")
  v <- apply(C, 2, var); v / sum(v)
}


## === 2. Fit weights for any panel, so all are compared on equal terms =======

weights_for <- function(S, inp, op = OP_POINT)
  setNames(sep(inp, S, lambda_dropout(inp, S, op$dropout))$w, S)


## === 3. Audit =============================================================

CORE5_SYM <- c("GBP1", "EPSTI1", "STAT2", "GBP6", "FCGR1A")
STABLE7   <- c("ENSG00000117228","ENSG00000154451","ENSG00000115415",
               "ENSG00000133106","ENSG00000136514","ENSG00000149131",
               "ENSG00000168062")

audit_dim <- function(floors = c(0.30, 0.50, 0.70), k = K_DEVICE, M = POOL_R) {
  dat <- prepare(); X <- dat$X
  inp <- panel_inputs(X, dat$y); inp$y <- dat$y
  s03 <- load_ckpt("s03_integrated")

  panels <- list("Core-5"   = unname(s03$sym2ens[CORE5_SYM]),
                 "Stable-7" = STABLE7)
  for (q in floors) {
    r <- suppressMessages(capture_design(k, M, q))
    panels[[sprintf("Residual q=%.2f", q)]] <- r$panel
  }

  cat("\n=================== WEIGHTED vs UNWEIGHTED ===================\n")
  rows <- do.call(rbind, lapply(names(panels), function(nm) {
    S <- intersect(panels[[nm]], colnames(X))
    w <- weights_for(S, inp)
    sh <- sort(contribution_share(X, S, w), decreasing = TRUE)
    data.frame(panel = nm, k = length(S),
               dim_unweighted = eff_dim_unweighted(X, S),
               dim_weighted   = eff_dim_weighted(X, S, w),
               top3_share     = sum(utils::head(sh, 3)),
               min_share      = min(sh),
               worst_D        = panel_score(inp, S, OP_POINT)$worst,
               stringsAsFactors = FALSE)
  }))
  print(format(rows, digits = 3), row.names = FALSE)

  cat("\n  dim_weighted uses the covariance of w_j * x_j, so a gene with a tiny\n")
  cat("  weight adds a tiny direction. min_share is the fraction of score\n")
  cat("  variance carried by the panel's least active gene: a value near zero\n")
  cat("  means that well is nearly a passenger.\n")

  c5 <- rows[rows$panel == "Core-5", ]
  res <- rows[grepl("Residual", rows$panel), ]
  cat("\n--- verdict ---\n")
  gain_u <- max(res$dim_unweighted) - c5$dim_unweighted
  gain_w <- max(res$dim_weighted)   - c5$dim_weighted
  cat(sprintf("best residual panel vs Core-5: unweighted %+.2f, weighted %+.2f\n",
              gain_u, gain_w))
  if (gain_w < 0.15) {
    cat("  The gain does not survive weighting. The extra dimension was carried\n")
    cat("  by genes that barely enter the score. Do not register this panel,\n")
    cat("  and recheck the Core-5 vs Stable-7 dimension claim, which was\n")
    cat("  measured the same unweighted way.\n")
  } else if (min(res$min_share) < 0.05) {
    cat("  The gain survives weighting, but at least one panel leans on a gene\n")
    cat("  carrying under 5% of score variance. That is a well paying for\n")
    cat("  almost nothing -- justify it or drop to a smaller k.\n")
  } else {
    cat("  The gain survives weighting and every gene carries real score\n")
    cat("  variance. This is a defensible panel.\n")
  }
  invisible(rows)
}


## === 4. Stability under the non-gameable metric =============================
## The floor swapped four of five genes last time. Repeat the sweep judging on
## dim_weighted. A panel that is stable across floors under a metric that
## cannot be gamed is worth pre-registering; one that is not, is not.

capture_design <- function(k, M, q) {
  out <- utils::capture.output(r <- design_residual(k, M, floor_q = q))
  r
}

floor_stability <- function(floors = c(0.30, 0.40, 0.50, 0.60, 0.70),
                            k = K_DEVICE, M = POOL_R) {
  dat <- prepare(); X <- dat$X
  inp <- panel_inputs(X, dat$y); inp$y <- dat$y
  res <- lapply(floors, function(q) capture_design(k, M, q)$panel)
  names(res) <- sprintf("q=%.2f", floors)

  cat("\n=================== FLOOR STABILITY ===================\n")
  for (i in seq_along(res)) {
    S <- res[[i]]; w <- weights_for(S, inp)
    cat(sprintf("%-8s dim_w %.2f  %s\n", names(res)[i],
                eff_dim_weighted(X, S, w), paste(ens2sym(S), collapse = " ")))
  }
  common <- Reduce(intersect, res)
  j <- outer(seq_along(res), seq_along(res), Vectorize(function(a, b)
    length(intersect(res[[a]], res[[b]])) / length(union(res[[a]], res[[b]]))))
  cat(sprintf("\nmean pairwise Jaccard across floors: %.2f\n", mean(j[upper.tri(j)])))
  cat("genes in every floor:", if (length(common)) paste(ens2sym(common), collapse = ", ")
      else "NONE", "\n")
  cat("\n  Jaccard below ~0.6 means an undeclared threshold is choosing the\n")
  cat("  panel. Pre-registering one of these would be registering the floor,\n")
  cat("  not the method. Fix the floor on external grounds first -- or report\n")
  cat("  the genes common to all floors as the finding and the rest as free.\n")
  invisible(res)
}
