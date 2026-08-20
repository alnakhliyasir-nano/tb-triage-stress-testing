## ===========================================================================
##  design_residual.R
##
##  Ranking candidates by univariate d-prime selects for membership in the
##  dominant expression module -- which is the opposite of what you want when
##  the goal is independence. PC1 explains 96% of panel variance, so the top of
##  the d-prime ranking IS the module, and the exhaustive search then has
##  nothing well spread to choose between. That is why achievable effective
##  dimension rose with pool size (1.49 -> 1.62 -> 1.76 for M = 25/35/50) while
##  best separation stayed pinned at 4.47: widening the pool was reaching past
##  the module, one gene at a time.
##
##  This ranks on RESIDUAL d-prime instead: how much a gene discriminates after
##  PC1 has been projected out.
##
##  THE RISK, AND WHY THERE IS A FLOOR
##  ----------------------------------
##  PC1 is not nuisance. It is the disease signal. A gene can have high
##  residual d-prime because it carries independent BIOLOGY or because it
##  carries independent NOISE, and at n = 75 those look identical. Ranking on
##  residual alone would happily assemble a panel of well-spread noise.
##
##  So the pool is defined by a conjunction: raw d-prime above a floor (the
##  gene must genuinely discriminate) AND residual d-prime high (it must add
##  something PC1 does not). The floor is a judgement call, declared here and
##  swept in sensitivity_floor() rather than tuned to taste.
##
##      source("design_panel_k.R")        # prepare(), panel_inputs(), sep(), ...
##      source("design_residual.R")
##      r <- design_residual()
##      compare_panels(r)
## ===========================================================================

FLOOR_QUANTILE <- 0.50   # keep genes above the median raw d-prime, then rank
                         # what survives by residual d-prime
POOL_R         <- 35     # same search size as before, so the only change is
                         # WHICH genes are in the pool


## === 1. Residual ranking ====================================================

residual_rank <- function(X, inp, floor_q = FLOOR_QUANTILE) {
  ## PC1 of the centred candidate matrix: the module every top gene belongs to
  pc <- prcomp(scale(X, center = TRUE, scale = FALSE))
  v1 <- pc$x[, 1]
  varexp <- pc$sdev[1]^2 / sum(pc$sdev^2)

  raw <- abs(inp$delta) / sqrt(diag(inp$Sigma))

  ## residual of each gene after regressing out PC1, then its own d-prime
  res_d <- vapply(colnames(X), function(g) {
    r <- residuals(lm(X[, g] ~ v1))
    m1 <- mean(r[inp$y == "ATB"]); m0 <- mean(r[inp$y == "LTBI"])
    s  <- sd(r)
    if (!is.finite(s) || s < 1e-8) 0 else abs(m1 - m0) / s
  }, numeric(1))

  keep <- names(raw)[raw >= quantile(raw, floor_q)]
  ord  <- keep[order(-res_d[keep], keep)]      # deterministic tie-break

  cat(sprintf("PC1 explains %.1f%% of variance in the candidate matrix\n", 100 * varexp))
  cat(sprintf("floor: raw d-prime >= %.2f (the %.0fth percentile) leaves %d of %d genes\n",
              quantile(raw, floor_q), 100 * floor_q, length(keep), length(raw)))
  cat(sprintf("correlation between raw and residual d-prime: %.2f\n",
              cor(raw[keep], res_d[keep])))
  cat("  Strongly negative means the two rankings genuinely disagree, which is\n")
  cat("  the premise of this whole approach. Near zero means they are simply\n")
  cat("  unrelated and residual ranking is picking something else entirely.\n")
  list(order = ord, raw = raw, res = res_d, pc1_var = varexp)
}


## === 2. Design on the residual pool =========================================

design_residual <- function(k = K_DEVICE, M = POOL_R, floor_q = FLOOR_QUANTILE,
                            op = OP_POINT) {
  dat <- prepare(); X <- dat$X; y <- dat$y
  inp <- panel_inputs(X, y); inp$y <- y

  rr <- residual_rank(X, inp, floor_q)
  pool <- rr$order[seq_len(min(M, length(rr$order)))]
  cat("\ntop of the residual pool:", paste(ens2sym(utils::head(pool, 10)),
                                           collapse = ", "), "\n")

  combos <- combn(length(pool), k)
  cat(sprintf("evaluating %s panels\n", format(ncol(combos), big.mark = ",")))
  wd <- apply(combos, 2, function(ii) panel_score(inp, pool[ii], op)$worst)

  ## Same rule as design_maxdim: separation is a constraint, spread the target.
  thr <- (1 - EPS_D) * max(wd)
  ok  <- which(wd >= thr)
  R   <- cor(X[, pool, drop = FALSE])
  ed  <- vapply(ok, function(j) eff_dim_R(R[combos[, j], combos[, j]]), numeric(1))
  best <- ok[order(-ed, -wd[ok],
                   vapply(ok, function(j) paste(sort(pool[combos[, j]]), collapse = ""),
                          character(1)))[1]]

  S <- pool[combos[, best]]
  w <- sep(inp, S, lambda_dropout(inp, S, op$dropout))$w
  sc <- panel_score(inp, S, op)
  Rp <- cor(X[, S, drop = FALSE])

  cat("\n=============== RESIDUAL-RANKED PANEL ===============\n")
  cat("genes  :", paste(ens2sym(S), collapse = ", "), "\n")
  cat("weights:", paste(sprintf("%+.2f", w), collapse = "  "), "\n")
  cat(sprintf("effective dimension %.2f of %d   worst-case D %.2f   max |r| %.2f\n",
              eff_dim_R(Rp), k, sc$worst, max(abs(Rp[upper.tri(Rp)]))))
  cat(sprintf("binding stress: %s\n", sc$binding))

  list(panel = S, weights = setNames(w, S), eff_dim = eff_dim_R(Rp),
       worst_D = sc$worst, pool = pool, data = dat, inputs = inp, rank = rr)
}


## === 3. Three-way comparison ================================================
## Everything on one matrix, sizes stated. Effective dimension has a ceiling of
## the gene count, so a 7-gene panel is not directly comparable with a 5-gene
## one -- the per-gene column exists to make that explicit rather than to be
## quoted on its own.

CORE5_SYM <- c("GBP1", "EPSTI1", "STAT2", "GBP6", "FCGR1A")
STABLE7   <- c("ENSG00000117228","ENSG00000154451","ENSG00000115415",
               "ENSG00000133106","ENSG00000136514","ENSG00000149131",
               "ENSG00000168062")

compare_panels <- function(r) {
  X <- r$data$X; inp <- r$inputs
  s03 <- load_ckpt("s03_integrated")
  core5 <- unname(s03$sym2ens[CORE5_SYM])

  row <- function(lbl, S) {
    S <- intersect(S, colnames(X))
    Rp <- cor(X[, S, drop = FALSE])
    data.frame(panel = lbl, k = length(S),
               eff_dim = eff_dim_R(Rp),
               dim_per_gene = eff_dim_R(Rp) / length(S),
               worst_D = panel_score(inp, S, OP_POINT)$worst,
               max_r = max(abs(Rp[upper.tri(Rp)])),
               genes = paste(ens2sym(S), collapse = " "),
               stringsAsFactors = FALSE)
  }
  tab <- rbind(row("Core-5 (capped greedy)", core5),
               row("Stable-7 (stability)",   STABLE7),
               row("Residual-ranked",        r$panel))
  print(format(tab, digits = 3), row.names = FALSE)

  cat("\n--- is this worth a third sealed-cohort attempt? ---\n")
  gain <- tab$eff_dim[3] - tab$eff_dim[1]
  cat(sprintf("residual panel vs Core-5: dimension %+.2f, separation %+.2f\n",
              gain, tab$worst_D[3] - tab$worst_D[1]))
  if (gain < 0.15) {
    cat("  Gain under 0.15 at equal k. Too small to found a transfer prediction\n")
    cat("  on -- Core-5 beat Stable-7 across a gap of 0.18, and that is the only\n")
    cat("  evidence the mechanism has. Do NOT spend a sealed-cohort attempt.\n")
  } else {
    cat("  A gain of this size supports a pre-registered prediction that the\n")
    cat("  residual panel transfers at least as well as Core-5. Write it down,\n")
    cat("  countersign it, run once, and report whichever way it falls.\n")
  }
  cat("\n  Note this is one comparison on 75 subjects. Effective dimension\n")
  cat("  predicting transfer rests on a single pair of panels; treat it as a\n")
  cat("  hypothesis under test, not as an established criterion.\n")
  invisible(tab)
}


## === 4. Does the answer depend on the floor? ================================
## The floor is a judgement call. If the panel is stable across plausible
## values, the choice is not doing the work. If it swings, say so and report
## the range rather than a point.

sensitivity_floor <- function(k = K_DEVICE, M = POOL_R,
                              qs = c(0.30, 0.50, 0.70)) {
  base <- NULL
  for (q in qs) {
    r <- design_residual(k, M, floor_q = q)
    if (is.null(base)) base <- r$panel
    cat(sprintf(">>> floor %.2f : dim %.2f, D %.2f, %d/%d shared with the %.2f panel\n\n",
                q, r$eff_dim, r$worst_D, length(intersect(r$panel, base)), k, qs[1]))
  }
  cat("Genes surviving every floor are the ones the threshold does not decide.\n")
}
