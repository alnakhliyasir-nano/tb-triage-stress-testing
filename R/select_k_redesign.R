## ---------------------------------------------------------------------------
## Panel-size selection, redesigned.
##
## The current rule -- smallest k whose worst-case degraded sensitivity clears
## TPP_SENS by one SE -- fails for a reason that is structural, not numerical:
##
##   * the SE it uses is Monte Carlo (spread across repeats of the SAME 75
##     subjects), not sampling uncertainty. Repeats add no subjects, so this
##     understates the real interval by roughly an order of magnitude;
##   * first-crossing is a discontinuous functional of a noisy curve, so its
##     variance is large however well the curve is estimated;
##   * min() over four stresses is downward-biased and its arg-min switches;
##   * k is chosen on the same outer folds whose performance is then reported.
##
## This file replaces the rule with one that is a smooth functional of the data,
## carries subject-level uncertainty, and reports its own stability.
##
## Needs, from one existing Section 05 run:
##   oof        n x |K_GRID| matrix of clean OOF predicted probabilities
##   oof_degr   named list, key "stress|severity|k|rep" -> length-n predictions
##   y          factor, levels c("LTBI","ATB")
## Bootstrap resamples the STORED predictions, so nothing is refitted.
## ---------------------------------------------------------------------------

B_BOOT   <- 2000
PI_TARGET <- 0.80        # required P(panel meets the WHO target)


## === 1. Honest uncertainty: resample subjects, not fold assignments =========

boot_indices <- function(y, B = B_BOOT) {
  ## stratified: preserve the ATB/LTBI ratio, or sensitivity at fixed
  ## specificity becomes undefined in resamples that lose a class
  i_atb <- which(y == "ATB"); i_ltbi <- which(y == "LTBI")
  lapply(seq_len(B), function(b)
    c(sample(i_atb, length(i_atb), TRUE), sample(i_ltbi, length(i_ltbi), TRUE)))
}

## sensitivity at fixed specificity, on a resample of subjects
sens_boot <- function(pred, y, idx) {
  ok <- !is.na(pred[idx])
  if (sum(y[idx][ok] == "ATB") < 5 || sum(y[idx][ok] == "LTBI") < 5) return(NA_real_)
  sens_at_spec(y[idx][ok], pred[idx][ok])
}


## === 2. The worst case, per bootstrap replicate =============================
## Stress draws are averaged WITHIN a replicate (they are nuisance), then the
## min is taken across stresses. Doing it in this order keeps the min operating
## on stable quantities, which limits the downward bias.

worstcase_boot <- function(oof_degr, y, k, boots, op = OP_POINT) {
  keys <- names(oof_degr)
  parts <- do.call(rbind, strsplit(keys, "|", fixed = TRUE))
  colnames(parts) <- c("stress", "severity", "k", "rep")
  sel <- parts[, "k"] == as.character(k) &
         parts[, "stress"] %in% names(op) &
         mapply(function(s, v) abs(op[[s]] - as.numeric(v)) < 1e-9,
                parts[, "stress"], parts[, "severity"])
  keys <- keys[sel]; st <- parts[sel, "stress"]
  if (!length(keys)) stop("no operating-point keys at k = ", k,
                          " (run patch_op_grid.R first)")

  vapply(boots, function(idx) {
    per_stress <- tapply(keys, st, function(kk)
      mean(vapply(kk, function(key) sens_boot(oof_degr[[key]], y, idx), numeric(1)),
           na.rm = TRUE))
    min(per_stress, na.rm = TRUE)
  }, numeric(1))
}


## === 3. pi(k): probability the panel meets the target ========================
## A bounded, smooth functional. Thresholding this is stable in a way that
## thresholding a jagged mean curve never is. Isotonic regression imposes the
## one structural assumption worth making -- more genes cannot make a panel
## less likely to survive dropout -- and borrows strength across k.

pi_curve <- function(oof_degr, y, k_grid = K_GRID, boots, tpp = TPP_SENS) {
  raw <- vapply(k_grid, function(k) {
    w <- worstcase_boot(oof_degr, y, k, boots)
    c(pi = mean(w >= tpp, na.rm = TRUE),
      med = median(w, na.rm = TRUE),
      lo = unname(quantile(w, 0.025, na.rm = TRUE)),
      hi = unname(quantile(w, 0.975, na.rm = TRUE)))
  }, numeric(4))
  d <- data.frame(k = k_grid, t(raw))
  d$pi_iso <- isoreg(d$k, d$pi)$yf        # monotone in k
  d
}

select_k <- function(d, target = PI_TARGET) {
  ok <- which(d$pi_iso >= target)
  if (!length(ok)) return(NA_integer_)
  d$k[min(ok)]
}


## === 4. Bag the rule, and report its distribution ===========================
## One selection is a draw. The distribution over resamples IS the claim of
## seed-independence, and it is the number that belongs in the paper.

bag_selection <- function(oof_degr, y, k_grid = K_GRID,
                          B_outer = 200, B_inner = 400, target = PI_TARGET) {
  ks <- vapply(seq_len(B_outer), function(b) {
    boots <- boot_indices(y, B_inner)
    select_k(pi_curve(oof_degr, y, k_grid, boots), target)
  }, numeric(1))
  tab <- table(ks, useNA = "ifany")
  cat("\n--- bagged selection over", B_outer, "resamples ---\n")
  print(round(prop.table(tab), 3))
  cat(sprintf("mode %s | median %s | central 80%% [%s, %s]\n",
              names(tab)[which.max(tab)], median(ks, na.rm = TRUE),
              quantile(ks, .1, na.rm = TRUE), quantile(ks, .9, na.rm = TRUE)))
  invisible(ks)
}


## === 5. Can this dataset resolve k at all? ==================================
## Run this BEFORE tuning anything. Paired bootstrap of the difference between
## two sizes: the pairing matters, because the same subjects are scored by both
## panels and their errors are strongly correlated.

resolvable <- function(oof_degr, y, k1, k2, boots) {
  w1 <- worstcase_boot(oof_degr, y, k1, boots)
  w2 <- worstcase_boot(oof_degr, y, k2, boots)
  d  <- w1 - w2
  ci <- quantile(d, c(0.025, 0.975), na.rm = TRUE)
  cat(sprintf("k=%d vs k=%d: diff %+.3f  95%% CI [%+.3f, %+.3f]  %s\n",
              k1, k2, mean(d, na.rm = TRUE), ci[1], ci[2],
              if (ci[1] * ci[2] > 0) "distinguishable" else "NOT distinguishable"))
  invisible(d)
}

## How many subjects would it take? CI width shrinks as 1/sqrt(n).
n_needed <- function(d, n_now, delta) {
  w <- diff(unname(quantile(d, c(0.025, 0.975), na.rm = TRUE)))
  ceiling(n_now * (w / delta)^2)
}


## === 6. A mechanistic cross-check that needs no data ========================
## PC1 = 96% says one module carries the signal, so panels of different sizes
## carry near-identical information and the empirical curve SHOULD be flat.
## What k actually buys is redundancy against well failure -- and that is a
## binomial question with a closed form, no seed involved.
##
## If the classifier needs at least m functioning genes, and each well fails
## independently with probability p:

redundancy_k <- function(p = OP_POINT$dropout, m = 3, conf = 0.95, k_max = 15) {
  d <- data.frame(k = m:k_max)
  d$p_survive <- pbinom(m - 1, d$k, 1 - p, lower.tail = FALSE)
  cat(sprintf("\ndropout p = %.2f, need >= %d genes, want %.0f%% confidence\n",
              p, m, 100 * conf))
  print(d, row.names = FALSE)
  k <- d$k[d$p_survive >= conf]
  cat(sprintf("smallest k meeting that: %s\n",
              if (length(k)) k[1] else "none in range"))
  invisible(d)
}
## Two independent estimates of k that agree is a far stronger result than one
## empirical crossing. If they disagree, the disagreement is itself the finding:
## the panel is not failing for the reason the redundancy model assumes.


## === 7. Run ==================================================================

boots <- boot_indices(y)
d <- pi_curve(oof_degr, y, K_GRID, boots)
print(d, row.names = FALSE)

cat("\n--- is k resolvable with n =", length(y), "? ---\n")
for (pair in list(c(3, 5), c(5, 7), c(5, 10), c(7, 15)))
  resolvable(oof_degr, y, pair[1], pair[2], boots)

cat(sprintf("\nselected k (pi >= %.2f, isotonic): %s\n", PI_TARGET, select_k(d)))
bag_selection(oof_degr, y)
redundancy_k()


## === 8. What each outcome means =============================================
##
## Bagged k concentrated (mode > 70%, central 80% spanning <= 2 sizes):
##     the rule works. Report k with its selection distribution. The methods
##     contribution is a selection rule with MEASURED stability, which is more
##     than most biomarker papers offer.
##
## Bagged k spread, and section 5 says adjacent sizes are not distinguishable:
##     k is not identifiable at n = 75. Do not tune until it looks stable --
##     that is fitting the rule to one dataset. Report instead:
##       (a) the admissible set, every k whose lower bound clears the target;
##       (b) n_needed(), the sample size required to separate adjacent sizes;
##       (c) the redundancy model as the principled way to choose within the
##           admissible set, since the data cannot choose for you.
##
##     That is a stronger methodological paper than a lucky point estimate. A
##     selection rule that reports when it CANNOT decide is a contribution;
##     one that always returns a number regardless is the problem you have now.
##
## Whatever the outcome, selection must move inside the fold before performance
## is reported: choose k by inner CV on training data, evaluate the chosen k on
## the outer fold. Then the per-fold spread of k is an output, and the reported
## number is unbiased for the whole procedure rather than for a k that was
## picked by looking at it.
