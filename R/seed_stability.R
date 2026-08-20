## ---------------------------------------------------------------------------
## Why the same script gives k = 15, 5, 7 on different runs, and how to find out
## which of the three causes is doing the damage.
##
## Run the fixes in order. Section 3 is the experiment that actually answers it.
## ---------------------------------------------------------------------------


## === 1. Stop plotting from moving the modelling RNG ==========================
## Line 431 calls set.seed(seed) inside the UMAP helper, which resets the GLOBAL
## stream mid-run. Whether it fires depends on whether the optional `umap`
## package is installed, so two machines running identical code diverge from
## that point on. Wrap any helper that seeds internally.

with_preserved_seed <- function(expr) {
  if (exists(".Random.seed", .GlobalEnv)) {
    old <- get(".Random.seed", .GlobalEnv)
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv), add = TRUE)
  }
  force(expr)
}
## then at the call site:  with_preserved_seed(plot_embedding(...))


## === 2. Seed each fold from its own coordinates ==============================
## A single seed at the top makes every result depend on total upstream draw
## count. Seeding per (repeat, fold) makes each fold reproducible on its own,
## so RUN flags, interactive re-runs and skipped figures stop mattering.
##
## Inside the nested loop, as the FIRST statement of each fold:
##
##   set.seed(BASE_SEED + 1000L * repeat_i + fold_i)
##
## and for the stochastic stress draws, one level deeper:
##
##   set.seed(BASE_SEED + 1000L * repeat_i + 10L * fold_i + draw_i)

BASE_SEED <- 42L


## === 3. The experiment: how unstable is k, really? ===========================
## Re-runs the nested section under many seeds and records what k each one
## picks. Wrap your Section 05 in a function of the seed, returning the wc
## table (k, worst, se) -- everything below is agnostic to how you build it.
##
##   run_nested <- function(seed) { set.seed(seed); ...; wc }

seed_stability <- function(run_nested, seeds = 1:20, tpp = TPP_SENS) {
  res <- lapply(seeds, function(s) {
    wc <- run_nested(s)
    pass <- wc$k[wc$worst - wc$se >= tpp]
    data.frame(seed      = s,
               k         = if (length(pass)) min(pass) else NA_integer_,
               fell_back = !length(pass),
               worst_at_5 = wc$worst[wc$k == 5],
               best_worst = max(wc$worst))
  })
  do.call(rbind, res)
}

report_stability <- function(st) {
  k <- st$k[!is.na(st$k)]
  cat(sprintf("\nseeds run          : %d\n", nrow(st)))
  cat(sprintf("no k cleared TPP   : %d  (these fall back to K_MAX)\n",
              sum(st$fell_back)))
  if (length(k)) {
    cat(sprintf("k chosen           : median %d, range %d-%d\n",
                median(k), min(k), max(k)))
    print(table(k))
    cat(sprintf("\nk = 5 selected in %d of %d seeds (%.0f%%)\n",
                sum(k == 5), length(k), 100 * mean(k == 5)))
  }
  cat(sprintf("worst-case sens at k = 5: %.3f (sd %.3f across seeds)\n",
              mean(st$worst_at_5), sd(st$worst_at_5)))
  invisible(st)
}

## st <- seed_stability(run_nested, seeds = 1:20)
## report_stability(st)
## write.csv(st, out("05_seed_stability.csv"), row.names = FALSE)


## === 4. Reading the result ===================================================
##
## If k is 5 in most seeds and the spread is 4-6:
##     the seeding defects in 1 and 2 were the whole story. Fix them, state the
##     seed in the methods, move on.
##
## If k stays spread across 5, 7, 15:
##     the selection rule is the problem, not the RNG. A first-crossing rule on
##     a jagged curve that straddles the threshold cannot be stable. Options,
##     in order of how much they change the story:
##
##     (a) Report the distribution instead of a point. "k = 5 (median across 20
##         seeds; IQR 5-7)" is an honest and defensible headline.
##     (b) Require the curve to STAY above the threshold: smallest k such that
##         every k' >= k clears it. Removes the single-point-crossing fragility.
##     (c) Aggregate more before deciding: more repeats, or more DEG_REPS, until
##         the SE on the worst case is small next to the distance to 0.90.
##
##     Note (b) and (c) are re-selections. The sealed cohorts are already open,
##     so a k chosen now is chosen with knowledge of the validation result.
##     Whichever you take, report k = 5 as the pre-declared choice and the new
##     rule as a post-hoc correction, clearly labelled as such.
##
## Either way this belongs on the poster. A reviewer who re-runs your code and
## gets k = 7 will assume the worst; a poster that already says "k is stable to
## within X across seeds" turns that into evidence of care.


## === 5. Rule out the boring explanation first ================================
## Before any of the above, confirm the three trials really did run identical
## code on identical versions. glmnet and edgeR have both changed selection
## behaviour across releases.

cat("\n--- record this alongside every run ---\n")
print(R.version.string)
for (p in c("glmnet", "edgeR", "limma", "umap"))
  cat(sprintf("%-8s %s\n", p,
      tryCatch(as.character(packageVersion(p)), error = function(e) "not installed")))
cat(sprintf("RNG      %s\n", paste(RNGkind(), collapse = " / ")))
