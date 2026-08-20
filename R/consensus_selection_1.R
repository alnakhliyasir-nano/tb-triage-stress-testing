## ---------------------------------------------------------------------------
## Seed-independent selection.
##
## The seed perturbs the procedure the way noise and dropout perturb the data.
## The project's own argument therefore applies one level up: do not select from
## one draw, select from the distribution over draws. k and the panel then
## become functions of the data, and seed-independence becomes something you
## measured rather than something you asserted.
##
## Needs run_nested(seed) returning a list:
##   $wc    data.frame(k, worst, se)          worst-case sens per panel size
##   $freq  named numeric, gene -> selection frequency across folds
##   $panel character, the genes chosen at that run's k
## ---------------------------------------------------------------------------

SEEDS <- 1:20

## run_nested(seed) does not exist until you build it. It is lifted from your
## own Section 05 by make_run_nested.R -- source that first:
##
##   source("make_run_nested.R")
##   run_nested <- build_run_nested("tb_pipeline_v3_2.R")
##
## Sanity-check one seed before launching the sweep; see the foot of that file.

if (!exists("run_nested"))
  stop("run_nested() not found. source(\"make_run_nested.R\") and call\n",
       "  run_nested <- build_run_nested(\"tb_pipeline_v3_2.R\")\n",
       "before running this script.")


## === 1. Run the seeds ========================================================
## In parallel, RNGkind must be L'Ecuyer-CMRG or the workers share a stream and
## the "independent seeds" are not independent.

run_seeds <- function(seeds = SEEDS, cores = 1) {
  if (cores > 1) {
    RNGkind("L'Ecuyer-CMRG")
    parallel::mclapply(seeds, run_nested, mc.cores = cores, mc.set.seed = TRUE)
  } else {
    lapply(seeds, run_nested)
  }
}


## === 2. How many seeds is enough? ============================================
## Running SE of the pooled worst-case as seeds accumulate. When it flattens
## well below the distance from the curve to TPP_SENS, you have enough. If it
## never gets there, the curve cannot resolve k and section 4 is the answer.

seeds_needed <- function(runs, k_probe = 5) {
  v <- vapply(runs, function(r) r$wc$worst[r$wc$k == k_probe], numeric(1))
  out <- data.frame(n_seeds = seq_along(v),
                    mean = cumsum(v) / seq_along(v),
                    se = vapply(seq_along(v), function(i)
                          if (i < 2) NA_real_ else sd(v[1:i]) / sqrt(i), numeric(1)))
  cat(sprintf("\nbetween-seed sd of worst-case at k = %d: %.4f\n", k_probe, sd(v)))
  cat(sprintf("distance from mean to TPP: %.4f  -> ratio %.2f\n",
              mean(v) - TPP_SENS, (mean(v) - TPP_SENS) / sd(v)))
  cat("ratio below ~2 means the threshold sits inside the noise; k is not\n",
      "identifiable by a crossing rule no matter how many seeds you run.\n")
  out
}


## === 3. Pool, then select ====================================================
## Selection happens ONCE, on the pooled curve. The between-seed sd is carried
## into the error bar, so the rule is judged against the variability it must
## survive rather than against one draw's optimistic SE.

pool_curve <- function(runs) {
  all <- do.call(rbind, lapply(seq_along(runs), function(i)
    transform(runs[[i]]$wc, seed_i = i)))
  ag <- aggregate(worst ~ k, all, function(v)
          c(m = mean(v), sd = sd(v), n = length(v)))
  data.frame(k = ag$k, worst = ag$worst[, "m"],
             sd_seed = ag$worst[, "sd"],
             se = ag$worst[, "sd"] / sqrt(ag$worst[, "n"]))
}

## A first-crossing rule is fragile on a flat curve: one point dipping below
## moves k by several genes. Persistence removes that -- the smallest k from
## which the curve STAYS above the target.
select_k_persistent <- function(pooled, tpp = TPP_SENS, margin = TRUE) {
  lower <- if (margin) pooled$worst - pooled$se else pooled$worst
  ok <- lower >= tpp
  persist <- vapply(seq_along(ok), function(i) all(ok[i:length(ok)]), logical(1))
  if (!any(persist)) return(NA_integer_)
  pooled$k[which(persist)[1]]
}

## What the flat curve actually supports: the SET of sizes that clear.
k_admissible <- function(pooled, tpp = TPP_SENS) {
  pooled$k[pooled$worst - pooled$se >= tpp]
}


## === 4. Consensus panel ======================================================
## Pool gene selection frequency across every seed and every fold, then take the
## top k under the correlation cap. A gene appearing in 8% of folds cannot enter
## a panel this way -- which is the point.

consensus_panel <- function(runs, k, cormat, cap = COR_CAP) {
  genes <- unique(unlist(lapply(runs, function(r) names(r$freq))))
  f <- vapply(genes, function(g)
        mean(vapply(runs, function(r)
          if (is.null(r$freq[[g]])) 0 else r$freq[[g]], numeric(1))), numeric(1))
  f <- sort(f, decreasing = TRUE)

  keep <- character(0)
  for (g in names(f)) {
    if (length(keep) >= k) break
    if (length(keep) && any(abs(cormat[g, keep]) > cap)) next
    keep <- c(keep, g)
  }
  list(panel = keep,
       freq = f[keep],
       dropped_for_correlation =
         setdiff(names(f)[seq_len(min(3 * k, length(f)))], keep)[seq_len(k)])
}

## Do independent seeds agree on the panel? Mean pairwise Jaccard is the number
## to put on the poster: 1.0 is fully seed-independent, 0.4 is a coin toss.
panel_agreement <- function(runs) {
  p <- lapply(runs, function(r) r$panel)
  j <- outer(seq_along(p), seq_along(p), Vectorize(function(a, b)
        length(intersect(p[[a]], p[[b]])) / length(union(p[[a]], p[[b]]))))
  cat(sprintf("\nmean pairwise Jaccard between seeds: %.2f\n",
              mean(j[upper.tri(j)])))
  cat("genes present in every seed's panel: ",
      paste(Reduce(intersect, p), collapse = ", "), "\n")
  invisible(j)
}


## === 5. Report ===============================================================

runs   <- run_seeds()          # add cores = 4 if you have them
pooled <- pool_curve(runs)
ks     <- vapply(runs, function(r) length(r$panel), integer(1))

print(pooled, row.names = FALSE)
print(seeds_needed(runs), row.names = FALSE)

cat(sprintf("\nk per seed        : %s\n", paste(sort(ks), collapse = " ")))
cat(sprintf("k, persistent rule: %s\n", select_k_persistent(pooled)))
cat(sprintf("k admissible      : %s\n",
            paste(k_admissible(pooled), collapse = ", ")))
panel_agreement(runs)

write.csv(pooled, out("05_pooled_across_seeds.csv"), row.names = FALSE)


## === 6. What each outcome means ==============================================
##
## Jaccard high (>0.8) and k admissible a tight run:
##     the method IS seed-independent and the three trials were the seeding
##     defects. Report the pooled curve and say so explicitly -- a demonstrated
##     invariance is a result, and most papers never show one.
##
## Jaccard low and k admissible wide:
##     the honest claim is weaker than "k = 5". It is "any panel of 5 or more
##     clears the target within error, and the interferon module is recovered
##     every time even though its individual members are interchangeable".
##     That is still a real finding, and it is consistent with PC1 = 96%: if one
##     module carries the signal, WHICH of its correlated members you pick is
##     close to arbitrary, and a stable panel was never available. Say that,
##     rather than presenting one draw as though it were determined.
##
## Either way this belongs on the poster, because a reviewer who re-runs the
## repository and gets a different panel will otherwise assume the worst.
##
## Note on order: the sealed cohorts are already open. Any k or panel chosen now
## is chosen with knowledge of the validation result. Report the pre-declared
## Core-5 as the frozen result, and the consensus panel as a post-hoc stability
## analysis -- clearly labelled, and validated only if you are willing to say
## plainly that the validation came after.
