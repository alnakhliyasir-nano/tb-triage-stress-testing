## ===========================================================================
##  tb_stability.R  --  one script, replaces all the loose ones I sent
##
##  It does three things, in order:
##    STEP 1  patches tb_pipeline_v3_2.R -> tb_pipeline_v3_3.R (4 source fixes)
##    STEP 2  runs the patched Section 05 across several seeds, with caching
##    STEP 3  answers the two questions: is k stable, and can n = 75 resolve it
##
##  Run it from the directory holding tb_pipeline_v3_2.R and pipeline_v3_outputs/.
##
##      source("tb_stability.R")
##
##  It stops with instructions if a prerequisite is missing. Re-running is safe:
##  every stage caches, so an interrupted sweep resumes where it stopped.
##
##  --- DO I RERUN EVERYTHING FROM THE START? ---------------------------------
##  No. Sections 02-03 (download, QC, integration) are untouched by these fixes
##  and their checkpoints are reused. Only Section 05 re-runs.
##  Sections 06-10 must NOT be re-run yet -- see the note at STEP 3.
## ===========================================================================

PIPELINE_IN  <- "tb_pipeline_v3_2.R"
PIPELINE_OUT <- "tb_pipeline_v3_3.R"
SEEDS        <- 1:8          # raise to 20 once you know the per-seed runtime
CACHE        <- "stability_cache"
PI_TARGET    <- 0.80         # required P(panel meets the WHO target)
B_BOOT       <- 2000

dir.create(CACHE, showWarnings = FALSE)


## ===========================================================================
##  STEP 1  --  four source fixes
## ===========================================================================
## 1a  OP_POINT$dropout = 0.15 is not in STRESS_GRID$dropout, so degr_sep has
##     no dropout row at the operating point and dropout silently drops out of
##     the worst-case minimum. This is the one that changes results.
## 1b  Exact == on doubles for the same lookup: fragile even once 1a is fixed.
## 1c  set.seed() inside the UMAP plotting helper resets the GLOBAL stream
##     mid-run, and only when the optional `umap` package is installed. Two
##     machines with different packages installed diverge from that line on.
## 1d  Per-realisation degradation metrics (`dd`) are averaged into `dm` and
##     discarded. Keeping them makes the DEG_REPS question arithmetic instead
##     of a 50x re-run.

patch_pipeline <- function(inp = PIPELINE_IN, outp = PIPELINE_OUT) {
  if (!file.exists(inp)) stop("cannot find ", inp, " in ", getwd())
  ## the pipeline is CRLF throughout; normalise so multi-line patterns match
  txt <- paste(sub("\r$", "", readLines(inp, warn = FALSE)), collapse = "\n")
  applied <- character(0)

  sub1 <- function(pattern, replacement, label, fixed = TRUE) {
    n <- length(gregexpr(pattern, txt, fixed = fixed)[[1]])
    if (n < 1 || (n == 1 && gregexpr(pattern, txt, fixed = fixed)[[1]][1] == -1)) {
      message("  [skip] ", label, " -- pattern not found (already patched?)")
      return(invisible(NULL))
    }
    if (n > 1) stop("pattern for '", label, "' matches ", n, " times; aborting")
    txt <<- sub(pattern, replacement, txt, fixed = fixed)
    applied <<- c(applied, label)
  }

  ## 1a -- put the declared operating point into the grid it is looked up in.
  ## Note the direction: we add 0.15 rather than moving OP_POINT down to 0.10.
  ## Lowering the operating point would weaken a stress that was declared
  ## before the cohorts were unsealed, which is not a defensible edit to make
  ## now. Cost is one extra severity on one stress, ~8% more degradation work.
  sub1("dropout  = c(0, .05, .10, .20, .30),       # fraction lost",
       "dropout  = c(0, .05, .10, .15, .20, .30),  # fraction lost; .15 is OP_POINT",
       "1a grid contains the operating point")

  ## 1b -- tolerant lookup
  sub1("      degr_sep[degr_sep$stress == st & degr_sep$severity == OP_POINT[[st]], ]))",
       "      degr_sep[degr_sep$stress == st &\n               abs(degr_sep$severity - OP_POINT[[st]]) < 1e-9, ]))",
       "1b tolerant severity match")

  ## 1c -- stop plotting from moving the modelling RNG
  sub1("    set.seed(seed)\n    um <- umap::umap(",
       paste0("    ## seed the embedding WITHOUT disturbing the modelling stream\n",
              "    if (exists(\".Random.seed\", .GlobalEnv)) {\n",
              "      .keep_seed <- get(\".Random.seed\", .GlobalEnv)\n",
              "      on.exit(assign(\".Random.seed\", .keep_seed, envir = .GlobalEnv), add = TRUE)\n",
              "    }\n",
              "    set.seed(seed)\n",
              "    um <- umap::umap("),
       "1c UMAP no longer resets the global RNG")

  ## 1d -- keep the per-realisation rows
  sub1("  curve_rows <- list(); degr_rows <- list()",
       "  curve_rows <- list(); degr_rows <- list(); draw_rows <- list()",
       "1d draw_rows accumulator")
  sub1(paste0("        dm <- aggregate(cbind(auc, sens) ~ stress + severity + k, dd, mean)\n",
              "        dm$repeat_i <- rep_i\n",
              "        degr_rows[[length(degr_rows)+1]] <- dm"),
       paste0("        dm <- aggregate(cbind(auc, sens) ~ stress + severity + k, dd, mean)\n",
              "        dm$repeat_i <- rep_i\n",
              "        degr_rows[[length(degr_rows)+1]] <- dm\n",
              "        dd$repeat_i <- rep_i\n",
              "        draw_rows[[length(draw_rows)+1]] <- dd"),
       "1d keep per-realisation metrics")

  writeLines(strsplit(txt, "\n", fixed = TRUE)[[1]], outp)
  message("wrote ", outp, " with ", length(applied), " fix(es):")
  for (a in applied) message("  + ", a)

  ## the guard that makes 1a impossible to reintroduce
  message("\nverifying every operating point is now a grid point...")
  invisible(outp)
}

check_op_grid <- function(op = OP_POINT, grid = STRESS_GRID, tol = 1e-9) {
  bad <- unlist(lapply(names(op), function(st) {
    if (is.null(grid[[st]])) return(sprintf("  %-9s no grid", st))
    if (!any(abs(grid[[st]] - op[[st]]) < tol))
      sprintf("  %-9s OP %.4g absent from grid (%s)", st, op[[st]],
              paste(grid[[st]], collapse = ", "))
  }))
  if (length(bad))
    stop("operating point missing from severity grid:\n", paste(bad, collapse = "\n"),
         "\nThat stress leaves the worst-case minimum without warning.", call. = FALSE)
  message("  ok: all ", length(op), " operating points are grid points")
  invisible(TRUE)
}


## ===========================================================================
##  STEP 2  --  run the patched Section 05 once per seed
## ===========================================================================
## The nested block is lifted verbatim out of the patched file and wrapped in a
## function of the seed. Nothing inside it is rewritten, so the modelling stays
## exactly what you have been running.

build_run_nested <- function(path = PIPELINE_OUT) {
  txt   <- sub("\r$", "", readLines(path, warn = FALSE))
  start <- grep('^if \\(RUN\\[\\["nested"\\]\\]\\)', txt)
  if (length(start) != 1L) stop("no unique `if (RUN[[\"nested\"]])` in ", path)

  depth <- 0L; end <- NA_integer_
  for (i in seq(start, length(txt))) {
    instr <- ""; esc <- FALSE
    for (c in strsplit(txt[i], "")[[1]]) {
      if (nzchar(instr)) {
        if (esc) esc <- FALSE else if (c == "\\") esc <- TRUE else if (c == instr) instr <- ""
      } else if (c %in% c('"', "'")) instr <- c
      else if (c == "#") break
      else if (c == "{") depth <- depth + 1L
      else if (c == "}") { depth <- depth - 1L; if (depth == 0L) { end <- i; break } }
    }
    if (!is.na(end)) break
  }
  if (is.na(end)) stop("unbalanced braces after line ", start)
  message("lifted Section 05: lines ", start, "-", end)
  body_txt <- paste(txt[(start + 1L):(end - 1L)], collapse = "\n")

  function(seed) {
    set.seed(seed)
    g <- globalenv(); stash <- list()
    swap <- function(nm, val) {
      if (exists(nm, envir = g, inherits = FALSE)) {
        stash[[nm]] <<- get(nm, envir = g); assign(nm, val, envir = g)
      }
    }
    on.exit(for (nm in names(stash)) assign(nm, stash[[nm]], envir = g), add = TRUE)

    tag <- sprintf("seed%03d", seed)
    dir.create(file.path(ROOT, tag), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(FIG_ROOT, tag), recursive = TRUE, showWarnings = FALSE)
    swap("save_fig", function(...) invisible(NULL))     # figures are the slow, disposable part
    swap("out", function(...) file.path(ROOT, tag, ...))
    swap("fig", function(...) file.path(FIG_ROOT, tag, ...))

    env <- new.env(parent = globalenv())
    eval(parse(text = body_txt), envir = env)
    gg <- function(n, d = NULL) if (exists(n, envir = env)) get(n, envir = env) else d

    wc <- gg("wc_out")
    if (is.null(wc)) stop("no wc_out for seed ", seed, " -- is NESTED_DEGRADE TRUE?")
    fr <- gg("freq_ref")

    list(seed  = seed,
         wc    = data.frame(k = wc$k, worst = wc$worst_case_sens, se = wc$worst_case_se),
         k     = gg("K_STAR", NA_integer_),
         panel = gg("CORE", character(0)),
         freq  = if (is.null(fr)) numeric(0) else setNames(as.numeric(fr), names(fr)),
         oof_degr = gg("oof_degr"),
         draws = gg("draws"),
         y     = gg("y"))
  }
}

run_seeds <- function(seeds = SEEDS, runner) {
  lapply(seeds, function(s) {
    f <- file.path(CACHE, sprintf("seed%03d.rds", s))
    if (file.exists(f)) { message("seed ", s, ": cached"); return(readRDS(f)) }
    message("seed ", s, ": running...")
    t0 <- Sys.time()
    r <- runner(s)
    message("  done in ", format(round(Sys.time() - t0)))
    saveRDS(r, f); r
  })
}


## ===========================================================================
##  STEP 3  --  the two questions
## ===========================================================================

## --- Q1: is k stable across seeds? -----------------------------------------
report_seed_stability <- function(runs) {
  ks <- vapply(runs, function(r) as.integer(r$k), integer(1))
  cat("\n============ Q1  IS k STABLE ACROSS SEEDS ============\n")
  cat("k per seed:", paste(ks, collapse = " "), "\n")
  print(table(k = ks))

  p <- lapply(runs, function(r) r$panel)
  if (length(p) > 1 && all(lengths(p) > 0)) {
    j <- outer(seq_along(p), seq_along(p), Vectorize(function(a, b)
      length(intersect(p[[a]], p[[b]])) / length(union(p[[a]], p[[b]]))))
    cat(sprintf("mean pairwise Jaccard between panels: %.2f\n", mean(j[upper.tri(j)])))
    cat("genes in EVERY seed's panel:", paste(Reduce(intersect, p), collapse = ", "), "\n")
  }
  w5 <- vapply(runs, function(r) r$wc$worst[r$wc$k == 5], numeric(1))
  cat(sprintf("worst-case at k=5: mean %.3f, between-seed sd %.4f\n", mean(w5), sd(w5)))
  cat(sprintf("distance to TPP %.3f -> ratio %.2f  (below ~2 = threshold sits in the noise)\n",
              mean(w5) - TPP_SENS, (mean(w5) - TPP_SENS) / sd(w5)))
  invisible(ks)
}

## --- Q2: can n = 75 resolve k at all? --------------------------------------
## Bootstrap SUBJECTS, not fold assignments. Repeats re-partition the same 75
## people and add no information; the reported se is Monte Carlo, not sampling
## uncertainty. This resamples stored predictions, so nothing is refitted.

boot_indices <- function(y, B = B_BOOT) {
  ia <- which(y == "ATB"); il <- which(y == "LTBI")
  lapply(seq_len(B), function(b)
    c(sample(ia, length(ia), TRUE), sample(il, length(il), TRUE)))
}

worstcase_boot <- function(oof_degr, y, k, boots, op = OP_POINT) {
  keys <- names(oof_degr)
  sp   <- strsplit(keys, "|", fixed = TRUE)
  if (any(lengths(sp) != 4L))
    stop("unexpected oof_degr key format: ", keys[which(lengths(sp) != 4L)[1]])
  parts <- do.call(rbind, sp)                       # stress | severity | k | rep

  ## Mask the stresses OP_POINT knows about BEFORE looking up severities.
  ## oof_degr also carries "combined", which has no operating point; looking it
  ## up returns NULL, and a zero-length element makes mapply return a list.
  in_op <- parts[, 1] %in% names(op)
  at_op <- logical(nrow(parts))
  if (any(in_op))
    at_op[in_op] <- abs(unlist(op[parts[in_op, 1]], use.names = FALSE) -
                        as.numeric(parts[in_op, 2])) < 1e-9

  sel <- in_op & at_op & parts[, 3] == as.character(k)
  if (!any(sel))
    stop("no operating-point keys at k = ", k,
         "\n  stresses present: ", paste(unique(parts[, 1]), collapse = ", "),
         "\n  stresses wanted : ", paste(names(op), collapse = ", "),
         "\n  if dropout is missing, patch 1a has not been applied")

  keys <- keys[sel]; st <- parts[sel, 1]
  vapply(boots, function(idx) {
    per <- tapply(keys, st, function(kk) mean(vapply(kk, function(key) {
      v <- oof_degr[[key]]; ok <- !is.na(v[idx])
      if (sum(y[idx][ok] == "ATB") < 5 || sum(y[idx][ok] == "LTBI") < 5) return(NA_real_)
      sens_at_spec(y[idx][ok], v[idx][ok])
    }, numeric(1)), na.rm = TRUE))
    if (all(is.na(per))) NA_real_ else min(per, na.rm = TRUE)
  }, numeric(1))
}

## quick look at what the run actually stored, before trusting any of the above
inspect_keys <- function(run, op = OP_POINT) {
  parts <- do.call(rbind, strsplit(names(run$oof_degr), "|", fixed = TRUE))
  cat("\n--- oof_degr contents ---\n")
  cat("keys:", length(run$oof_degr), " panel sizes:",
      paste(sort(unique(as.integer(parts[, 3]))), collapse = ","), "\n")
  for (s in unique(parts[, 1])) {
    sev <- sort(unique(as.numeric(parts[parts[, 1] == s, 2])))
    flag <- if (!s %in% names(op)) "  [no operating point - ignored]"
            else if (!any(abs(sev - op[[s]]) < 1e-9)) "  *** OP MISSING FROM GRID ***"
            else "  op ok"
    cat(sprintf("  %-9s severities: %-28s%s\n", s,
                paste(sev, collapse = ", "), flag))
  }
  invisible(parts)
}

report_resolvability <- function(run, pairs = list(c(3,5), c(5,7), c(5,10), c(7,15))) {
  y <- run$y; boots <- boot_indices(y)
  cat("\n============ Q2  CAN n =", length(y), "RESOLVE k ============\n")
  cat("(bootstrap over subjects; paired, since both panels score the same people)\n")
  for (pr in pairs) {
    d  <- worstcase_boot(run$oof_degr, y, pr[1], boots) -
          worstcase_boot(run$oof_degr, y, pr[2], boots)
    ci <- quantile(d, c(.025, .975), na.rm = TRUE)
    verdict <- if (ci[1] * ci[2] > 0) "distinguishable" else "NOT distinguishable"
    need <- ceiling(length(y) * (diff(unname(ci)) / 0.02)^2)
    cat(sprintf("k=%2d vs k=%2d: %+.3f  95%% CI [%+.3f, %+.3f]  %s  (n~%d to resolve 0.02)\n",
                pr[1], pr[2], mean(d, na.rm = TRUE), ci[1], ci[2], verdict, need))
  }
}

## --- the replacement rule ---------------------------------------------------
## pi(k) = P(panel meets the target), bounded and smooth, made monotone in k by
## isotonic regression. Thresholding this is stable where thresholding a jagged
## mean curve is not, and it states something a clinician can act on.

pi_curve <- function(run, k_grid = K_GRID, boots = NULL) {
  y <- run$y; if (is.null(boots)) boots <- boot_indices(y)
  m <- vapply(k_grid, function(k) {
    w <- worstcase_boot(run$oof_degr, y, k, boots)
    c(pi = mean(w >= TPP_SENS, na.rm = TRUE), med = median(w, na.rm = TRUE),
      lo = unname(quantile(w, .025, na.rm = TRUE)),
      hi = unname(quantile(w, .975, na.rm = TRUE)))
  }, numeric(4))
  d <- data.frame(k = k_grid, t(m))
  d$pi_iso <- isoreg(d$k, d$pi)$yf
  d
}

select_k <- function(d, target = PI_TARGET) {
  ok <- which(d$pi_iso >= target)
  if (!length(ok)) NA_integer_ else d$k[min(ok)]
}

## --- a second, seed-free estimate -------------------------------------------
## PC1 = 96% says one module carries the signal, so panels of different sizes
## carry near-identical information and a flat curve is the CORRECT answer, not
## noise. What k buys is redundancy against well failure -- a binomial question
## with a closed form and no seed in it.

redundancy_k <- function(p = OP_POINT$dropout, m = 3, conf = 0.95, k_max = 15) {
  d <- data.frame(k = m:k_max)
  d$p_survive <- pbinom(m - 1, d$k, 1 - p, lower.tail = FALSE)
  cat(sprintf("\n--- redundancy model: dropout %.2f, need >= %d genes ---\n", p, m))
  print(d, row.names = FALSE)
  k <- d$k[d$p_survive >= conf]
  cat(sprintf("smallest k with %.0f%% survival: %s\n", 100 * conf,
              if (length(k)) k[1] else "none in range"))
  invisible(d)
}


## ===========================================================================
##  MAIN
## ===========================================================================

main <- function() {
  cat("\n########## STEP 1: patch ##########\n")
  patch_pipeline()

  if (!exists("RUN")) {
    cat("\nNow open a FRESH R session and run:\n\n")
    cat('  RUN_ALL_FALSE <- TRUE\n')
    cat('  source("', PIPELINE_OUT, '")   # with every RUN flag FALSE\n', sep = "")
    cat('  source("tb_stability.R")\n')
    cat('  main()\n\n')
    cat("You need the pipeline's config and helpers in the session, NOT another\n")
    cat("full run. Sections 02-03 are unaffected by these fixes, so their\n")
    cat("checkpoints are reused; the nested block loads s03 itself.\n")
    return(invisible(NULL))
  }
  check_op_grid()

  cat("\n########## STEP 2: run seeds ##########\n")
  runner <- build_run_nested()
  cat("Timing one seed first. Multiply by", length(SEEDS), "for the sweep.\n")
  runs <- run_seeds(SEEDS, runner)

  cat("\n########## STEP 3: answers ##########\n")
  report_seed_stability(runs)
  inspect_keys(runs[[1]])
  report_resolvability(runs[[1]])

  d <- pi_curve(runs[[1]])
  cat("\n--- pi(k) = P(meets WHO target), isotonic ---\n")
  print(round(d, 3), row.names = FALSE)
  cat(sprintf("selected k (pi >= %.2f): %s\n", PI_TARGET, select_k(d)))
  cat("admissible set (lower bound clears target):",
      paste(d$k[d$lo >= TPP_SENS], collapse = ", "), "\n")

  redundancy_k()

  cat("\n############### WHAT TO DO NEXT ###############\n")
  cat("If Q1 shows k concentrated AND Q2 shows adjacent sizes distinguishable:\n")
  cat("  the rule works. Report k with its selection distribution.\n\n")
  cat("If k is spread OR adjacent sizes are not distinguishable:\n")
  cat("  k is not identifiable at this n. Do NOT tune until it looks stable --\n")
  cat("  that is fitting the rule to one dataset. Report the admissible set,\n")
  cat("  the n required, and use the redundancy model to choose within the set.\n\n")
  cat("EITHER WAY, do not re-run Sections 06-10 yet. The sealed cohorts are\n")
  cat("already open, so any panel derived now is post-hoc. Decide first whether\n")
  cat("you are reporting the frozen Core-5 or a new panel, and label it.\n")
  invisible(runs)
}

if (!interactive() || isTRUE(getOption("tb.stability.autorun", FALSE))) main()
