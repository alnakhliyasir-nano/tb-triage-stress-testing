## ===========================================================================
##  tb_analysis.R
##
##  One script. Reproduces every number in PROJECT_REPORT.md from the cached
##  pipeline outputs, in the order the analysis was actually done, and checks
##  each against the value the report claims.
##
##  WHAT THIS IS NOT
##  ----------------
##  It is not the pipeline. tb_pipeline_v3_2.R (~1900 lines) still does the
##  modelling; this patches it, drives it, and analyses what comes out.
##
##  It does NOT re-run validation. Both sealed cohorts have been scored once,
##  under a committed pre-registration. STAGE 6 reads those results and
##  recomputes comparisons from stored predictions using the saved model. It
##  never refits and never re-scores. Re-running validation until a better
##  number appears is the failure this project exists to document.
##
##  USAGE
##  -----
##      # session 1
##      source("tb_analysis.R"); stage0_patch()
##
##      # session 2, fresh, every RUN flag FALSE
##      source("tb_pipeline_v3_3.R")
##      source("tb_analysis.R")
##      main()                      # or run_stages(2:8) to skip the seed sweep
##
##  STAGES
##  ------
##    0  patch the pipeline source (4 fixes)          writes tb_pipeline_v3_3.R
##    1  seed sweep                                   hours; cached
##    2  Q1  is k stable across seeds?
##    3  Q2  can n = 75 resolve k?                    minutes
##    4  redesigned rule: pi(k) and redundancy
##    5  Stable-7 derivation
##    6  validation results                           READ ONLY
##    7  mechanism: cap arm, effective dimension
##    8  reconcile every number against the report
## ===========================================================================

## --- configuration ----------------------------------------------------------

PIPELINE_IN  <- "tb_pipeline_v3_2.R"
PIPELINE_OUT <- "tb_pipeline_v3_3.R"
CACHE        <- "stability_cache"
SEEDS        <- 1:8
B_BOOT       <- 2000
PI_THRESH    <- 0.80          # selection frequency to enter the panel
PI_TARGET    <- 0.80          # required P(meets WHO target) for the size rule
M_NEEDED     <- 3             # functioning genes the classifier needs
SURVIVAL     <- 0.95
K_COMPARE    <- c(5, 7)
CANDIDATE_P  <- 730           # candidate pool size, for the MB bound

STABLE7 <- c("ENSG00000117228","ENSG00000154451","ENSG00000115415",
             "ENSG00000133106","ENSG00000136514","ENSG00000149131",
             "ENSG00000168062")

dir.create(CACHE, showWarnings = FALSE)

.results <- new.env(parent = emptyenv())     # collects numbers for STAGE 8
note <- function(key, value) assign(key, value, envir = .results)
banner <- function(txt) cat("\n", strrep("=", 74), "\n ", txt, "\n",
                            strrep("=", 74), "\n", sep = "")


## ===========================================================================
##  STAGE 0  --  source fixes
## ===========================================================================
## 0a  OP_POINT$dropout = 0.15 is absent from STRESS_GRID$dropout, so the
##     operating-point lookup returns no dropout rows and the worst case is a
##     minimum over three stresses, not four. Dropout is the binding stress.
##     The fix ADDS 0.15 to the grid rather than lowering OP_POINT to 0.10:
##     weakening a stress declared before unsealing is not a defensible edit.
## 0b  exact == on doubles in that same lookup
## 0c  set.seed() inside the UMAP helper resets the global RNG mid-run, and
##     only when an optional package happens to be installed
## 0d  per-realisation degradation metrics discarded before they can be used

stage0_patch <- function(inp = PIPELINE_IN, outp = PIPELINE_OUT) {
  banner("STAGE 0  patch the pipeline")
  if (!file.exists(inp)) stop("cannot find ", inp, " in ", getwd())
  txt <- paste(sub("\r$", "", readLines(inp, warn = FALSE)), collapse = "\n")
  applied <- character(0)

  sub1 <- function(pat, rep, label) {
    n <- length(gregexpr(pat, txt, fixed = TRUE)[[1]])
    if (gregexpr(pat, txt, fixed = TRUE)[[1]][1] == -1) {
      message("  [skip] ", label, " -- not found (already patched?)"); return(invisible())
    }
    if (n > 1) stop("pattern for '", label, "' matches ", n, " times")
    txt <<- sub(pat, rep, txt, fixed = TRUE); applied <<- c(applied, label)
  }

  sub1("dropout  = c(0, .05, .10, .20, .30),       # fraction lost",
       "dropout  = c(0, .05, .10, .15, .20, .30),  # fraction lost; .15 is OP_POINT",
       "0a operating point is a grid point")

  sub1("      degr_sep[degr_sep$stress == st & degr_sep$severity == OP_POINT[[st]], ]))",
       "      degr_sep[degr_sep$stress == st &\n               abs(degr_sep$severity - OP_POINT[[st]]) < 1e-9, ]))",
       "0b tolerant severity match")

  sub1("    set.seed(seed)\n    um <- umap::umap(",
       paste0("    if (exists(\".Random.seed\", .GlobalEnv)) {\n",
              "      .keep_seed <- get(\".Random.seed\", .GlobalEnv)\n",
              "      on.exit(assign(\".Random.seed\", .keep_seed, envir = .GlobalEnv), add = TRUE)\n",
              "    }\n    set.seed(seed)\n    um <- umap::umap("),
       "0c UMAP no longer moves the modelling RNG")

  sub1("  curve_rows <- list(); degr_rows <- list()",
       "  curve_rows <- list(); degr_rows <- list(); draw_rows <- list()",
       "0d draw_rows accumulator")
  sub1(paste0("        dm <- aggregate(cbind(auc, sens) ~ stress + severity + k, dd, mean)\n",
              "        dm$repeat_i <- rep_i\n",
              "        degr_rows[[length(degr_rows)+1]] <- dm"),
       paste0("        dm <- aggregate(cbind(auc, sens) ~ stress + severity + k, dd, mean)\n",
              "        dm$repeat_i <- rep_i\n",
              "        degr_rows[[length(degr_rows)+1]] <- dm\n",
              "        dd$repeat_i <- rep_i\n",
              "        draw_rows[[length(draw_rows)+1]] <- dd"),
       "0d keep per-realisation metrics")

  writeLines(strsplit(txt, "\n", fixed = TRUE)[[1]], outp)
  cat("wrote", outp, "with", length(applied), "fix(es):\n")
  for (a in applied) cat("  +", a, "\n")
  cat("\nNow open a FRESH session, source", outp, "with every RUN flag FALSE,\n")
  cat("then source this file and call main().\n")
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
  cat("  all", length(op), "operating points are grid points\n")
  invisible(TRUE)
}


## ===========================================================================
##  STAGE 1  --  seed sweep
## ===========================================================================
## Section 05 is lifted verbatim from the patched file and wrapped in a function
## of the seed. Nothing inside it is rewritten, so the modelling is unchanged.

build_run_nested <- function(path = PIPELINE_OUT) {
  txt   <- sub("\r$", "", readLines(path, warn = FALSE))
  start <- grep('^if \\(RUN\\[\\["nested"\\]\\]\\)', txt)
  if (length(start) != 1L) stop("no unique `if (RUN[[\"nested\"]])` in ", path)

  depth <- 0L; end <- NA_integer_
  for (i in seq(start, length(txt))) {
    instr <- ""; esc <- FALSE
    for (ch in strsplit(txt[i], "")[[1]]) {
      if (nzchar(instr)) {
        if (esc) esc <- FALSE else if (ch == "\\") esc <- TRUE else if (ch == instr) instr <- ""
      } else if (ch %in% c('"', "'")) instr <- ch
      else if (ch == "#") break
      else if (ch == "{") depth <- depth + 1L
      else if (ch == "}") { depth <- depth - 1L; if (depth == 0L) { end <- i; break } }
    }
    if (!is.na(end)) break
  }
  if (is.na(end)) stop("unbalanced braces after line ", start)
  cat("  lifted Section 05: lines", start, "-", end, "\n")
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
    swap("save_fig", function(...) invisible(NULL))   # figures are the slow, disposable part
    swap("out", function(...) file.path(ROOT, tag, ...))
    swap("fig", function(...) file.path(FIG_ROOT, tag, ...))

    env <- new.env(parent = globalenv())
    eval(parse(text = body_txt), envir = env)
    gg <- function(n, d = NULL) if (exists(n, envir = env)) get(n, envir = env) else d

    wc <- gg("wc_out")
    if (is.null(wc)) stop("no wc_out for seed ", seed, " -- is NESTED_DEGRADE TRUE?")
    fr <- gg("freq_ref")
    list(seed = seed,
         wc   = data.frame(k = wc$k, worst = wc$worst_case_sens, se = wc$worst_case_se),
         k    = gg("K_STAR", NA_integer_),
         panel = gg("CORE", character(0)),
         freq = if (is.null(fr)) numeric(0) else setNames(as.numeric(fr), names(fr)),
         oof_degr = gg("oof_degr"),
         cormat = gg("CORMAT"),           # kept this time; its absence cost a re-run
         y = gg("y"))
  }
}

stage1_sweep <- function(seeds = SEEDS) {
  banner("STAGE 1  seed sweep")
  runner <- build_run_nested()
  lapply(seeds, function(s) {
    f <- file.path(CACHE, sprintf("seed%03d.rds", s))
    if (file.exists(f)) { cat("  seed", s, "cached\n"); return(readRDS(f)) }
    cat("  seed", s, "running...\n"); t0 <- Sys.time()
    r <- runner(s); cat("    done in", format(round(Sys.time() - t0)), "\n")
    saveRDS(r, f); r
  })
}

load_runs <- function(seeds = SEEDS) {
  f <- file.path(CACHE, sprintf("seed%03d.rds", seeds))
  if (!all(file.exists(f))) stop("missing cached seeds; run stage1_sweep() first")
  lapply(f, readRDS)
}


## ===========================================================================
##  STAGE 2  --  Q1: is k stable across seeds?
## ===========================================================================

stage2_seed_stability <- function(runs) {
  banner("STAGE 2  Q1  is k stable across seeds?")
  ks <- vapply(runs, function(r) as.integer(r$k), integer(1))
  cat("k per seed:", paste(ks, collapse = " "), "\n"); print(table(k = ks))
  note("k_per_seed", ks)

  p <- lapply(runs, function(r) r$panel)
  if (all(lengths(p) > 0)) {
    j <- outer(seq_along(p), seq_along(p), Vectorize(function(a, b)
      length(intersect(p[[a]], p[[b]])) / length(union(p[[a]], p[[b]]))))
    jac <- mean(j[upper.tri(j)])
    cat(sprintf("mean pairwise Jaccard (panels of DIFFERING size): %.2f\n", jac))
    cat("  superseded by STAGE 7, which holds size fixed; this figure is\n")
    cat("  deflated because Jaccard falls when sizes differ.\n")
    note("jaccard_varying_size", jac)
  }

  w5 <- vapply(runs, function(r) r$wc$worst[r$wc$k == 5], numeric(1))
  cat(sprintf("worst-case at k=5: mean %.3f, between-seed sd %.4f\n", mean(w5), sd(w5)))
  cat(sprintf("distance to TPP %.3f -> ratio %.2f", mean(w5) - TPP_SENS,
              (mean(w5) - TPP_SENS) / sd(w5)))
  cat("  (negative = below target; |ratio| < 2 = threshold sits in the noise)\n")
  note("worst_at_5", mean(w5))
  invisible(ks)
}


## ===========================================================================
##  STAGE 3  --  Q2: can n = 75 resolve k?
## ===========================================================================
## Bootstrap SUBJECTS, not fold assignments. Repeats re-partition the same 75
## people and add no information, so the pipeline's se is Monte Carlo, not
## sampling uncertainty. Resamples stored predictions; nothing is refitted.

boot_indices <- function(y, B = B_BOOT) {
  ia <- which(y == "ATB"); il <- which(y == "LTBI")
  lapply(seq_len(B), function(b)
    c(sample(ia, length(ia), TRUE), sample(il, length(il), TRUE)))
}

worstcase_boot <- function(oof_degr, y, k, boots, op = OP_POINT) {
  keys <- names(oof_degr)
  sp <- strsplit(keys, "|", fixed = TRUE)
  if (any(lengths(sp) != 4L)) stop("unexpected key format: ", keys[which(lengths(sp) != 4L)[1]])
  parts <- do.call(rbind, sp)                       # stress | severity | k | rep

  ## mask the stresses OP_POINT knows about BEFORE looking up severities:
  ## oof_degr also carries "combined", which has no operating point, and a
  ## zero-length lookup makes mapply return a list
  in_op <- parts[, 1] %in% names(op)
  at_op <- logical(nrow(parts))
  if (any(in_op))
    at_op[in_op] <- abs(unlist(op[parts[in_op, 1]], use.names = FALSE) -
                        as.numeric(parts[in_op, 2])) < 1e-9
  sel <- in_op & at_op & parts[, 3] == as.character(k)
  if (!any(sel))
    stop("no operating-point keys at k = ", k, "\n  present: ",
         paste(unique(parts[, 1]), collapse = ", "),
         "\n  if dropout is missing, patch 0a was not applied")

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

stage3_identifiability <- function(run, pairs = list(c(3,5), c(5,7), c(5,10), c(7,15))) {
  banner("STAGE 3  Q2  can n = 75 resolve k?")
  y <- run$y; boots <- boot_indices(y)
  cat("bootstrap over subjects, paired (both panels score the same people)\n\n")
  out <- do.call(rbind, lapply(pairs, function(pr) {
    d <- worstcase_boot(run$oof_degr, y, pr[1], boots) -
         worstcase_boot(run$oof_degr, y, pr[2], boots)
    ci <- quantile(d, c(.025, .975), na.rm = TRUE)
    need <- ceiling(length(y) * (diff(unname(ci)) / 0.02)^2)
    cat(sprintf("k=%2d vs k=%2d: %+.3f  95%% CI [%+.3f, %+.3f]  %-19s n~%d\n",
                pr[1], pr[2], mean(d, na.rm = TRUE), ci[1], ci[2],
                if (ci[1]*ci[2] > 0) "distinguishable" else "NOT distinguishable", need))
    data.frame(k1 = pr[1], k2 = pr[2], diff = mean(d, na.rm = TRUE),
               lo = ci[1], hi = ci[2], n_needed = need)
  }))
  note("identifiability", out)
  invisible(out)
}


## ===========================================================================
##  STAGE 4  --  the redesigned rule
## ===========================================================================
## pi(k) = P(panel meets the target). Bounded, smooth in k, monotone by
## isotonic regression. Thresholding this is stable where thresholding a jagged
## mean curve is not. Size, separately, from a binomial redundancy requirement
## that contains no seed at all.

pi_curve <- function(run, k_grid = K_GRID, boots = NULL) {
  y <- run$y; if (is.null(boots)) boots <- boot_indices(y)
  m <- vapply(k_grid, function(k) {
    w <- worstcase_boot(run$oof_degr, y, k, boots)
    c(pi = mean(w >= TPP_SENS, na.rm = TRUE), med = median(w, na.rm = TRUE),
      lo = unname(quantile(w, .025, na.rm = TRUE)),
      hi = unname(quantile(w, .975, na.rm = TRUE)))
  }, numeric(4))
  d <- data.frame(k = k_grid, t(m)); d$pi_iso <- isoreg(d$k, d$pi)$yf; d
}

select_k <- function(d, target = PI_TARGET) {
  ok <- which(d$pi_iso >= target); if (!length(ok)) NA_integer_ else d$k[min(ok)]
}

size_from_redundancy <- function(p = OP_POINT$dropout, m = M_NEEDED,
                                 conf = SURVIVAL, k_max = 15) {
  k <- m:k_max; surv <- pbinom(m - 1, k, 1 - p, lower.tail = FALSE)
  ok <- k[surv >= conf]
  list(table = data.frame(k = k, p_survive = surv),
       k = if (length(ok)) ok[1] else NA_integer_)
}

stage4_rule <- function(run) {
  banner("STAGE 4  redesigned rule: pi(k) and redundancy")
  d <- pi_curve(run)
  print(round(d, 3), row.names = FALSE)
  adm <- d$k[d$lo >= TPP_SENS]
  cat(sprintf("\nselected k (pi_iso >= %.2f): %s\n", PI_TARGET, select_k(d)))
  cat("admissible set (lower bound clears target):",
      if (length(adm)) paste(adm, collapse = ", ") else "EMPTY", "\n")
  cat("  an empty set is a result: no size is demonstrably above the target.\n")
  note("pi_max_iso", max(d$pi_iso)); note("admissible", adm)

  red <- size_from_redundancy()
  cat(sprintf("\nredundancy: dropout %.2f, need >= %d genes, %.0f%% survival -> k = %s\n",
              OP_POINT$dropout, M_NEEDED, 100*SURVIVAL, red$k))
  print(round(red$table, 4), row.names = FALSE)
  note("k_redundancy", red$k)

  cat("\nsensitivity of that to the m assumption:\n")
  for (mm in c(2, 3, 4))
    cat(sprintf("  m = %d -> k = %s\n", mm, size_from_redundancy(m = mm)$k))
  invisible(d)
}


## ===========================================================================
##  STAGE 5  --  Stable-7 derivation
## ===========================================================================

pool_frequency <- function(runs) {
  genes <- unique(unlist(lapply(runs, function(r) names(r$freq))))
  ## single-bracket returns NA for an absent name; [[ ]] throws
  f <- vapply(genes, function(g) mean(vapply(runs, function(r) {
    v <- unname(r$freq[g]); if (length(v) != 1L || is.na(v)) 0 else v
  }, numeric(1))), numeric(1))
  sort(f, decreasing = TRUE)
}

mb_bound <- function(q, p, pi_thresh = PI_THRESH)
  if (pi_thresh <= 0.5) Inf else q^2 / ((2 * pi_thresh - 1) * p)

stage5_panel <- function(runs) {
  banner("STAGE 5  Stable-7 derivation")
  f <- pool_frequency(runs)
  cat("selection frequency across", length(runs), "seeds x", N_REPEATS,
      "repeats x", N_FOLDS, "folds:\n")
  print(round(head(f, 12), 3))

  core <- names(f)[f >= PI_THRESH]
  q <- mean(vapply(runs, function(r) length(r$panel), numeric(1)))
  cat(sprintf("\ngenes with freq >= %.2f: %d\n", PI_THRESH, length(core)))
  cat(sprintf("MB bound: q = %.2f, p = %d -> E[false] = %.3f\n",
              q, CANDIDATE_P, mb_bound(q, CANDIDATE_P)))
  note("n_core", length(core)); note("mb_q", q)
  note("mb_bound", mb_bound(q, CANDIDATE_P))

  cat("\npanel:", paste(ens2sym(core), collapse = ", "), "\n")
  if (!setequal(core, STABLE7))
    warning("derived core differs from the pre-registered STABLE7. The\n",
            "  pre-registered panel is what was validated; investigate before\n",
            "  substituting anything.", call. = FALSE)

  ## frequencies are measured at each run's own reference size, and K_STAR
  ## differed. Larger panels inflate frequency mechanically, so check that set
  ## MEMBERSHIP (not the count above threshold) is invariant.
  ks <- vapply(runs, function(r) as.integer(r$k), integer(1))
  if (length(unique(ks)) > 1 && any(ks <= 9) && any(ks >= 12)) {
    lo <- pool_frequency(runs[ks <= 9]); hi <- pool_frequency(runs[ks >= 12])
    same <- setequal(names(lo)[1:7], names(hi)[1:7])
    cat(sprintf("\ninvariance: top-7 identical in low-k and high-k subsets? %s\n",
                if (same) "YES" else "NO"))
    cat(sprintf("  count above %.2f: %d (low-k) vs %d (high-k) -- the COUNT is\n",
                PI_THRESH, sum(lo >= PI_THRESH), sum(hi >= PI_THRESH)))
    cat("  condition-dependent, which is why size comes from redundancy.\n")
    note("membership_invariant", same)
  }
  invisible(f)
}


## ===========================================================================
##  STAGE 6  --  validation  (READ ONLY)
## ===========================================================================
## Both cohorts were scored once under a committed pre-registration. This reads
## those results and recomputes comparisons from STORED predictions using the
## SAVED model. It refits nothing and re-scores nothing.

stage6_validation <- function() {
  banner("STAGE 6  validation  (read only -- nothing is re-run)")
  s08 <- tryCatch(load_ckpt("s08_india"), error = function(e) NULL)
  s09 <- tryCatch(load_ckpt("s09_gse37250"), error = function(e) NULL)
  s7  <- tryCatch(readRDS(file.path(ROOT, "stable7_validation.rds")), error = function(e) NULL)
  s7m <- tryCatch(readRDS(file.path(ROOT, "stable7_model.rds")), error = function(e) NULL)
  mm  <- tryCatch(readRDS(file.path(ROOT, "gse37250_matched.rds")), error = function(e) NULL)

  if (is.null(s7)) { message("stable7_validation.rds absent; run validate_stable7.R"); return(invisible()) }

  cat(sprintf("Stable-7 India   : AUROC %.3f (%.3f-%.3f), sens %.3f / spec %.3f\n",
              s7$india$auc_z, s7$india$lo, s7$india$hi, s7$india$sens, s7$india$spec))
  note("s7_india", s7$india$auc_z)

  ## India, paired, from stored probabilities
  if (!is.null(s08$india_prob) &&
      identical(as.character(s08$india_truth), as.character(s7$india$y))) {
    yi <- factor(as.character(s7$india$y), levels = c("LTBI","ATB"))
    rc <- roc(yi, s08$india_prob, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
    rs <- roc(yi, s7$india$prob,  levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
    tt <- roc.test(rs, rc, method = "delong", paired = TRUE)
    cat(sprintf("  paired vs Core-5 %.3f: p = %.4f (%s)\n", as.numeric(auc(rc)),
                tt$p.value, if (tt$p.value < .05) "distinguishable" else "not"))
    note("core5_india_recomputed", as.numeric(auc(rc)))
    if (!is.null(s08$india_auc) && abs(s08$india_auc - as.numeric(auc(rc))) > 5e-4)
      cat(sprintf("  ** s08$india_auc says %.3f but its own probabilities give %.3f.\n",
                  s08$india_auc, as.numeric(auc(rc))),
          "     Unresolved. Establish which is real before publication.\n")
  }

  ## GSE37250, reproduced from the SAVED model -- deterministic, not a re-run
  if (!is.null(s7m) && !is.null(mm) && !is.null(s09$prob_z)) {
    Xk <- mm$Xk
    if (all(s7m$panel_sym %in% colnames(Xk))) {
      Xk <- Xk[, s7m$panel_sym, drop = FALSE]; colnames(Xk) <- s7m$panel
    } else Xk <- Xk[, s7m$panel, drop = FALSE]
    pz <- ridge_prob(s7m$model, scale(Xk))
    yk <- mm$yk
    rs <- roc(yk, pz, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
    rc <- roc(yk, s09$prob_z, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
    tt <- roc.test(rs, rc, method = "delong", paired = TRUE)
    cat(sprintf("Stable-7 GSE37250: AUROC %.3f   Core-5 %.3f   paired p = %.4f (%s)\n",
                as.numeric(auc(rs)), as.numeric(auc(rc)), tt$p.value,
                if (tt$p.value < .05) "distinguishable" else "not"))
    note("s7_kaforou", as.numeric(auc(rs)))
    note("core5_kaforou", as.numeric(auc(rc)))
    note("delong_kaforou_p", tt$p.value)
  }

  cat("\nPrediction scorecard (pre-registered before unsealing):\n")
  sc <- c("India AUROC >= 0.85"          = isTRUE(s7$india$auc_z >= 0.85),
          "GSE37250 >= 0.90"             = isTRUE(get0("s7_kaforou", .results) >= 0.90),
          "Stable-7 >= Core-5 on GSE37250" =
            isTRUE(get0("s7_kaforou", .results) >= get0("core5_kaforou", .results)))
  for (i in seq_along(sc))
    cat(sprintf("  %-32s %s\n", names(sc)[i], if (sc[i]) "MET" else "NOT MET"))
  cat("  Uncapped Jaccard >= 0.9          see STAGE 7\n")
  invisible(NULL)
}


## ===========================================================================
##  STAGE 7  --  mechanism
## ===========================================================================
## Correlation is computed once on all 75 discovery samples, not per training
## fold as the pipeline does. Immaterial for deciding which genes are near
## duplicates, but it is a difference and is declared.

stage7_mechanism <- function(runs) {
  banner("STAGE 7  mechanism: stability against effective dimension")
  s03 <- load_ckpt("s03_integrated"); X <- t(s03$logCPM)
  pool <- intersect(unique(unlist(lapply(runs, function(r) names(r$freq)))), colnames(X))
  cat("correlation over", length(pool), "candidate genes,", nrow(X), "samples\n")
  cat("  (the pipeline's cap walks a pool of ~", CANDIDATE_P,
      "; this is the subset that ever carried a frequency)\n", sep = "")
  cm <- cor(X[, pool, drop = FALSE])

  top_unc <- function(freq, k) names(sort(freq, decreasing = TRUE))[seq_len(k)]
  top_cap <- function(freq, k, cap = CORR_CAP) {
    f <- sort(freq, decreasing = TRUE); keep <- character(0)
    for (g in names(f)) {
      if (length(keep) >= k) break
      if (!g %in% rownames(cm)) next
      pr <- intersect(keep, colnames(cm))
      if (length(pr) && any(abs(cm[g, pr]) > cap, na.rm = TRUE)) next
      keep <- c(keep, g)
    }
    keep
  }
  mj <- function(p) { j <- outer(seq_along(p), seq_along(p), Vectorize(function(a,b)
    length(intersect(p[[a]], p[[b]]))/length(union(p[[a]], p[[b]])))); mean(j[upper.tri(j)]) }

  res <- do.call(rbind, lapply(K_COMPARE, function(k) {
    u <- lapply(runs, function(r) top_unc(r$freq, k))
    c_ <- lapply(runs, function(r) top_cap(r$freq, k))
    if (any(lengths(c_) != k))
      warning("capped panels truncated at k = ", k,
              "; the pool ran out and Jaccard is deflated", call. = FALSE)
    data.frame(k = k, uncapped = mj(u), capped = mj(c_),
               core_unc = length(Reduce(intersect, u)),
               core_cap = length(Reduce(intersect, c_)))
  }))
  print(round(res, 3), row.names = FALSE)
  note("jaccard_fixed_size", res)

  mean_abs_r <- function(g) { g <- intersect(g, rownames(cm)); if (length(g) < 2) return(NA)
    v <- abs(cm[g, g]); mean(v[upper.tri(v)], na.rm = TRUE) }
  eff_dim <- function(g) { g <- intersect(g, rownames(cm)); if (length(g) < 2) return(NA)
    e <- eigen(cm[g, g], symmetric = TRUE)$values; e <- e[e > 0]
    exp(-sum((e/sum(e)) * log(e/sum(e)))) }

  core5 <- tryCatch(load_ckpt("s08_india")$core, error = function(e) NULL)
  cat(sprintf("\nStable-7 (uncapped, 7 genes): mean |r| %.3f, effective dim %.2f\n",
              mean_abs_r(STABLE7), eff_dim(STABLE7)))
  if (!is.null(core5))
    cat(sprintf("Core-5   (capped,   5 genes): mean |r| %.3f, effective dim %.2f\n",
                mean_abs_r(core5), eff_dim(core5)))
  note("effdim_s7", eff_dim(STABLE7))
  note("effdim_core5", if (!is.null(core5)) eff_dim(core5) else NA)

  cat("\nA panel spanning fewer independent directions than it has genes pays\n")
  cat("for wells carrying no extra information. Reproducible selection\n")
  cat("concentrates on correlated genes because correlated genes rank together.\n")
  invisible(res)
}


## ===========================================================================
##  STAGE 8  --  reconcile against the report
## ===========================================================================
## Turns the report into a regression test. Any drift is either a real change
## or a transcription error, and both need finding.

EXPECTED <- list(
  worst_at_5        = 0.808,
  pi_max_iso        = 0.420,
  k_redundancy      = 5,
  n_core            = 7,
  mb_bound          = 0.264,
  s7_india          = 0.902,
  s7_kaforou        = 0.889,
  core5_kaforou     = 0.917,
  delong_kaforou_p  = 0.0085,
  effdim_s7         = 1.32,
  effdim_core5      = 2.00
)

stage8_reconcile <- function(tol = 0.02) {
  banner("STAGE 8  reconcile with PROJECT_REPORT.md")
  cat(sprintf("%-20s %10s %10s   %s\n", "quantity", "report", "computed", "status"))
  for (k in names(EXPECTED)) {
    got <- get0(k, .results)
    if (is.null(got)) { cat(sprintf("%-20s %10.4g %10s   not computed\n",
                                    k, EXPECTED[[k]], "-")); next }
    got <- as.numeric(got)[1]
    ok <- abs(got - EXPECTED[[k]]) <= tol * max(1, abs(EXPECTED[[k]]))
    cat(sprintf("%-20s %10.4g %10.4g   %s\n", k, EXPECTED[[k]], got,
                if (ok) "ok" else "*** DIFFERS ***"))
  }
  cat("\nStill unresolved, per report section 13:\n")
  cat("  - s08$india_auc (0.879?) vs 0.866 recomputed from its own probabilities\n")
  cat("  - Sweeney-3 external figures have no corresponding code in the pipeline\n")
  cat("  - methods summary says EXT_DEGRADE on; the code has it FALSE\n")
  cat("  - locked threshold refit 0.0725 vs 0.0684 recorded (cv.glmnet unseeded)\n")
}


## ===========================================================================
##  driver
## ===========================================================================

run_stages <- function(which = 1:8, seeds = SEEDS) {
  if (!exists("RUN")) stop("source ", PIPELINE_OUT, " first (all RUN flags FALSE)")
  if (1 %in% which) check_op_grid()
  runs <- if (1 %in% which) stage1_sweep(seeds) else load_runs(seeds)
  if (2 %in% which) stage2_seed_stability(runs)
  if (3 %in% which) stage3_identifiability(runs[[1]])
  if (4 %in% which) stage4_rule(runs[[1]])
  if (5 %in% which) stage5_panel(runs)
  if (6 %in% which) stage6_validation()
  if (7 %in% which) stage7_mechanism(runs)
  if (8 %in% which) stage8_reconcile()
  invisible(runs)
}

main <- function() run_stages(1:8)
