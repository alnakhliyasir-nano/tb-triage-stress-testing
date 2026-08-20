## ===========================================================================
##  design_panel_k.R
##
##  Panel size k is fixed by the cartridge. The question is which k genes give
##  the most sensitive panel that still clears the TPP under the device's
##  measurement failures -- and the answer must be identical every run.
##
##  THE IDEA
##  --------
##  Do not simulate degradation. For a linear score every stress in the model
##  is a DIAGONAL INFLATION of the within-class covariance, so its effect has a
##  closed form. Work in per-cohort scaled log space, let
##
##      delta = mu_ATB - mu_LTBI          Sigma = pooled within-class covariance
##
##  then for a panel S with weights w, s = w'x, and
##
##      noise  (CV sigma)   ->  Lambda_jj = sigma^2 / s_j^2
##      dropout (rate p)    ->  Lambda_jj = p/(1-p) * Sigma_jj
##      quantise (L levels) ->  Lambda_jj = R_j^2 / (12 L^2)
##
##  Dropout: replacing x_j by its mean with probability p gives mean difference
##  (1-p) w'delta and variance (1-p)^2 w'Sigma w + p(1-p) sum_j w_j^2 Sigma_jj.
##  The (1-p) cancels in the ratio, leaving exactly the diagonal inflation above.
##
##  Separation and sensitivity are then closed form, with the optimal weights
##  falling out too:
##
##      D = sqrt( delta' (Sigma + Lambda)^-1 delta )      w prop (Sigma+Lambda)^-1 delta
##      sens at specificity q = Phi( D - qnorm(q) )
##
##  No folds, no draws, no cv.glmnet inside the objective. Nothing random is
##  left, so the method returns the same panel every time by construction
##  rather than by seeding.
##
##  It also makes CORR_CAP unnecessary. Correlated genes inflate w'Sigma w
##  without adding to delta, and dropout contributes sum_j w_j^2, which rewards
##  spreading weight. Redundancy is penalised by the objective itself.
##
##  A CAUTION BEFORE YOU USE THIS
##  -----------------------------
##  Compression is absent above, deliberately. Shrinking every gene toward its
##  median is an affine, monotone transform of a linear score, so applied ALONE
##  it cannot change AUROC or sensitivity at fixed specificity -- at all. Your
##  results show dynamic range as one of the binding stresses, which it can only
##  be if corrupt_compress also clips, or if something downstream is not
##  scale-invariant. Read that function before trusting any compression result,
##  old or new. If it clips, the effect is real but not analytic and must stay
##  Monte Carlo; the rest of the objective is unaffected.
## ===========================================================================

## ---------------------------------------------------------------------------
##  HOW TO RUN  (this is the whole procedure -- one session, one file)
##
##      source("tb_pipeline_v3_2.R")     # ALL RUN flags FALSE: config + helpers
##      source("design_panel_k.R")
##      out <- run_design()              # does everything, prints everything
##
##  You do NOT need tb_pipeline_v3_3.R for this. That patch fixes the degraded
##  worst-case SWEEP, which this file replaces with closed forms, so the bug it
##  fixes is not on this path. Sections 02-03 must have run once, because this
##  reads their s03 checkpoint; nothing else re-runs.
##
##  Note: de_pool_train and logcpm_test are defined INSIDE the pipeline's
##  `if (RUN[["nested"]])` block, so they do not exist with the flags off.
##  Faithful copies are inlined below -- that is why pool_genes was not found.
## ---------------------------------------------------------------------------

K_DEVICE  <- 5            # fixed by the cartridge
POOL_M    <- 35           # exhaustive over C(M, k): 35 choose 5 = 324,632
SHRINK    <- 0.15         # ridge shrinkage of Sigma toward its diagonal
B_EQUIV   <- 1000         # bootstrap for the equivalence set (reporting only)


## === 1. Deterministic inputs ================================================

panel_inputs <- function(X, y, shrink = SHRINK) {
  ## X: samples x genes, per-cohort scaled log expression. y: factor LTBI/ATB.
  X1 <- X[y == "ATB", , drop = FALSE]; X0 <- X[y == "LTBI", , drop = FALSE]
  delta <- colMeans(X1) - colMeans(X0)
  S1 <- cov(X1); S0 <- cov(X0)
  n1 <- nrow(X1); n0 <- nrow(X0)
  Sig <- ((n1 - 1) * S1 + (n0 - 1) * S0) / (n1 + n0 - 2)
  ## shrink toward the diagonal: with 75 samples the off-diagonals are noisy,
  ## and an unshrunk inverse is what makes subset search overfit hardest
  Sig <- (1 - shrink) * Sig + shrink * diag(diag(Sig))
  list(delta = delta, Sigma = Sig,
       mu1 = colMeans(X1), mu0 = colMeans(X0), mu = colMeans(X),
       sd_gene = apply(X, 2, sd), range_gene = apply(X, 2, function(v) diff(range(v))))
}


## === 2. The stresses, as diagonal inflations ================================

lambda_noise    <- function(inp, S, cv)  (cv / log(2))^2 / inp$sd_gene[S]^2
## Dropout replaces gene j by its overall mean. What an ATB sample loses is
## therefore proportional to how far that gene sits FROM the mean, not to its
## within-class scatter. Writing s' = sum_j w_j x_j (1 - B_j), for class c:
##
##   E[s'|c]   = (1-p) w'mu_c
##   Var(s'|c) = (1-p)^2 w'Sigma w + p(1-p) sum_j w_j^2 (Sigma_jj + mu_cj^2)
##
## and the (1-p) cancels in the ratio, leaving the inflation below. An earlier
## version of this file omitted the mu^2 term, which for an up-regulated gene
## dominates Sigma_jj -- so the penalty was far too mild and worst case came
## out equal to clean. Uses the larger of the two class means: the device must
## survive its worse class, and ATB is the one that matters.
lambda_dropout <- function(inp, S, p) {
  m2 <- pmax(inp$mu1[S] - inp$mu[S], inp$mu0[S] - inp$mu[S])^2
  (p / (1 - p)) * (diag(inp$Sigma)[S] + m2)
}
lambda_quantise <- function(inp, S, L)   inp$range_gene[S]^2 / (12 * L^2)

sep <- function(inp, S, lam = NULL) {
  d <- inp$delta[S]; M <- inp$Sigma[S, S, drop = FALSE]
  if (!is.null(lam)) diag(M) <- diag(M) + lam
  ch <- tryCatch(chol(M), error = function(e) NULL)
  if (is.null(ch)) return(list(D = -Inf, w = rep(NA_real_, length(S))))
  w <- backsolve(ch, backsolve(ch, d, transpose = TRUE))
  list(D = sqrt(max(sum(d * w), 0)), w = w)     # D^2 = delta' M^-1 delta
}

sens_at <- function(D, q = TPP_SPEC) pnorm(D - qnorm(q))

## worst case across the device's failure modes, all closed form
panel_score <- function(inp, S, op = OP_POINT) {
  lams <- list(clean    = NULL,
               noise    = lambda_noise(inp, S, op$noise),
               dropout  = lambda_dropout(inp, S, op$dropout),
               quantise = lambda_quantise(inp, S, op$quantize))
  Ds <- vapply(lams, function(l) sep(inp, S, l)$D, numeric(1))
  list(worst = min(Ds[-1]), clean = Ds[["clean"]],
       binding = names(Ds)[-1][which.min(Ds[-1])], all = Ds)
}


## === 3. Exhaustive, deterministic search ====================================
## Rank the pool by univariate d-prime, keep the top M, evaluate every subset.
## Both steps are functions of the data alone, so the output cannot vary.

design_panel <- function(X, y, k = K_DEVICE, M = POOL_M, op = OP_POINT) {
  inp <- panel_inputs(X, y)
  dprime <- abs(inp$delta) / sqrt(diag(inp$Sigma))
  ## deterministic tie-break: d-prime, then gene name. Never leave ties to
  ## whatever order the matrix happened to arrive in.
  ord <- order(-dprime, names(dprime))
  pool <- names(dprime)[ord][seq_len(min(M, length(dprime)))]

  combos <- combn(length(pool), k)
  cat(sprintf("evaluating %s panels of size %d from a pool of %d\n",
              format(ncol(combos), big.mark = ","), k, length(pool)))

  sc <- apply(combos, 2, function(ii) panel_score(inp, pool[ii], op)$worst)
  best <- which.max(sc)
  S <- pool[combos[, best]]
  det <- panel_score(inp, S, op)
  fit <- sep(inp, S, lambda_dropout(inp, S, op$dropout))

  list(panel = S, weights = setNames(fit$w, S), inputs = inp, pool = pool,
       combos = combos, scores = sc,
       worst_D = det$worst, clean_D = det$clean, binding = det$binding,
       sens_worst = sens_at(det$worst), sens_clean = sens_at(det$clean))
}


## === 4. The equivalence set =================================================
## Determinism is not correctness. The argmax over 300,000 candidates has a
## severe winner's curse, so report every panel that is NOT distinguishable
## from the winner under a subject bootstrap. The bootstrap does not change the
## panel returned -- it only quantifies how meaningful the win is.

equivalence_set <- function(res, X, y, k = K_DEVICE, B = B_EQUIV,
                            top = 300, seed = 1L, op = OP_POINT) {
  set.seed(seed)                    # affects the INTERVAL, never the selection
  cand <- order(-res$scores)[seq_len(min(top, length(res$scores)))]
  ia <- which(y == "ATB"); il <- which(y == "LTBI")

  boot <- replicate(B, {
    idx <- c(sample(ia, length(ia), TRUE), sample(il, length(il), TRUE))
    inp <- panel_inputs(X[idx, , drop = FALSE], y[idx])
    vapply(cand, function(c_) panel_score(inp, res$pool[res$combos[, c_]], op)$worst,
           numeric(1))
  })

  best_row <- boot[1, ]
  p_beat <- rowMeans(boot >= rep(best_row, each = nrow(boot)))
  keep <- which(p_beat > 0.05)      # not distinguishable from the winner
  cat(sprintf("\nequivalence set: %d of %d candidates are indistinguishable\n",
              length(keep), length(cand)))
  cat(sprintf("genes appearing in every member: %s\n",
              paste(Reduce(intersect,
                lapply(keep, function(i) res$pool[res$combos[, cand[i]]])),
                collapse = ", ")))
  invisible(list(keep = keep, p = p_beat, boot = boot))
}


## === 5. Honest performance ==================================================
## Leave-one-out is deterministic, so the whole procedure stays reproducible.
## The panel is re-designed inside each fold -- selection is part of what is
## being evaluated, exactly as it should be.

## FIX: The DE pool and scalers are strictly computed on N-1 samples. 
## The held-out sample is manually projected into this space using frozen 
## training parameters to prevent data leakage and double-computation.

loo_estimate_honest <- function(k = K_DEVICE, M = POOL_M, op = OP_POINT) {
  s03 <- load_ckpt("s03_integrated")
  n <- ncol(s03$disc_counts2)
  y_all <- factor(s03$disc_meta2$group, levels = c("LTBI", "ATB"))
  coh_all <- factor(s03$disc_meta2$cohort)
  
  p <- rep(NA_real_, n)
  sel <- vector("list", n)
  
  cat("leave-one-out, pool recomputed each fold (leakage-safe):\n")
  for (i in seq_len(n)) {
    # 1. TRAIN PHASE: Fit DE pool, panel, and scaler on N-1 samples
    tr <- prepare(setdiff(seq_len(n), i))
    r  <- design_panel(tr$X, tr$y, k, M, op)
    sel[[i]] <- r$panel
    
    # 2. TEST PHASE: Isolate the held-out sample's raw counts
    te_cnt <- s03$disc_counts2[, i, drop = FALSE]
    te_coh <- coh_all[i]
    
    # 3. Honest logCPM conversion (prior.count = 1 equivalent)
    # Avoids calling edgeR calcNormFactors on a single column
    lib_size <- sum(te_cnt)
    te_logcpm <- log2((te_cnt + 0.5) / (lib_size + 1) * 1e6)
    
    # 4. Subset to selected panel and apply frozen training scaler
    te_panel_raw <- t(te_logcpm[r$panel, , drop = FALSE])
    te_scaled <- apply_cohort_scaler(te_panel_raw, te_coh, tr$scaler)
    
    # 5. Score the isolated test sample
    p[i] <- sum(te_scaled * r$weights)
    
    if (i %% 10 == 0) cat(".")
  }
  cat("\n")
  tab <- sort(table(unlist(sel)), decreasing = TRUE)
  cat("\ngene selection frequency across the", n, "leave-one-out designs:\n")
  print(round(head(tab, 12) / n, 2))
  
  list(score = p, selected = sel,
       auc = as.numeric(pROC::auc(pROC::roc(y_all, p, levels = c("LTBI","ATB"),
                                            direction = "<", quiet = TRUE))))
}
## === 6. Data preparation ====================================================
## Copies of the pipeline's own pool and projection helpers, which are trapped
## inside its `if (RUN[["nested"]])` block and unavailable with the flags off.

de_pool <- function(cnt, y, coh, bench = NULL) {
  ## BENCH is assigned at line 954, inside the nested block, from the
  ## checkpoint. Pass it in rather than expecting a global that only exists
  ## when RUN[["nested"]] is TRUE.
  if (is.null(bench)) bench <- character(0)
  d    <- DGEList(cnt)
  keep <- filterByExpr(d, group = y)
  d    <- calcNormFactors(d[keep, , keep.lib.sizes = FALSE])
  des  <- model.matrix(~ droplevels(coh) + y)
  d    <- estimateDisp(d, des)
  tt   <- topTags(glmQLFTest(glmQLFit(d, des), coef = ncol(des)), n = Inf)$table
  pool <- rownames(tt)[tt$FDR < FDR_CUT & abs(tt$logFC) > LFC_CUT]
  list(pool = union(pool, intersect(bench, rownames(d))),
       logcpm = cpm(d, log = TRUE, prior.count = 1))
}

prepare <- function(idx = NULL) {
  s03 <- load_ckpt("s03_integrated")
  cnt <- s03$disc_counts2
  y   <- factor(s03$disc_meta2$group,  levels = c("LTBI", "ATB"))
  coh <- factor(s03$disc_meta2$cohort)
  if (!is.null(idx)) { cnt <- cnt[, idx, drop = FALSE]; y <- y[idx]; coh <- coh[idx] }
  de <- de_pool(cnt, y, coh, bench = s03$bench_ens)
  Xr <- t(de$logcpm[de$pool, , drop = FALSE])
  sc <- fit_cohort_scaler(Xr, coh)
  list(X = apply_cohort_scaler(Xr, coh, sc), y = y, cohort = coh,
       pool = de$pool, scaler = sc, counts = cnt)
}


## === 7. Run =================================================================

run_design <- function(k = K_DEVICE, M = POOL_M, do_loo = FALSE) {
  cat("preparing discovery data...\n")
  dat <- prepare()
  cat(sprintf("  %d samples, DE pool of %d genes\n", nrow(dat$X), length(dat$pool)))

  res <- design_panel(dat$X, dat$y, k, M)
  cat("\n=============== PANEL ===============\n")
  cat("genes  :", paste(ens2sym(res$panel), collapse = ", "), "\n")
  cat("weights:", paste(sprintf("%+.2f", res$weights), collapse = "  "), "\n")
  cat(sprintf("binding stress: %s\n", res$binding))
  cat(sprintf("objective: clean D = %.2f, worst-case D = %.2f (%s binding)\n",
              res$clean_D, res$worst_D, res$binding))
  cat(sprintf("  implied sensitivity at %d%% spec: clean %.3f, worst %.3f\n",
              round(100 * TPP_SPEC), res$sens_clean, res$sens_worst))
  cat("\n  *** These are IN-SAMPLE and are the maximum over", 
      format(ncol(res$combos), big.mark = ","), "candidates. ***\n")
  cat("  They are valid for RANKING panels and invalid as performance estimates.\n")
  cat("  Quote the leave-one-out or sealed-cohort figure instead. Your nested\n")
  cat("  AUROC at k = 5 was 0.977, about D = 2.8; anything far above that here\n")
  cat("  is optimism, not signal.\n")

  cat("\ndeterminism check: re-running the search...\n")
  again <- design_panel(dat$X, dat$y, k, M)
  cat(sprintf("  identical panel? %s\n",
              if (identical(res$panel, again$panel)) "YES" else "NO -- investigate"))

  eq <- equivalence_set(res, dat$X, dat$y, k)
  loo <- if (do_loo) loo_estimate_honest(k, M) else NULL
  invisible(list(data = dat, result = res, equivalence = eq, loo = loo))
}
##
## WHAT TO REPORT
## --------------
## 1. The panel, its weights, and which stress binds. All deterministic.
## 2. sens_worst against the 0.90 target. If it clears, the device specification
##    is met under its own failure model.
## 3. The size of the equivalence set. A large set is not a failure of the
##    method -- it is the honest statement that many panels are equally good at
##    n = 75, and the deterministic rule supplies a canonical choice among them.
## 4. The leave-one-out selection frequencies. Determinism means the same data
##    give the same panel; it says nothing about whether different subjects
##    would. That is a separate property and it must be measured, not assumed.
##
## WHAT THIS DOES NOT FIX
## ----------------------
## The closed forms assume a linear score, roughly equal within-class
## covariance, and Gaussian scores. The first two are what your ridge model
## already assumes. The third only affects the map from D to sensitivity, so
## check it once against the empirical ROC and use the empirical curve if it
## deviates. And every parameter of the objective -- sigma, p, L -- is a claim
## about the device. Get them from the instrument's own specification, or the
## whole exercise optimises against a fiction.
