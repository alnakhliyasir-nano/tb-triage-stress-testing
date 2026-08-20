###############################################################################
##
##  INTELLIGENT, ROBUST, DEPLOYABLE
##  Fully nested discovery of a TB diagnostic panel, validated externally
##
##  Task: active TB (ATB) vs latent TB (LTBI), whole blood.
##
##  Discovery : GSE107991 (Berry London) + GSE107992 (Berry South Africa)
##  External 1: GSE101705 (South India, RNA-seq)      -- SEALED until Section 08
##  External 2: GSE37250 (Malawi/South Africa, array) -- SEALED until Section 09
##
##  ---------------------------------------------------------------------------
##  WHAT MAKES THIS VERSION DIFFERENT
##  ---------------------------------------------------------------------------
##  There is no staged differential-expression pre-filter and no staged panel
##  selection. EVERY label-aware step -- gene filtering, TMM, DE, gene ranking,
##  panel-size choice -- happens inside a training fold. The panel is then
##  defined by which genes keep reappearing across folds, each fold having
##  rediscovered them from scratch.
##
##  Consequences to be aware of:
##   * The size-performance curve is lower than a staged pipeline would report.
##     That gap is the optimism a staged design hides, not a loss of signal.
##   * The panel is a CONSENSUS, not a single fit. It was never chosen by
##     looking at all 75 samples at once.
##   * Degradation plays TWO roles at two nesting levels, never conflated:
##       inner CV   corrupts inner-test folds -> SELECTS the panel size.
##                  Optimistic by construction; it is a decision, not a result.
##       outer fold corrupts the held-out fold -> REPORTS robustness vs size.
##                  Never informs a decision, so it is an honest estimate.
##     Both use the same stress definitions, so the number reported corresponds
##     to what the selection actually optimised.
##   * Sections 08-09 are pure TRANSFER tests -- no degradation. Robustness is
##     better estimated from 50 held-out folds than from one fixed cohort.
##
##  ---------------------------------------------------------------------------
##  SECTIONS (run in order; each checkpoints to RDS so you can resume)
##  ---------------------------------------------------------------------------
##   01  Helpers .................. every shared function, defined once
##   02  Acquisition + QC ......... GEO download, per-cohort QC figures
##   03  Integration .............. harmonise, merge, ComBat (display only)
##   04  Descriptive DE ........... FIGURES ONLY -- feeds nothing downstream
##   05  Fully nested CV .......... the spine: DE + selection + size in-fold
##                                 size chosen on DEGRADED sensitivity
##   06  Biology .................. GO enrichment on nested-selected genes
##   07  Inspection ............... abundance bias, panel separation
##   08  External validation 1 .... lock threshold, unseal India, + degradation
##   09  External validation 2 .... unseal GSE37250 (cross-platform)
##   10  Report ................... assemble headline numbers
##
###############################################################################

## ===========================================================================
## 00  CONFIGURATION
## ===========================================================================

set.seed(42)

RUN <- c(
  acquisition    = TRUE,
  integration    = TRUE,
  descriptive_de = TRUE,   # volcano/Venn figures only; safe to set FALSE
  nested         = TRUE,   # the expensive one
  biology        = TRUE,
  inspection     = TRUE,
  validation_1   = TRUE,
  validation_2   = TRUE,
  report         = TRUE
)

ROOT     <- "pipeline_v3_outputs"
FIG_ROOT <- file.path(ROOT, "figures")
CKPT     <- file.path(ROOT, "checkpoints")
for (d in c(ROOT, FIG_ROOT, CKPT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
fig <- function(...) file.path(FIG_ROOT, ...)
out <- function(...) file.path(ROOT, ...)

## --- DE thresholds (used INSIDE folds, and by the descriptive pass) --------
FDR_CUT <- 0.05
LFC_CUT <- 1.0

## --- when are healthy controls dropped, relative to gene filtering? --------
## This is NOT cosmetic. filterByExpr sets its minimum sample count from the
## SMALLEST group, shrunk as large.n + (n - large.n) * min.prop = 10 + (n-10)*0.7.
##
##   TRUE  (matches 01_DE.R): filter on all 86 samples, groups = ATB 33 /
##         LTBI 42 / HC 11. Smallest group 11 -> threshold ~10.7 samples.
##   FALSE: drop HC first, filter on the 75 modelling samples, groups =
##         ATB 33 / LTBI 42. Smallest group 33 -> threshold ~26.1 samples.
##
## FALSE is arguably more consistent (the filter is estimated on exactly the
## samples the models see) but it is a markedly stricter filter, keeps fewer
## genes, and therefore yields different DE counts. TRUE reproduces the
## original analysis and is the default so results stay comparable.
FILTER_ON_ALL_SAMPLES <- TRUE

## --- nested cross-validation ----------------------------------------------
ALPHA       <- 0.5    # elastic-net mix for SELECTION (0 = ridge, 1 = lasso)
K_GRID      <- 1:15   # panel sizes evaluated
N_FOLDS     <- 5
N_REPEATS   <- 10
B_STABILITY <- 50     # stability-selection subsamples per training fold
SUB_FRAC    <- 0.6
## INNER_FOLDS is no longer used: the third CV level was removed (see the
## PANEL SIZE note above). Kept only so old checkpoints remain readable.
INNER_FOLDS <- 5

## ---------------------------------------------------------------------------
## PANEL SIZE AND PANEL COMPOSITION
## ---------------------------------------------------------------------------
## SIZE. Chosen by a rule declared in advance and applied to the OUTER held-out
## curves: the smallest k whose worst-case degraded sensitivity clears the WHO
## TPP at the operating point. No inner CV -- that design was tried and could
## not discriminate (it inherits the outer fold's candidate pool, so inner
## performance saturates above 0.99 AUROC at every size). No external cohort is
## consulted: choosing size on India would spend the validation set.
##
## COMPOSITION. Ranking by cross-fold frequency alone produced three genes at
## pairwise r = 0.97-0.99 -- one interferon axis measured three times, with no
## fallback when a probe fails. Panels are therefore ALSO built greedily under a
## correlation cap, forcing them to span distinct co-expression axes. Both
## variants go into external validation so the cap can be measured, not assumed.
CORR_CAP   <- 0.95          # skip genes with |r| >= this against those chosen
PANEL_MODE <- "capped"      # "capped" or "uncapped" -- which is primary
DELIVER_SIZES <- c(3, 5, 8, 12)   # extra sizes validated alongside K_STAR

## The device operating point at which panel size is chosen. Roughly a mid-tier
## RT-qPCR reader. Selection uses ONLY this point; the outer folds sweep the
## full severity grids for reporting.
OP_POINT <- list(noise = 0.10, dropout = 0.15, quantize = 16, compress = 4)

## The four stresses are applied SEPARATELY and the worst outcome is taken.
## A combined all-at-once condition is reported from the outer folds but is NOT
## used for selection: it would dominate the minimum in every fold and collapse
## the rule to a single scenario, losing the diagnostic value of knowing which
## failure mode binds.
REPORT_COMBINED <- TRUE

## --- how the deliverable panel is defined ---------------------------------
## "marginal" : top-k genes by how often each appears across folds.
##              Simple, but with correlated predictors elastic net substitutes
##              one gene for another, so the top-k set may be a combination NO
##              FOLD EVER ACTUALLY SELECTED -- and may be internally redundant.
## "modal"    : the most frequently selected exact COMBINATION at that size.
##              Guaranteed to be a set the pipeline really chose, and preserves
##              whatever complementarity the selector found.
## Both are computed and compared either way; this only sets which one is
## frozen and carried into external validation.
PANEL_RULE <- "modal"

## Extra panel sizes to carry into external validation alongside the primary
## one. Costs NO extra nested computation -- every k is already fitted and
## recorded inside the same folds. Set to NULL for the primary panel only.

## --- WHO target product profile (triage test) ------------------------------
TPP_SENS <- 0.90
TPP_SPEC <- 0.70

## --- measurement degradation ----------------------------------------------
## Degradation now serves two distinct roles at two nesting levels, and they
## must never be conflated:
##   INNER CV    corrupts inner-test folds -> SELECTS k. Optimistic by
##               construction, because the choice is made on this data.
##   OUTER FOLD  corrupts the held-out fold -> REPORTS robustness vs size.
##               Never used for any decision, so it is an honest estimate.
## Both use the same stress definitions, so the reported robustness corresponds
## to what the selection optimised.
NESTED_DEGRADE <- TRUE   # outer-fold sweep, for reporting

## Noise and dropout are STOCHASTIC. Applying each once per fold means the
## robustness curve carries a full realisation's worth of sampling noise, and a
## rule that picks the curve's peak is then partly selecting on that noise.
## DEG_REPS independent realisations are drawn per fold per severity; the metric
## is computed for each and averaged, which shrinks the noise by ~sqrt(DEG_REPS)
## without artificially smoothing the predictions themselves.
## Deterministic stresses (quantise, compress, combined) run once regardless.
DEG_REPS <- 10

## Size rule tolerance. The rule requires the worst-case sensitivity to clear
## the TPP by SIZE_RULE_SE standard errors, so a size only qualifies if it
## clears the bar by more than the curve's own run-to-run wobble. Set to 0 for
## the naive "point estimate clears the TPP" rule; both are reported either way.
SIZE_RULE_SE <- 1

## External-cohort degradation is OFF. The outer-fold sweep is the better
## controlled robustness estimate (50 held-out folds vs one fixed cohort), and
## Sections 08-09 are now pure transfer tests: does the frozen panel discriminate
## in a new population and on a new platform. Set TRUE to answer the harder
## question -- noise AND population shift together -- in one extra run.
EXT_DEGRADE    <- FALSE
FULL_LOGS      <- 8      # RT-qPCR dynamic range, in logs
EXT_DEG_REPS   <- 50     # stochastic stresses need repeats on a fixed cohort

STRESS_GRID <- list(noise    = c(0, .05, .10, .20, .35, .50),  # CV, linear scale
                    dropout  = c(0, .05, .10, .15, .20, .30),  # fraction lost; .15 is OP_POINT
                    quantize = c(256, 64, 16, 8, 4),           # readout levels
                    compress = c(8, 6, 4, 3, 2))               # usable logs
STRESS_LAB <- c(noise = "Noise (CV)", dropout = "Dropout (fraction)",
                quantize = "Quantisation (levels)", compress = "Dynamic range (logs)",
                combined = "All four at once")

## --- benchmark signature (Sweeney 3-gene), scored alongside for context ----
SWEENEY_SYMBOLS <- c("GBP5","DUSP3","KLF2")
## Genes rescued into every fold's pool so reference signatures stay scorable.
## Fixed, committed a priori -> not a leak.
BENCH_SYMBOLS <- c("GBP5","DUSP3","KLF2","GBP6","BATF2","ANKRD22","FCGR1A")

## --- palette ---------------------------------------------------------------
PAL_GROUP <- c(LTBI = "#50808E", ATB = "#C0504D")
COL_MAIN  <- "#028090"; COL_ALT <- "#C0504D"; COL_WARN <- "#B8860B"

## ===========================================================================
## 01  PACKAGES AND HELPERS
## ===========================================================================

suppressPackageStartupMessages({
  library(GEOquery); library(edgeR); library(limma); library(DESeq2)
  library(sva); library(glmnet); library(pROC)
  library(ggplot2); library(reshape2); library(matrixStats)
  library(org.Hs.eg.db)
})

save_ckpt <- function(obj, name) {
  saveRDS(obj, file.path(CKPT, paste0(name, ".rds")))
  message("  [ckpt] saved ", name); invisible(obj)
}
load_ckpt <- function(name) {
  p <- file.path(CKPT, paste0(name, ".rds"))
  if (!file.exists(p)) stop("Missing checkpoint '", name, "'. Re-run that section.")
  message("  [ckpt] loaded ", name); readRDS(p)
}
section <- function(n, title)
  message("\n", strrep("=", 76), "\n  SECTION ", n, " -- ", title, "\n", strrep("=", 76))

ens2sym <- function(ids) {
  o <- suppressMessages(mapIds(org.Hs.eg.db, ids, "SYMBOL", "ENSEMBL"))
  o[is.na(o)] <- ids[is.na(o)]; o
}

## --- cross-validation ------------------------------------------------------
make_folds <- function(y, k) {
  f <- integer(length(y))
  for (lev in levels(droplevels(y))) {
    i <- sample(which(y == lev)); f[i] <- rep(seq_len(k), length.out = length(i))
  }
  f
}

## --- metrics ---------------------------------------------------------------
auc_of <- function(truth, prob)
  as.numeric(auc(roc(truth, prob, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)))
sens_at_spec <- function(truth, prob, spec = TPP_SPEC)
  as.numeric(coords(roc(truth, prob, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE),
                    x = spec, input = "specificity", ret = "sensitivity",
                    transpose = FALSE)[1])

## --- per-cohort standardiser ----------------------------------------------
## Subtract each cohort's own per-gene mean, divide by its own SD. Removes the
## site offset WITHOUT a pooled correction, so it can be fitted on a training
## fold alone -- and later applied to an external cohort using that cohort's
## own baseline. This is the leakage-safe substitute for ComBat.
fit_cohort_scaler <- function(x, cohort) {
  params <- list()
  for (lev in levels(droplevels(cohort))) {
    idx <- cohort == lev
    mu  <- colMeans(x[idx, , drop = FALSE])
    sdv <- apply(x[idx, , drop = FALSE], 2, sd)
    sdv[sdv == 0 | is.na(sdv)] <- 1
    params[[lev]] <- list(mu = mu, sd = sdv)
  }
  params
}
apply_cohort_scaler <- function(x, cohort, params) {
  o <- x
  for (lev in levels(droplevels(cohort))) {
    idx <- cohort == lev; if (!any(idx)) next
    p <- params[[lev]]; if (is.null(p)) p <- params[[1]]
    o[idx, ] <- sweep(sweep(x[idx, , drop = FALSE], 2, p$mu[colnames(x)], "-"),
                      2, p$sd[colnames(x)], "/")
  }
  o
}
## The scaler is keyed by COHORT, each entry holding mu/sd across all genes.
## To scale a gene SUBSET you must subset inside each cohort entry --
## `params[genes]` indexes the cohort list by gene name and returns NULLs.
subset_scaler <- function(params, genes)
  lapply(params, function(q) list(mu = q$mu[genes], sd = q$sd[genes]))

## --- selection: elastic-net stability -------------------------------------
stability_rank <- function(xtr, ytr, B = B_STABILITY, alpha = ALPHA, frac = SUB_FRAC) {
  freq <- setNames(numeric(ncol(xtr)), colnames(xtr))
  for (b in seq_len(B)) {
    idx <- sample(nrow(xtr), floor(frac * nrow(xtr)))
    if (length(unique(ytr[idx])) < 2) next
    fit <- tryCatch(cv.glmnet(xtr[idx, ], ytr[idx], family = "binomial", alpha = alpha),
                    error = function(e) NULL)
    if (is.null(fit)) next
    co  <- as.matrix(coef(fit, s = "lambda.1se"))[-1, 1]
    freq[names(co)[co != 0]] <- freq[names(co)[co != 0]] + 1
  }
  sort(freq / B, decreasing = TRUE)
}

## --- classifier: ridge logistic regression --------------------------------
## Plain glm separates this data perfectly, producing saturated 0/1
## probabilities that transfer badly to a new cohort. Ridge shrinks the
## coefficients and calibrates. glmnet needs >= 2 predictors, so a 1-gene
## "panel" is scored by the gene itself -- a monotone transform, so AUROC and
## sensitivity-at-fixed-specificity are unchanged.
ridge_fit <- function(xtr, ytr, genes = colnames(xtr)) {
  if (length(genes) < 2) return(list(type = "single", gene = genes))
  list(type = "ridge", genes = genes,
       fit = cv.glmnet(as.matrix(xtr[, genes, drop = FALSE]), ytr,
                       family = "binomial", alpha = 0))
}
ridge_prob <- function(m, xte) {
  if (m$type == "single") return(as.numeric(xte[, m$gene]))
  as.numeric(predict(m$fit, newx = as.matrix(xte[, m$genes, drop = FALSE]),
                     s = "lambda.1se", type = "response"))
}
rankcols <- function(M) apply(M, 2, rank)

## --- measurement-degradation models (log-CPM scale) -----------------------
corrupt_noise <- function(X, cv) {                 # multiplicative assay error
  if (cv == 0) return(X)
  X + matrix(rnorm(length(X), 0, cv / log(2)), nrow(X), ncol(X))
}
corrupt_dropout <- function(X, p, gene_mean) {     # probe/well failure
  if (p == 0) return(X)
  mask <- matrix(runif(length(X)) < p, nrow(X), ncol(X))
  for (j in seq_len(ncol(X))) X[mask[, j], j] <- gene_mean[j]
  X
}
corrupt_quantize <- function(X, lv) {              # coarse readout
  if (lv >= 256) return(X)
  o <- apply(X, 2, function(col) {
    r <- range(col); if (diff(r) == 0) return(col)
    idx <- pmin(lv, pmax(1, ceiling((col - r[1]) / diff(r) * lv)))
    br  <- seq(r[1], r[2], length.out = lv + 1)
    ((head(br, -1) + tail(br, -1)) / 2)[idx]
  })
  dimnames(o) <- dimnames(X); o
}
corrupt_compress <- function(X, logs) {            # narrow dynamic range
  if (logs >= FULL_LOGS) return(X)
  f <- logs / FULL_LOGS
  o <- apply(X, 2, function(col) { m <- median(col); m + (col - m) * f })
  dimnames(o) <- dimnames(X); o
}
apply_stress <- function(X, stress, s, gene_mean)
  switch(stress,
         noise    = corrupt_noise(X, s),
         dropout  = corrupt_dropout(X, s, gene_mean),
         quantize = corrupt_quantize(X, s),
         compress = corrupt_compress(X, s))

## All four failure modes at once, at a given operating point. Reported from the
## outer folds only -- never used for selection (see the note at OP_POINT).
apply_combined <- function(X, op, gene_mean) {
  X <- corrupt_noise(X, op$noise)
  X <- corrupt_dropout(X, op$dropout, gene_mean)
  X <- corrupt_quantize(X, op$quantize)
  corrupt_compress(X, op$compress)
}

## Is this stress stochastic? Deterministic ones need only one pass.
is_stochastic <- function(st) st %in% c("noise", "dropout")

## Operating threshold at a target specificity.
##
## coords(..., ret = "threshold") returns NA when the requested specificity
## falls on a plateau at the edge of the ROC -- there is no interpolated
## cut-point to name. It can also return -Inf/Inf at the curve's extremes.
## Either way `prob >= NA` is NA, every prediction becomes NA, and the confusion
## table comes back all zeros with NaN sensitivity. So: take the achievable
## operating point instead -- the highest threshold whose realised specificity
## still meets the target, computed directly from the observed scores.
locked_threshold <- function(truth, prob, spec_target = TPP_SPEC) {
  neg <- prob[truth == "LTBI"]
  if (!length(neg)) return(NA_real_)
  ## specificity = fraction of LTBI scoring BELOW the threshold, so the target
  ## is the corresponding upper quantile of the negative scores
  thr <- as.numeric(quantile(neg, probs = spec_target, type = 1, na.rm = TRUE))
  ## nudge to the next distinct observed value so the inequality is strict
  above <- sort(unique(prob[prob > thr]))
  if (length(above)) thr <- (thr + above[1]) / 2
  thr
}

## Sensitivity and specificity actually realised at a given threshold.
sens_spec_at <- function(truth, prob, thr) {
  if (!is.finite(thr)) return(c(sens = NA_real_, spec = NA_real_))
  pred <- factor(ifelse(prob >= thr, "ATB", "LTBI"), levels = c("LTBI","ATB"))
  tb <- table(truth = truth, pred = pred)
  c(sens = unname(tb["ATB","ATB"] / sum(tb["ATB", ])),
    spec = unname(tb["LTBI","LTBI"] / sum(tb["LTBI", ])))
}

## Standard error across CV folds. The point estimate is computed from pooled
## predictions; this measures fold-to-fold variability around it, the same
## convention cv.glmnet uses for lambda.1se.
##
## Returns NA, never 0, when there are too few usable folds. An earlier version
## returned 0 here, which silently collapsed both tolerance bands to nothing and
## degenerated the size rule into "take the smallest eligible k".
se_of <- function(v) {
  v <- v[!is.na(v)]
  if (length(v) < 2) return(NA_real_)
  s <- sd(v) / sqrt(length(v))
  if (!is.finite(s)) NA_real_ else s
}

## --- plotting --------------------------------------------------------------
theme_proj <- function(base = 11) theme_minimal(base_size = base)
save_fig <- function(p, file, w = 7, h = 4.5, dpi = 150) {
  ggsave(fig(file), p, width = w, height = h, dpi = dpi); invisible(p)
}

plot_embedding <- function(mat, meta, title, file, method = c("pca","umap"), seed = 42) {
  method <- match.arg(method)
  pc <- prcomp(t(mat), scale. = FALSE)
  if (method == "pca") {
    ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
    df <- data.frame(D1 = pc$x[,1], D2 = pc$x[,2],
                     cohort = meta$cohort, group = meta$group)
    xl <- paste0("PC1 (", ve[1], "%)"); yl <- paste0("PC2 (", ve[2], "%)")
  } else {
    if (!requireNamespace("umap", quietly = TRUE)) {
      message("  umap not installed -- skipping ", file); return(invisible(NULL))
    }
    ## seed the embedding WITHOUT disturbing the modelling stream
    if (exists(".Random.seed", .GlobalEnv)) {
      .keep_seed <- get(".Random.seed", .GlobalEnv)
      on.exit(assign(".Random.seed", .keep_seed, envir = .GlobalEnv), add = TRUE)
    }
    set.seed(seed)
    um <- umap::umap(pc$x[, seq_len(min(30, ncol(pc$x)))],
                     n_neighbors = 15, min_dist = 0.3, metric = "euclidean")
    df <- data.frame(D1 = um$layout[,1], D2 = um$layout[,2],
                     cohort = meta$cohort, group = meta$group)
    xl <- "UMAP1"; yl <- "UMAP2"
  }
  p <- ggplot(df, aes(D1, D2, colour = cohort, shape = group)) +
    geom_point(size = 2.6, alpha = 0.9) +
    labs(title = title, x = xl, y = yl) + theme_proj(10)
  save_fig(p, file, w = 6.5, h = 5, dpi = 120)
}

plot_volcano <- function(df, lfc_col, p_col, padj_col, title, file) {
  d <- data.frame(logFC = df[[lfc_col]], pval = df[[p_col]], padj = df[[padj_col]])
  d <- d[is.finite(d$logFC) & !is.na(d$pval), ]
  d$sig <- !is.na(d$padj) & d$padj < FDR_CUT & abs(d$logFC) > LFC_CUT
  p <- ggplot(d, aes(logFC, -log10(pval), colour = sig)) +
    geom_point(alpha = 0.5, size = 1) +
    scale_colour_manual(values = c("grey70","firebrick"), guide = "none") +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed", linewidth = 0.3) +
    labs(title = title, x = "log2 fold-change (ATB vs LTBI)",
         y = expression(-log[10]~"(P)"),
         subtitle = paste0(sum(d$sig), " DE genes (FDR < ", FDR_CUT, ")")) +
    theme_proj(10)
  save_fig(p, file, w = 6, h = 5, dpi = 120)
}

plot_size_curve <- function(curve, ycol, sdcol, ylab, title, file,
                            hline = NA, hlabel = NULL, colour = COL_MAIN) {
  p <- ggplot(curve, aes(k, .data[[ycol]])) +
    geom_ribbon(aes(ymin = .data[[ycol]] - .data[[sdcol]],
                    ymax = .data[[ycol]] + .data[[sdcol]]),
                fill = colour, alpha = 0.15) +
    geom_line(colour = colour, linewidth = 0.8) +
    geom_point(colour = colour, size = 2) +
    scale_x_continuous(breaks = K_GRID) +
    labs(title = title, x = "panel size (genes)", y = ylab) + theme_proj()
  if (!is.na(hline)) {
    p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = COL_WARN)
    if (!is.null(hlabel))
      p <- p + annotate("text", x = 1, y = hline, label = hlabel,
                        hjust = 0, vjust = -0.6, size = 3, colour = COL_WARN)
  }
  save_fig(p, file)
}

plot_external_roc <- function(roc_obj, title, subtitle, file, colour = COL_ALT) {
  d <- data.frame(fpr = 1 - roc_obj$specificities, tpr = roc_obj$sensitivities)
  d <- d[order(d$fpr, d$tpr), ]
  p <- ggplot(d, aes(fpr, tpr)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey70") +
    geom_step(colour = colour, linewidth = 0.9, direction = "hv") +
    annotate("point", x = 1 - TPP_SPEC, y = TPP_SENS, shape = 8, size = 3.2,
             colour = COL_WARN) +
    annotate("text", x = 1 - TPP_SPEC + 0.04, y = TPP_SENS + 0.05,
             label = "WHO TPP target", hjust = 0, vjust = 0, size = 3, colour = COL_WARN) +
    scale_x_continuous(limits = c(0,1), expand = c(0,0)) +
    scale_y_continuous(limits = c(0,1), expand = c(0,0)) +
    labs(title = title, subtitle = subtitle, x = "1 - specificity", y = "sensitivity") +
    coord_equal(clip = "on") + theme_proj() +
    theme(panel.border = element_rect(colour = "grey80", fill = NA))
  save_fig(p, file, w = 6, h = 6)
}

plot_panel_genes <- function(Xstd, grp, title, file, ylab = "standardised expression") {
  d <- reshape2::melt(data.frame(Xstd, group = grp, check.names = FALSE),
                      id.vars = "group", variable.name = "gene", value.name = "z")
  p <- ggplot(d, aes(group, z, fill = group)) +
    geom_boxplot(alpha = 0.85, width = 0.6) +
    facet_wrap(~ gene, nrow = 1) +
    scale_fill_manual(values = PAL_GROUP, guide = "none") +
    labs(title = title, x = NULL, y = ylab) + theme_proj(10)
  save_fig(p, file, w = 8, h = 3.5)
}

## Degradation sweep on a FIXED external cohort with a FROZEN model.
## The model never sees corrupted data during training; only the incoming
## measurement is degraded, which is exactly the deployment failure mode.
degrade_external <- function(X_raw, y, model, scaler = NULL, reps = EXT_DEG_REPS,
                             rank_mode = FALSE) {
  gene_mean <- colMeans(X_raw)
  rows <- list()
  for (st in names(STRESS_GRID)) for (sv in STRESS_GRID[[st]]) {
    ## deterministic stresses need only one pass
    nrep <- if (st %in% c("noise","dropout")) reps else 1L
    for (r in seq_len(nrep)) {
      Xc <- apply_stress(X_raw, st, sv, gene_mean)
      Xs <- if (rank_mode) scale(rankcols(Xc)) else
        if (is.null(scaler)) scale(Xc) else apply_cohort_scaler(Xc, scaler$cohort, scaler$params)
      p  <- ridge_prob(model, Xs)
      rows[[length(rows)+1]] <- data.frame(
        stress = st, severity = sv, rep = r,
        auc = auc_of(y, p), sens = sens_at_spec(y, p))
    }
  }
  do.call(rbind, rows)
}

plot_external_degradation <- function(degr, title, subtitle, file) {
  ag <- aggregate(cbind(auc, sens) ~ stress + severity, degr,
                  function(v) c(m = mean(v), s = sd(v)))
  d <- data.frame(ag[,1:2], sens = ag$sens[,"m"], sens_sd = ag$sens[,"s"],
                  auc = ag$auc[,"m"])
  d$sens_sd[is.na(d$sens_sd)] <- 0
  d$stress_lab <- STRESS_LAB[d$stress]
  p <- ggplot(d, aes(severity, sens)) +
    geom_ribbon(aes(ymin = sens - sens_sd, ymax = sens + sens_sd),
                fill = COL_ALT, alpha = 0.15) +
    geom_line(colour = COL_ALT, linewidth = 0.8) +
    geom_point(colour = COL_ALT, size = 1.6) +
    geom_hline(yintercept = TPP_SENS, linetype = "dashed", colour = "grey30") +
    facet_wrap(~ stress_lab, scales = "free_x", nrow = 2) +
    labs(title = title, subtitle = subtitle,
         x = "degradation severity", y = "sensitivity @70% spec") +
    theme_proj()
  save_fig(p, file, w = 9, h = 6)
  d
}

message("Helpers loaded. Output root: ", normalizePath(ROOT, mustWork = FALSE))

## ===========================================================================
## 02  DATA ACQUISITION AND PER-COHORT QC
##     Three GEO series. India and (later) GSE37250 are loaded but SEALED --
##     nothing derived from them enters any filter, correction, threshold or
##     model until Sections 08 and 09.
## ===========================================================================

if (RUN[["acquisition"]]) {
  section("02", "Data acquisition and QC")
  GEO_DIR <- out("geo"); dir.create(GEO_DIR, showWarnings = FALSE)

  download_geo <- function(acc) {
    message("  ", acc, ": metadata")
    gse <- getGEO(acc, GSEMatrix = TRUE, getGPL = FALSE)[[1]]
    pd  <- Biobase::pData(gse)
    message("  ", acc, ": supplementary files")
    supp <- getGEOSuppFiles(acc, makeDirectory = TRUE, baseDir = GEO_DIR)
    list(pheno = pd, supp_paths = rownames(supp))
  }

  read_counts_file <- function(path) {
    if (!requireNamespace("readxl", quietly = TRUE)) install.packages("readxl")
    raw <- as.data.frame(readxl::read_excel(path), check.names = FALSE)
    annot_cols <- intersect(c("Genes","Gene_name","Gene_biotype"), colnames(raw))
    if (length(annot_cols)) {
      ids <- as.character(raw[["Genes"]]); biotype <- raw[["Gene_biotype"]]
      m <- as.matrix(raw[, !(colnames(raw) %in% annot_cols), drop = FALSE])
    } else {
      ids <- as.character(raw[[1]]); biotype <- NULL
      m <- as.matrix(raw[, -1, drop = FALSE])
    }
    num <- vapply(as.data.frame(m), function(cc)
      suppressWarnings(!any(is.na(as.numeric(as.character(cc))))), logical(1))
    m <- matrix(as.numeric(as.character(m[, num])), nrow = nrow(m),
                dimnames = list(NULL, colnames(m)[num]))
    ok <- !is.na(ids) & ids != ""
    m <- m[ok, , drop = FALSE]; ids <- ids[ok]
    if (anyDuplicated(ids)) m <- rowsum(m, group = ids) else rownames(m) <- ids
    ## protein-coding filter is unsupervised -> safe to apply up front
    if (!is.null(biotype)) {
      pc <- ids[biotype[ok] == "protein_coding"]
      m  <- m[rownames(m) %in% pc, , drop = FALSE]
    }
    storage.mode(m) <- "integer"; m
  }

  standardize_group <- function(pheno, cohort_label) {
    if (cohort_label == "India") {
      raw <- as.character(pheno$`condition:ch1`)
      grp <- rep(NA_character_, length(raw))
      grp[raw %in% c("TB","Active_TB","ATB","PTB")] <- "ATB"
      grp[grepl("LTBI|latent", raw, ignore.case = TRUE)] <- "LTBI"
    } else {
      raw <- as.character(pheno$`group:ch1`)
      grp <- rep(NA_character_, length(raw))
      grp[raw == "Active_TB"] <- "ATB"; grp[raw == "LTBI"] <- "LTBI"
      grp[raw == "Control"] <- "HC"
    }
    factor(grp, levels = c("ATB","LTBI","HC"))
  }

  build_cohort <- function(acc, cohort_label) {
    dl <- download_geo(acc)
    ## prefer the RAW counts supplement over any normalised file
    raw_path <- grep("raw", dl$supp_paths, ignore.case = TRUE, value = TRUE)[1]
    if (is.na(raw_path)) raw_path <- dl$supp_paths[1]
    counts <- read_counts_file(raw_path)
    key <- match(colnames(counts), dl$pheno$title)
    meta <- data.frame(
      sample_id = colnames(counts), gsm = rownames(dl$pheno)[key],
      cohort = cohort_label, group = standardize_group(dl$pheno, cohort_label)[key],
      outlier = if ("outlier:ch1" %in% colnames(dl$pheno))
        dl$pheno$`outlier:ch1`[key] else NA,
      stringsAsFactors = FALSE)
    stopifnot(!anyNA(meta$group), identical(colnames(counts), meta$sample_id))
    if (!all(is.na(meta$outlier))) {                # authors' own flags only
      drop <- which(meta$outlier == "Yes")
      if (length(drop)) { counts <- counts[, -drop]; meta <- meta[-drop, ] }
    }
    message("  ", cohort_label, ": ", ncol(counts), " samples, ", nrow(counts), " genes")
    list(counts = counts, meta = meta, supp = dl$supp_paths)
  }

  london  <- build_cohort("GSE107991", "London")
  southaf <- build_cohort("GSE107992", "SouthAfrica")
  india   <- build_cohort("GSE101705", "India")        # SEALED

  ## --- Table 1 -------------------------------------------------------------
  all_meta <- rbind(london$meta[, c("sample_id","cohort","group")],
                    southaf$meta[, c("sample_id","cohort","group")],
                    india$meta[,   c("sample_id","cohort","group")])
  all_meta$cohort <- factor(all_meta$cohort, levels = c("London","SouthAfrica","India"))
  all_meta$group  <- factor(all_meta$group,  levels = c("ATB","LTBI","HC"))

  libstats <- function(obj, name) {
    ls <- colSums(obj$counts)
    data.frame(cohort = name, n_samples = ncol(obj$counts), n_genes = nrow(obj$counts),
               median_libM = round(median(ls)/1e6, 1),
               min_libM = round(min(ls)/1e6, 1), max_libM = round(max(ls)/1e6, 1))
  }
  lib_tbl <- rbind(libstats(london,"London"), libstats(southaf,"SouthAfrica"),
                   libstats(india,"India"))
  comp <- as.data.frame.matrix(table(all_meta$cohort, all_meta$group))
  comp$Total <- rowSums(comp); comp <- cbind(Cohort = rownames(comp), comp)
  summary_tbl <- merge(comp, lib_tbl, by.x = "Cohort", by.y = "cohort")
  print(summary_tbl, row.names = FALSE)
  write.csv(summary_tbl, out("Table1_cohort_summary.csv"), row.names = FALSE)

  p_comp <- ggplot(all_meta, aes(cohort, fill = group)) +
    geom_bar(position = "dodge") +
    geom_text(stat = "count", aes(label = after_stat(count)),
              position = position_dodge(0.9), vjust = -0.3, size = 3) +
    labs(title = "Cohort composition", x = NULL, y = "samples", fill = NULL) + theme_proj()
  save_fig(p_comp, "02_cohort_composition.png", w = 6, h = 4)

  to_long <- function(counts, cohort) {
    mat <- cpm(counts, log = TRUE)
    data.frame(value = as.vector(mat),
               sample = rep(colnames(mat), each = nrow(mat)), cohort = cohort)
  }
  dens_df <- rbind(to_long(london$counts,"London"), to_long(southaf$counts,"SouthAfrica"),
                   to_long(india$counts,"India"))
  dens_df$cohort <- factor(dens_df$cohort, levels = c("London","SouthAfrica","India"))
  p_dens <- ggplot(dens_df, aes(value, group = sample, colour = cohort)) +
    geom_density(linewidth = 0.2, alpha = 0.3) +
    facet_wrap(~ cohort, nrow = 1, scales = "free_x") +
    labs(title = "Per-sample expression density (per-cohort scale)",
         x = "log2 CPM", y = "density") +
    theme_proj(10) + theme(legend.position = "none")
  save_fig(p_dens, "02_density_by_cohort.png", w = 9, h = 3.5)

  qc_cohort <- function(obj, name) {
    cnts <- obj$counts
    df <- data.frame(sample = colnames(cnts), libsize = colSums(cnts),
                     n_detected = colSums(cnts > 0), group = obj$meta$group)
    p <- ggplot(df, aes(reorder(sample, libsize), libsize, fill = group)) +
      geom_col() + coord_flip() +
      labs(title = paste0(name, ": library size"), x = NULL, y = "total counts") +
      theme_proj(9)
    save_fig(p, paste0("02_qc_libsize_", name, ".png"), w = 6, h = 5, dpi = 120)
    message("  ", name, ": median lib ", format(median(df$libsize), big.mark = ","),
            " | median genes detected ", median(df$n_detected))
    df
  }
  qc <- lapply(list(London = london, SouthAfrica = southaf, India = india),
               function(o) qc_cohort(o, unique(o$meta$cohort)))

  ## --- density-outlier interrogation ---------------------------------------
  ## A visually odd sample is only a problem if it is also poorly correlated
  ## with its own cohort. Depth and complexity alone are not grounds to drop.
  cor_mat  <- cor(cpm(southaf$counts, log = TRUE), method = "spearman")
  mean_cor <- (rowSums(cor_mat) - 1) / (ncol(cor_mat) - 1)
  cat("\nLowest intra-cohort mean Spearman correlation (SouthAfrica):\n")
  print(round(sort(mean_cor)[1:3], 3))
  cat("(> ~0.9 means a depth/complexity effect, not a quality failure.)\n")

  save_ckpt(list(london = london, southaf = southaf, india = india,
                 all_meta = all_meta, summary_tbl = summary_tbl, qc = qc,
                 mean_cor_sa = mean_cor), "s02_cohorts")
}

## ===========================================================================
## 03  INTEGRATION
##     Reconcile identifiers, merge the discovery cohorts, verify batch is not
##     confounded with label, then ComBat -- FOR DISPLAY ONLY.
##
##     ComBat is fitted with mod = ~group, i.e. it USES THE LABELS. That is
##     exactly why it can never sit inside a cross-validation fold, and why
##     nothing downstream of the PCA/UMAP figures touches its output. The
##     leakage-safe substitute is the per-cohort standardiser, applied inside
##     folds in Section 05 and to external cohorts in Sections 08-09.
## ===========================================================================

if (RUN[["integration"]]) {
  section("03", "Integration: identifiers, merge, ComBat (display only)")
  s02 <- load_ckpt("s02_cohorts")
  london <- s02$london; southaf <- s02$southaf; india <- s02$india

  ## --- symbol -> Ensembl dictionary ---------------------------------------
  ## MUST be the RAW counts file. GSE107991 also ships an edgeR-normalised
  ## file that has already been gene-filtered, and list.files() returns
  ## alphabetical order, so a looser pattern silently picks "edgeR_normalized"
  ## over "Raw_counts". That shrinks the dictionary, so fewer India symbols
  ## map, so the three-cohort intersection collapses -- and every downstream
  ## count changes without anything erroring.
  berry_file <- list.files(out("geo"), pattern = "Raw.*Berry_London.*xlsx$",
                           recursive = TRUE, full.names = TRUE, ignore.case = TRUE)[1]
  if (is.na(berry_file))
    stop("Raw Berry London annotation file not found under ", out("geo"))
  message("  Annotation dictionary from: ", basename(berry_file))
  berry_annot <- as.data.frame(readxl::read_excel(berry_file),
                               check.names = FALSE)[, c("Genes","Gene_name")]
  berry_annot <- berry_annot[!is.na(berry_annot$Gene_name) &
                               berry_annot$Gene_name != "" &
                               !duplicated(berry_annot$Gene_name), ]
  sym2ens <- setNames(berry_annot$Genes, berry_annot$Gene_name)

  india_ens <- sym2ens[rownames(india$counts)]
  keep_i <- !is.na(india_ens) & !duplicated(india_ens)
  india$counts <- india$counts[keep_i, ]
  rownames(india$counts) <- india_ens[keep_i]
  message("  India remapped: ", sum(keep_i), " of ", length(keep_i),
          " symbols matched (", round(100*mean(keep_i)), "%)")

  ## NOTE for the methods section: the common-gene space is an intersection
  ## across all three cohorts, INCLUDING the sealed validation set. Only its
  ## row names are used -- no expression value and no label. This is stated
  ## explicitly because a careful reader will notice it.
  common_genes <- Reduce(intersect, list(rownames(london$counts),
                                         rownames(southaf$counts),
                                         rownames(india$counts)))
  message("  Common genes across all three cohorts: ", length(common_genes))

  disc_counts <- cbind(london$counts[common_genes, ], southaf$counts[common_genes, ])
  disc_meta   <- rbind(london$meta, southaf$meta)
  disc_meta$cohort <- factor(disc_meta$cohort)
  disc_meta$group  <- factor(disc_meta$group, levels = c("LTBI","ATB","HC"))
  stopifnot(identical(colnames(disc_counts), disc_meta$sample_id))

  val_counts <- india$counts[common_genes, ]     # SEALED
  val_meta   <- india$meta

  ## --- confounding gate ----------------------------------------------------
  cat("\nDiscovery design (cohort x group):\n")
  design_tab <- with(disc_meta, table(cohort, group)); print(design_tab)
  stopifnot(all(design_tab[, c("ATB","LTBI")] > 0))
  message("  Batch is not confounded with label -- ComBat is admissible.")

  ## --- restrict to ATB vs LTBI, and filter --------------------------------
  ## Ordering is controlled by FILTER_ON_ALL_SAMPLES -- see the note at the top.
  ## The two orderings give genuinely different gene sets because filterByExpr
  ## derives its sample-count threshold from the smallest group present.
  keep_samp  <- disc_meta$group %in% c("ATB","LTBI")
  disc_meta2 <- droplevels(disc_meta[keep_samp, ])
  disc_meta2$group <- relevel(factor(disc_meta2$group), ref = "LTBI")
  rownames(disc_meta2) <- disc_meta2$sample_id

  if (FILTER_ON_ALL_SAMPLES) {
    ## filter and TMM estimated on all 86 samples (HC included), then subset --
    ## this is what 01_DE.R does, and what the write-up documents
    dge_all <- DGEList(counts = disc_counts, samples = disc_meta)
    keep    <- filterByExpr(dge_all, group = disc_meta$group)
    dge_all <- calcNormFactors(dge_all[keep, , keep.lib.sizes = FALSE], method = "TMM")
    logCPM  <- cpm(dge_all, log = TRUE, prior.count = 2)[, keep_samp]
    message("  filterByExpr on all ", ncol(disc_counts), " samples (groups: ",
            paste(names(table(disc_meta$group)), table(disc_meta$group),
                  sep = "=", collapse = ", "), ")")
  } else {
    ## filter and TMM estimated on the 75 modelling samples only ------------
    dge_sub <- DGEList(counts = disc_counts[, keep_samp], samples = disc_meta2)
    keep    <- filterByExpr(dge_sub, group = disc_meta2$group)
    dge_sub <- calcNormFactors(dge_sub[keep, , keep.lib.sizes = FALSE], method = "TMM")
    logCPM  <- cpm(dge_sub, log = TRUE, prior.count = 2)
    message("  filterByExpr on ", sum(keep_samp), " modelling samples only")
  }
  disc_counts2 <- disc_counts[keep, keep_samp]
  message("  Genes kept after filterByExpr: ", sum(keep))
  message("  Discovery set for modelling: ", ncol(disc_counts2), " samples (ATB vs LTBI)")

  ## --- integration figures (ComBat used here and nowhere else) ------------
  mod_combat    <- model.matrix(~ group, data = disc_meta2)
  logCPM_combat <- ComBat(dat = logCPM, batch = disc_meta2$cohort, mod = mod_combat)
  plot_embedding(logCPM,        disc_meta2, "PCA before ComBat",  "03_pca_before_combat.png",  "pca")
  plot_embedding(logCPM_combat, disc_meta2, "PCA after ComBat",   "03_pca_after_combat.png",   "pca")
  plot_embedding(logCPM,        disc_meta2, "UMAP before ComBat", "03_umap_before_combat.png", "umap")
  plot_embedding(logCPM_combat, disc_meta2, "UMAP after ComBat",  "03_umap_after_combat.png",  "umap")

  ## benchmark gene IDs, resolved once and carried forward
  bench_ens   <- unname(sym2ens[BENCH_SYMBOLS]);   bench_ens   <- bench_ens[!is.na(bench_ens)]
  sweeney_ens <- unname(sym2ens[SWEENEY_SYMBOLS]); sweeney_ens <- sweeney_ens[!is.na(sweeney_ens)]
  message("  Benchmark genes resolved: ", length(bench_ens), "/", length(BENCH_SYMBOLS),
          " | Sweeney: ", length(sweeney_ens), "/3")

  save_ckpt(list(disc_counts2 = disc_counts2, disc_meta2 = disc_meta2,
                 logCPM = logCPM, logCPM_combat = logCPM_combat,
                 val_counts = val_counts, val_meta = val_meta,
                 sym2ens = sym2ens, common_genes = common_genes,
                 bench_ens = bench_ens, sweeney_ens = sweeney_ens,
                 design_tab = design_tab), "s03_integrated")
}

## ===========================================================================
## 04  DESCRIPTIVE DIFFERENTIAL EXPRESSION  -- FIGURES ONLY
##
##     This runs limma / edgeR / DESeq2 once on the full discovery set purely
##     to produce volcano plots, the method-agreement figure, and the per-gene
##     statistics that Section 07's abundance-bias plot needs.
##
##     IT DEFINES NOTHING. No candidate pool leaves this section; nothing in
##     Section 05 reads its output. The real DE happens inside each training
##     fold. Set RUN["descriptive_de"] <- FALSE and the pipeline is unaffected
##     apart from losing those figures.
## ===========================================================================

if (RUN[["descriptive_de"]]) {
  section("04", "Descriptive DE (figures only -- feeds nothing)")
  s03 <- load_ckpt("s03_integrated")
  cnt <- s03$disc_counts2; met <- s03$disc_meta2

  design <- model.matrix(~ cohort + group, data = met)
  dge2   <- calcNormFactors(DGEList(counts = cnt), method = "TMM")

  png(fig("04_voom_mean_variance.png"), width = 700, height = 500)
  v <- voom(dge2, design, plot = TRUE); dev.off()
  tt_limma <- topTable(eBayes(lmFit(v, design)), coef = "groupATB",
                       number = Inf, sort.by = "none")
  de_limma <- rownames(tt_limma)[tt_limma$adj.P.Val < FDR_CUT &
                                   abs(tt_limma$logFC) > LFC_CUT]

  dge_disp <- estimateDisp(dge2, design)   # NOT named `y` -- that shadows labels
  tt_edger <- topTags(glmQLFTest(glmQLFit(dge_disp, design), coef = "groupATB"),
                      n = Inf)$table
  de_edger <- rownames(tt_edger)[tt_edger$FDR < FDR_CUT & abs(tt_edger$logFC) > LFC_CUT]

  dds <- DESeq(DESeqDataSetFromMatrix(cnt, met, ~ cohort + group))
  res_deseq <- as.data.frame(results(dds, name = "group_ATB_vs_LTBI"))
  de_deseq  <- rownames(res_deseq)[which(res_deseq$padj < FDR_CUT &
                                           abs(res_deseq$log2FoldChange) > LFC_CUT)]

  message("  DE genes -- limma: ", length(de_limma), " | edgeR: ", length(de_edger),
          " | DESeq2: ", length(de_deseq))

  plot_volcano(tt_limma,  "logFC", "P.Value", "adj.P.Val", "limma-voom", "04_volcano_limma.png")
  plot_volcano(tt_edger,  "logFC", "PValue",  "FDR",       "edgeR QL",   "04_volcano_edger.png")
  plot_volcano(res_deseq, "log2FoldChange", "pvalue", "padj", "DESeq2",  "04_volcano_deseq.png")

  sets <- list(limma = de_limma, edgeR = de_edger, DESeq2 = de_deseq)
  all_de <- unique(unlist(sets))
  votes <- rowSums(sapply(sets, function(s) all_de %in% s))
  cat("\nDE method agreement (of", length(all_de), "union genes):\n"); print(table(votes))
  message("  3/3 intersection: ", sum(votes == 3), " | >=2/3: ", sum(votes >= 2))
  cat("  (Descriptive only -- the nested loop rebuilds this per fold.)\n")

  if (requireNamespace("ggVennDiagram", quietly = TRUE)) {
    p_venn <- ggVennDiagram::ggVennDiagram(sets, label = "count", edge_size = 0.3) +
      scale_fill_gradient(low = "#F1F4F5", high = COL_MAIN) +
      labs(title = paste0("DE overlap (FDR<", FDR_CUT, ", |log2FC|>", LFC_CUT, ")")) +
      theme(legend.position = "none")
    save_fig(p_venn, "04_de_venn.png", w = 7, h = 6)
  } else message("  install.packages('ggVennDiagram') for the Venn diagram")

  if (requireNamespace("UpSetR", quietly = TRUE)) {
    png(fig("04_de_upset.png"), width = 1600, height = 1000, res = 180)
    print(UpSetR::upset(UpSetR::fromList(sets), order.by = "freq", text.scale = 1.3,
                        main.bar.color = COL_MAIN, sets.bar.color = "#50808E"))
    dev.off()
  } else message("  install.packages('UpSetR') for the UpSet plot")

  memb <- data.frame(gene = all_de, symbol = ens2sym(all_de),
                     limma = all_de %in% de_limma, edgeR = all_de %in% de_edger,
                     DESeq2 = all_de %in% de_deseq, n_methods = votes)
  write.csv(memb, out("04_DE_method_membership.csv"), row.names = FALSE)
  write.csv(tt_limma, out("04_DE_limma_full.csv"))

  save_ckpt(list(de_tables = list(limma = tt_limma, edger = tt_edger, deseq = res_deseq),
                 de_sets = sets, membership = memb), "s04_descriptive_de")
}

## ===========================================================================
## 05  FULLY NESTED CROSS-VALIDATION  -- the spine of this pipeline
##
##     Inside every training split, from raw counts:
##       filterByExpr -> TMM -> edgeR QL DE -> candidate pool -> per-cohort
##       scaler -> elastic-net stability selection -> ridge classifiers
##       -> score the held-out fold, clean and degraded
##
##     WHAT CHANGED, AND WHY
##     ---------------------------------------------------------------------
##     Panel size is NO LONGER chosen by an inner CV. That design was tried and
##     it does not work at this sample size: the inner CV inherits its candidate
##     pool from the outer fold, so inner-test samples helped choose the genes
##     they were then scored on, and inner performance saturated above 0.99
##     AUROC at EVERY size. It could not discriminate, so the k floor ended up
##     making the decision under the appearance of a data-driven rule.
##
##     Size is now read off the OUTER held-out curves by a rule declared in
##     advance (SIZE_RULE below). Those folds have no such inheritance and do
##     separate the sizes cleanly. This is mildly optimistic for the SIZE choice
##     alone -- far smaller than gene-selection optimism, and stated plainly
##     rather than hidden inside a nesting level that was not working.
##     It also removes 5 stability-selection calls per fold (~1/3 of runtime).
##
##     REDUNDANCY-AWARE PANELS
##     ---------------------------------------------------------------------
##     Ranking genes by cross-fold frequency alone produced STAT1/GBP1/GBP5 at
##     pairwise r = 0.97-0.99 and PC1 = 98.6% of variance: one interferon axis
##     measured three times. Such a panel has no fallback when a probe fails or
##     when that axis behaves differently in a new population. Panels are
##     therefore also built with a correlation cap, and both variants are
##     carried into external validation so the difference can be measured.
## ===========================================================================

if (RUN[["nested"]]) {
  section("05", "Fully nested CV: DE and selection inside every fold")
  s03 <- load_ckpt("s03_integrated")

  ## RAW COUNTS, not Section 03's log-CPM -- the latter carries a full-data
  ## gene filter and TMM factors, which is precisely the leak being removed.
  counts <- s03$disc_counts2; meta <- s03$disc_meta2
  y      <- factor(meta$group, levels = c("LTBI","ATB"))
  cohort <- factor(meta$cohort)
  BENCH  <- s03$bench_ens; SWEENEY <- s03$sweeney_ens
  n      <- ncol(counts)

  de_pool_train <- function(cnt_tr, y_tr, coh_tr) {
    d    <- DGEList(cnt_tr)
    keep <- filterByExpr(d, group = y_tr)
    ## [.DGEList takes (object, i, j, keep.lib.sizes) -- there is no `drop` arg
    d    <- calcNormFactors(d[keep, , keep.lib.sizes = FALSE])
    des  <- model.matrix(~ droplevels(coh_tr) + y_tr)
    d    <- estimateDisp(d, des)
    tt   <- topTags(glmQLFTest(glmQLFit(d, des), coef = ncol(des)), n = Inf)$table
    pool <- rownames(tt)[tt$FDR < FDR_CUT & abs(tt$logFC) > LFC_CUT]
    list(pool = union(pool, intersect(BENCH, rownames(d))),
         logcpm = cpm(d, log = TRUE, prior.count = 1))
  }
  logcpm_test <- function(cnt_te, genes)
    cpm(calcNormFactors(DGEList(cnt_te[genes, , drop = FALSE])),
        log = TRUE, prior.count = 1)

  curve_rows <- list(); degr_rows <- list(); draw_rows <- list()
  pool_rows  <- list(); gene_hits <- list(); sweeney_rows <- list()

  t0 <- Sys.time()
  for (rep_i in seq_len(N_REPEATS)) {
    folds <- make_folds(y, N_FOLDS)
    oof         <- matrix(NA_real_, n, length(K_GRID))
    oof_sweeney <- rep(NA_real_, n)
    oof_degr    <- list()

    for (f in seq_len(N_FOLDS)) {
      te <- which(folds == f); tr <- which(folds != f)
      if (length(unique(y[tr])) < 2) next

      ## (a) DE on TRAIN ONLY
      de <- de_pool_train(counts[, tr, drop = FALSE], y[tr], cohort[tr])
      pool <- de$pool
      if (length(pool) < max(K_GRID)) { message("  fold ", f, ": pool too small"); next }
      pool_rows[[length(pool_rows)+1]] <-
        data.frame(repeat_i = rep_i, fold = f, pool_size = length(pool))

      ## (b) features + per-cohort scaler, both fitted on TRAIN
      Xtr_raw <- t(de$logcpm[pool, , drop = FALSE])
      Xte_raw <- t(logcpm_test(counts[, te, drop = FALSE], pool))
      sc  <- fit_cohort_scaler(Xtr_raw, cohort[tr])
      Xtr <- apply_cohort_scaler(Xtr_raw, cohort[tr], sc)
      Xte <- apply_cohort_scaler(Xte_raw, cohort[te], sc)

      ## (c) stability selection on TRAIN
      ranked <- names(stability_rank(Xtr, y[tr]))

      ## (d) score every size on the held-out fold, clean and degraded
      for (ki in seq_along(K_GRID)) {
        k <- K_GRID[ki]
        g <- ranked[seq_len(min(k, length(ranked)))]
        m <- ridge_fit(Xtr, y[tr], g)
        oof[te, ki] <- ridge_prob(m, Xte)
        gene_hits[[length(gene_hits)+1]] <-
          data.frame(repeat_i = rep_i, fold = f, k = k, gene = g)

        if (NESTED_DEGRADE) {
          sc_g  <- subset_scaler(sc, g)
          mu_tr <- colMeans(Xtr_raw[, g, drop = FALSE])
          for (st in names(STRESS_GRID)) for (sev in STRESS_GRID[[st]]) {
            ## stochastic stresses get DEG_REPS independent realisations;
            ## deterministic ones are identical every time, so one suffices
            nrep <- if (is_stochastic(st)) DEG_REPS else 1L
            for (r in seq_len(nrep)) {
              Xc  <- apply_stress(Xte_raw[, g, drop = FALSE], st, sev, mu_tr)
              Xc  <- apply_cohort_scaler(Xc, cohort[te], sc_g)
              key <- paste(st, sev, k, r, sep = "|")
              if (is.null(oof_degr[[key]])) oof_degr[[key]] <- rep(NA_real_, n)
              oof_degr[[key]][te] <- ridge_prob(m, Xc)
            }
          }
          if (REPORT_COMBINED) {
            ## combined includes noise and dropout, so it is stochastic too
            for (r in seq_len(DEG_REPS)) {
              Xc  <- apply_combined(Xte_raw[, g, drop = FALSE], OP_POINT, mu_tr)
              Xc  <- apply_cohort_scaler(Xc, cohort[te], sc_g)
              key <- paste("combined", 1, k, r, sep = "|")
              if (is.null(oof_degr[[key]])) oof_degr[[key]] <- rep(NA_real_, n)
              oof_degr[[key]][te] <- ridge_prob(m, Xc)
            }
          }
        }
      }

      ## Sweeney 3-gene benchmark, same protocol, same fold
      sw <- intersect(SWEENEY, colnames(Xtr))
      if (length(sw) >= 2)
        oof_sweeney[te] <- ridge_prob(ridge_fit(Xtr, y[tr], sw), Xte)

      message(sprintf("  rep %2d fold %d | pool %4d genes", rep_i, f, length(pool)))
    }

    ## metrics from OOF predictions POOLED across folds within this repeat
    for (ki in seq_along(K_GRID)) {
      ok <- !is.na(oof[, ki]); if (sum(ok) < 10) next
      curve_rows[[length(curve_rows)+1]] <- data.frame(
        repeat_i = rep_i, k = K_GRID[ki],
        auc = auc_of(y[ok], oof[ok, ki]), sens = sens_at_spec(y[ok], oof[ok, ki]))
    }
    if (NESTED_DEGRADE) {
      ## one metric per REALISATION, then averaged within the repeat. Averaging
      ## the metrics (not the predictions) keeps each realisation an honest
      ## independent draw; averaging predictions first would cancel the noise
      ## artificially and overstate robustness.
      dd <- do.call(rbind, lapply(names(oof_degr), function(key) {
        v <- oof_degr[[key]]; ok <- !is.na(v); if (sum(ok) < 10) return(NULL)
        kp <- strsplit(key, "|", fixed = TRUE)[[1]]
        data.frame(stress = kp[1], severity = as.numeric(kp[2]),
                   k = as.integer(kp[3]), rep_deg = as.integer(kp[4]),
                   auc = auc_of(y[ok], v[ok]), sens = sens_at_spec(y[ok], v[ok]))
      }))
      if (!is.null(dd)) {
        dm <- aggregate(cbind(auc, sens) ~ stress + severity + k, dd, mean)
        dm$repeat_i <- rep_i
        degr_rows[[length(degr_rows)+1]] <- dm
        dd$repeat_i <- rep_i
        draw_rows[[length(draw_rows)+1]] <- dd
      }
    }
    ok <- !is.na(oof_sweeney)
    if (sum(ok) > 10) sweeney_rows[[length(sweeney_rows)+1]] <- data.frame(
      repeat_i = rep_i, auc = auc_of(y[ok], oof_sweeney[ok]),
      sens = sens_at_spec(y[ok], oof_sweeney[ok]))
  }
  message("  elapsed: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")

  ## --- 1. size-performance curve -------------------------------------------
  curve_raw <- do.call(rbind, curve_rows)
  pools <- do.call(rbind, pool_rows); hits <- do.call(rbind, gene_hits)
  ag <- aggregate(cbind(auc, sens) ~ k, curve_raw, function(v) c(m = mean(v), s = sd(v)))
  curve <- data.frame(k = ag$k, auc_mean = ag$auc[,"m"], auc_sd = ag$auc[,"s"],
                      sens_mean = ag$sens[,"m"], sens_sd = ag$sens[,"s"])
  cat("\n===== Fully nested size-performance curve (held-out folds) =====\n")
  print(curve, row.names = FALSE)
  write.csv(curve, out("05_nested_size_curve.csv"), row.names = FALSE)

  sweeney_df <- if (length(sweeney_rows)) do.call(rbind, sweeney_rows) else NULL
  sw_auc <- if (!is.null(sweeney_df)) mean(sweeney_df$auc) else NA
  if (!is.na(sw_auc)) cat(sprintf("Sweeney 3-gene benchmark, same protocol: AUROC %.3f\n", sw_auc))

  plot_size_curve(curve, "auc_mean", "auc_sd", "AUROC (ATB vs LTBI)",
                  "Fully nested CV: DE and selection inside every fold",
                  "05_nested_auc_vs_size.png", hline = sw_auc, hlabel = "Sweeney 3-gene")
  plot_size_curve(curve, "sens_mean", "sens_sd",
                  paste0("sensitivity @ ", TPP_SPEC*100, "% spec"),
                  "Sensitivity at TPP specificity vs panel size",
                  "05_nested_sens_vs_size.png",
                  hline = TPP_SENS, hlabel = "WHO TPP (>=90% sens)")

  ## --- 2. robustness vs size, from HELD-OUT folds --------------------------
  degr <- if (NESTED_DEGRADE) do.call(rbind, degr_rows) else NULL
  rob_k <- NULL; wc_out <- NULL
  if (!is.null(degr)) {
    degr_sep <- degr[degr$stress != "combined", ]
    rob_k <- aggregate(sens ~ k, degr_sep, mean); colnames(rob_k)[2] <- "robustness_score"
    rob_k <- merge(rob_k, curve[, c("k","sens_mean")], by = "k")
    rob_k$retained <- rob_k$robustness_score / rob_k$sens_mean

    ## worst case across the four SEPARATE stresses at the operating point.
    ## Computed PER REPEAT first, so the curve carries a genuine run-to-run
    ## standard error -- without which the size rule cannot tell a real turning
    ## point from a spike in a noisy curve.
    op_rows <- do.call(rbind, lapply(names(OP_POINT), function(st)
      degr_sep[degr_sep$stress == st &
               abs(degr_sep$severity - OP_POINT[[st]]) < 1e-9, ]))
    wc_rep <- aggregate(sens ~ repeat_i + k, op_rows, min)   # worst stress, per repeat
    wc_out <- aggregate(sens ~ k, wc_rep, function(v)
      c(m = mean(v), s = sd(v), se = sd(v)/sqrt(length(v))))
    wc_out <- data.frame(k = wc_out$k,
                         worst_case_sens = wc_out$sens[,"m"],
                         worst_case_sd   = wc_out$sens[,"s"],
                         worst_case_se   = wc_out$sens[,"se"])
    ## which stress produced the worst case, most often across repeats
    ob <- op_rows[order(op_rows$repeat_i, op_rows$k, op_rows$sens), ]
    ob <- ob[!duplicated(ob[, c("repeat_i","k")]), c("k","stress")]
    wc_bind <- aggregate(stress ~ k, ob, function(v) names(which.max(table(v))))
    colnames(wc_bind)[2] <- "binding_stress"
    rob_k <- merge(merge(rob_k, wc_out, by = "k"), wc_bind, by = "k")

    if (REPORT_COMBINED && any(degr$stress == "combined")) {
      cb <- aggregate(sens ~ k, degr[degr$stress == "combined", ], mean)
      colnames(cb)[2] <- "combined_sens"
      rob_k <- merge(rob_k, cb, by = "k", all.x = TRUE)
    }
    cat("\n===== Robustness vs panel size (held-out folds) =====\n")
    cat("worst_case_sens = worst of the four stresses at the operating point\n")
    cat("binding_stress  = which failure mode produced that worst case\n\n")
    print(round(rob_k[, sapply(rob_k, is.numeric)], 4), row.names = FALSE)
    print(rob_k[, c("k","binding_stress")], row.names = FALSE)
    write.csv(rob_k, out("05_robustness_by_size.csv"), row.names = FALSE)

    p_rob <- ggplot(rob_k, aes(k, worst_case_sens)) +
      geom_ribbon(aes(ymin = worst_case_sens - worst_case_se,
                      ymax = worst_case_sens + worst_case_se),
                  fill = COL_ALT, alpha = 0.18) +
      geom_line(aes(y = sens_mean), colour = COL_MAIN, linewidth = 0.6, linetype = "dashed") +
      geom_line(colour = COL_ALT, linewidth = 0.9) + geom_point(colour = COL_ALT, size = 2) +
      geom_hline(yintercept = TPP_SENS, linetype = "dotted", colour = COL_WARN) +
      scale_x_continuous(breaks = K_GRID) +
      labs(title = "Worst-case robustness vs panel size (held-out folds)",
           subtitle = paste0("red = worst of four stresses at the operating point, +/- 1 SE over ",
                             N_REPEATS, " repeats x ", DEG_REPS,
                             " realisations; teal dashed = clean; dotted = WHO TPP"),
           x = "panel size (genes)", y = "sensitivity @70% spec") + theme_proj()
    save_fig(p_rob, "05_robustness_vs_size.png", w = 8, h = 5)

    degr$stress_lab <- STRESS_LAB[degr$stress]
    by_ks <- aggregate(sens ~ k + stress_lab, degr, mean)
    p_rob2 <- ggplot(by_ks, aes(k, sens, colour = stress_lab)) +
      geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
      geom_hline(yintercept = TPP_SENS, linetype = "dotted", colour = "grey30") +
      scale_x_continuous(breaks = K_GRID) +
      labs(title = "Which failure mode punishes small panels most?",
           x = "panel size (genes)", y = "sensitivity @70% spec", colour = NULL) +
      theme_proj() + theme(legend.position = "top")
    save_fig(p_rob2, "05_robustness_by_stress.png", w = 9, h = 5)
    write.csv(by_ks, out("05_robustness_by_stress.csv"), row.names = FALSE)
  }

  ## --- 3. THE SIZE RULE, declared in advance -------------------------------
  ## "Smallest k whose held-out worst-case degraded sensitivity clears the WHO
  ## TPP at the operating point." Applied to discovery data ONLY. No external
  ## cohort is consulted -- if it were, the size choice would spend the
  ## validation set and it would stop being external.
  if (!is.null(wc_out)) {
    ## Naive rule: point estimate clears the TPP. Vulnerable to a noise spike --
    ## with one realisation per fold the curve wobbles by several points, and
    ## "smallest k that clears" then rewards whichever size got lucky.
    naive_pass <- wc_out$k[wc_out$worst_case_sens >= TPP_SENS]
    K_NAIVE <- if (length(naive_pass)) min(naive_pass) else
      wc_out$k[which.max(wc_out$worst_case_sens)]

    ## Conservative rule (used): the LOWER end of the uncertainty band must
    ## clear the TPP, so a size qualifies only if it beats the bar by more than
    ## the curve's own run-to-run wobble.
    wc_out$lower <- wc_out$worst_case_sens - SIZE_RULE_SE * wc_out$worst_case_se
    passing <- wc_out$k[wc_out$lower >= TPP_SENS]
    K_STAR <- if (length(passing)) min(passing) else
      wc_out$k[which.max(wc_out$lower)]

    cat("\n=========  PANEL SIZE (declared rule)  =========\n")
    cat(sprintf("Rule: smallest k whose worst-case degraded sensitivity clears %.2f\n",
                TPP_SENS))
    cat(sprintf("      by at least %g SE, on held-out folds, discovery data only.\n",
                SIZE_RULE_SE))
    print(round(wc_out, 4), row.names = FALSE)
    cat(sprintf("\nNaive rule (point estimate)      -> k = %d\n", K_NAIVE))
    if (length(passing)) {
      cat(sprintf("Sizes clearing by %g SE: %s\n", SIZE_RULE_SE,
                  paste(passing, collapse = ", ")))
      cat(sprintf("CONSERVATIVE rule (used), K_STAR = %d\n", K_STAR))
    } else {
      cat("NO size clears the TPP by that margin. Falling back to the best lower bound.\n")
      cat(sprintf("K_STAR = %d\n", K_STAR))
    }
    if (K_NAIVE != K_STAR)
      cat("  The two rules disagree -- the naive choice sits on a spike that the\n",
          "  uncertainty band does not support. Report both.\n")

    ## how noisy is the curve? if worst_case_se is large relative to the
    ## differences between sizes, no rule can pick a size reliably
    cat(sprintf("\nCurve noise: median SE across sizes = %.4f, spread of the curve = %.4f\n",
                median(wc_out$worst_case_se),
                diff(range(wc_out$worst_case_sens))))
    if (median(wc_out$worst_case_se) > 0.3 * diff(range(wc_out$worst_case_sens)))
      cat("  WARNING: run-to-run noise is large relative to the size effect.\n",
          "  Raise DEG_REPS or N_REPEATS before defending any particular k.\n")
  } else {
    K_STAR <- max(min(K_GRID[curve$auc_mean >= max(curve$auc_mean) - 0.01]), 3)
    cat(sprintf("\nNo degradation data; K_STAR from the clean curve = %d\n", K_STAR))
  }

  ## --- 4. cross-fold gene frequency and combination structure --------------
  n_folds_run <- nrow(unique(hits[, c("repeat_i","fold")]))
  cat(sprintf("\nCandidate pool per fold: median %d genes (range %d-%d), over %d folds\n",
              as.integer(round(median(pools$pool_size))),
              min(pools$pool_size), max(pools$pool_size), n_folds_run))

  set_key <- function(g) paste(sort(g), collapse = "|")
  sets_at_k <- function(kk) {
    h <- hits[hits$k == kk, ]
    tapply(h$gene, paste(h$repeat_i, h$fold, sep = "_"), set_key)
  }
  freq_at_k <- function(kk)
    sort(table(hits$gene[hits$k == kk]) / n_folds_run, decreasing = TRUE)

  freq_ref <- freq_at_k(K_STAR)
  freq_df <- data.frame(gene = names(freq_ref), symbol = ens2sym(names(freq_ref)),
                        freq = as.numeric(freq_ref))
  write.csv(freq_df, out("05_crossfold_gene_frequency.csv"), row.names = FALSE)

  st_tab <- sort(table(sets_at_k(K_STAR)), decreasing = TRUE)
  combo_df <- data.frame(
    rank = seq_along(st_tab), n_folds = as.integer(st_tab),
    freq = as.numeric(st_tab) / n_folds_run,
    panel = vapply(names(st_tab), function(s)
      paste(ens2sym(strsplit(s, "|", fixed = TRUE)[[1]]), collapse = ", "),
      character(1)), row.names = NULL)
  cat(sprintf("\n%d distinct gene combinations at k = %d across %d folds\n",
              nrow(combo_df), K_STAR, n_folds_run))
  print(head(combo_df, 8), row.names = FALSE)
  write.csv(combo_df, out("05_combination_frequency.csv"), row.names = FALSE)

  ## --- 5. PANEL CONSTRUCTION: marginal, modal, and redundancy-capped -------
  ## The correlation matrix is computed on discovery expression WITHOUT labels,
  ## so capping is an unsupervised structural constraint, not a second round of
  ## supervised selection.
  ever <- unique(hits$gene)
  Xd_all <- t(s03$logCPM)[, intersect(ever, rownames(s03$logCPM)), drop = FALSE]
  Xd_std <- apply_cohort_scaler(Xd_all, cohort, fit_cohort_scaler(Xd_all, cohort))
  CORMAT <- cor(Xd_std)

  panel_marginal <- function(kk, rank_k = kk) {
    fr <- freq_at_k(rank_k); names(fr)[seq_len(min(kk, length(fr)))]
  }
  panel_modal <- function(kk) {
    tb <- sort(table(sets_at_k(kk)), decreasing = TRUE)
    strsplit(names(tb)[1], "|", fixed = TRUE)[[1]]
  }
  ## Greedy walk down the frequency ranking, skipping any gene too correlated
  ## with one already chosen. Breaks the "one module measured k times" failure:
  ## it forces the panel to span distinct co-expression axes, which is where
  ## genuine redundancy against probe failure comes from.
  panel_capped <- function(kk, cap = CORR_CAP, rank_k = kk) {
    fr <- names(freq_at_k(rank_k))
    fr <- intersect(fr, colnames(CORMAT))
    chosen <- character(0)
    for (g in fr) {
      if (length(chosen) >= kk) break
      if (!length(chosen) || max(abs(CORMAT[g, chosen])) < cap) chosen <- c(chosen, g)
    }
    if (length(chosen) < kk)   # cap too strict: top up with the next best
      chosen <- unique(c(chosen, setdiff(fr, chosen)))[seq_len(min(kk, length(fr)))]
    chosen
  }

  sizes <- sort(unique(c(K_STAR, DELIVER_SIZES)))
  sizes <- sizes[sizes %in% K_GRID]
  panels <- list()
  for (kk in sizes) {
    panels[[paste0("uncapped_k", kk)]] <- panel_marginal(kk)
    panels[[paste0("capped_k", kk)]]   <- panel_capped(kk)
  }
  CORE <- panels[[paste0(PANEL_MODE, "_k", K_STAR)]]

  ## Did the correlation cap ever actually bind? If every candidate gene sits
  ## above CORR_CAP, panel_capped() falls through to its top-up branch and
  ## returns the marginal panel -- the redundancy hypothesis is then NOT tested,
  ## merely bypassed. This is easy to miss because the panels still look valid.
  cap_bound <- !identical(
    lapply(sizes, function(kk) sort(panel_capped(kk))),
    lapply(sizes, function(kk) sort(panel_marginal(kk))))
  if (!cap_bound) {
    cat(sprintf("\n*** WARNING: CORR_CAP = %.2f never bound. ***\n", CORR_CAP))
    cat("Every candidate gene exceeds it, so capped == uncapped at every size and\n")
    cat("the redundancy hypothesis is UNTESTED, not disproven. Either raise\n")
    cat(sprintf("CORR_CAP (min pairwise |r| among the top genes is %.3f) or report\n",
                min(abs(CORMAT[names(freq_ref)[1:min(8,length(freq_ref))],
                               names(freq_ref)[1:min(8,length(freq_ref))]]))))
    cat("that the pool is a single co-regulated module and no cap can diversify it.\n")
  }

  max_r <- function(g) {
    g <- intersect(g, colnames(CORMAT))
    if (length(g) < 2) return(NA_real_)
    m <- abs(CORMAT[g, g]); diag(m) <- NA; max(m, na.rm = TRUE)
  }
  panel_tbl <- data.frame(
    name = names(panels),
    k = vapply(panels, length, integer(1)),
    variant = ifelse(grepl("^capped", names(panels)), "capped", "uncapped"),
    primary = names(panels) == paste0(PANEL_MODE, "_k", K_STAR),
    max_abs_r = round(vapply(panels, max_r, numeric(1)), 3),
    auc_nested = round(curve$auc_mean[match(vapply(panels, length, integer(1)), curve$k)], 3),
    genes = vapply(panels, function(g) paste(ens2sym(g), collapse = ", "), character(1)),
    row.names = NULL)
  cat(sprintf("\n=========  DELIVERABLE PANEL FAMILY (cap |r| < %.2f)  =========\n", CORR_CAP))
  print(panel_tbl[order(panel_tbl$k, panel_tbl$variant), ], row.names = FALSE)
  write.csv(panel_tbl, out("05_deliverable_panels.csv"), row.names = FALSE)
  cat(sprintf("\nPRIMARY panel (%s, k = %d): %s\n", PANEL_MODE, K_STAR,
              paste(ens2sym(CORE), collapse = ", ")))
  cat("Every panel here is carried into external validation, so the redundancy\n")
  cat("cap can be measured rather than assumed to help.\n")

  ## co-selection structure at K_STAR
  top_g <- names(freq_ref)[seq_len(min(12, length(freq_ref)))]
  fold_sets <- strsplit(sets_at_k(K_STAR), "|", fixed = TRUE)
  co <- outer(top_g, top_g, Vectorize(function(a, b)
    mean(vapply(fold_sets, function(s) a %in% s && b %in% s, logical(1)))))
  dimnames(co) <- list(ens2sym(top_g), ens2sym(top_g))
  write.csv(round(co, 3), out("05_coselection_matrix.csv"))
  mm <- reshape2::melt(co); colnames(mm) <- c("gene1","gene2","p")
  p_co <- ggplot(mm, aes(gene1, gene2, fill = p)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f", p)), size = 2.6,
              colour = ifelse(mm$p > 0.6, "white", "grey20")) +
    scale_fill_gradient(low = "#F2F2F2", high = COL_MAIN, name = "co-selection") +
    labs(title = paste0("How often are gene pairs selected TOGETHER? (k = ", K_STAR, ")"),
         subtitle = "diagonal = marginal frequency; low off-diagonal between frequent genes = substitutes",
         x = NULL, y = NULL) +
    theme_proj(10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
  save_fig(p_co, "05_coselection_heatmap.png", w = 8, h = 7)

  p_freq <- ggplot(head(freq_df, 15), aes(reorder(symbol, freq), freq)) +
    geom_col(aes(fill = gene %in% CORE), width = 0.7) + coord_flip() +
    scale_fill_manual(values = c(`FALSE` = "grey75", `TRUE` = COL_MAIN), guide = "none") +
    labs(title = paste0("Cross-fold selection frequency (k = ", K_STAR, ")"),
         subtitle = "coloured = primary panel; bar height = fraction of folds selecting that gene",
         x = NULL, y = "frequency") + theme_proj()
  save_fig(p_freq, "05_crossfold_frequency.png", w = 7, h = 5)

  save_ckpt(list(curve = curve, raw = curve_raw, pools = pools,
                 gene_freq = freq_df, combos = combo_df, coselection = co,
                 core = CORE, k_star = K_STAR, k_naive = if (exists('K_NAIVE')) K_NAIVE else NA,
                 deg_reps = DEG_REPS, size_rule_se = SIZE_RULE_SE,
                 panels = panels,
                 panel_table = panel_tbl, panel_mode = PANEL_MODE,
                 cormat = CORMAT, corr_cap = CORR_CAP,
                 robustness_by_size = rob_k, worst_case = wc_out,
                 degradation = degr, op_point = OP_POINT,
                 sweeney = sweeney_df, n_folds = n_folds_run), "s05_nested")
}

## ===========================================================================
## 06  BIOLOGY: GO ENRICHMENT
##     Universe = every gene actually expressed and testable, not the genome.
##     Using the genome as background inflates every term.
##
##     Two gene sets are tested: the consensus panel, and the wider set of
##     genes that were EVER selected across folds -- the latter shows the
##     secondary biology a small panel leaves unused.
## ===========================================================================

if (RUN[["biology"]]) {
  section("06", "GO enrichment")
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    message("  clusterProfiler not installed -- skipping Section 06")
  } else {
    suppressPackageStartupMessages({ library(clusterProfiler); library(enrichplot) })
    s03 <- load_ckpt("s03_integrated"); s05 <- load_ckpt("s05_nested")

    universe <- rownames(s03$logCPM)
    ## genes selected in at least 20% of folds: the pipeline's working set
    recurrent <- intersect(s05$gene_freq$gene[s05$gene_freq$freq >= 0.2], universe)
    panel     <- intersect(s05$core, universe)
    message("  universe ", length(universe), " | recurrent ", length(recurrent),
            " | panel ", length(panel))

    go_run <- function(genes) enrichGO(gene = genes, universe = universe,
                                       OrgDb = org.Hs.eg.db, keyType = "ENSEMBL",
                                       ont = "BP", pAdjustMethod = "BH",
                                       pvalueCutoff = 0.05, qvalueCutoff = 0.05,
                                       readable = TRUE)
    ego_rec <- go_run(recurrent)
    if (nrow(as.data.frame(ego_rec)) > 1)
      ego_rec <- clusterProfiler::simplify(ego_rec, cutoff = 0.7,
                                           by = "p.adjust", select_fun = min)
    ego_panel <- go_run(panel)

    write.csv(as.data.frame(ego_rec),   out("06_GO_recurrent_BP.csv"), row.names = FALSE)
    write.csv(as.data.frame(ego_panel), out("06_GO_panel_BP.csv"),     row.names = FALSE)
    cat("\nTop GO terms among recurrently selected genes:\n")
    print(head(as.data.frame(ego_rec)[, c("Description","GeneRatio","p.adjust","Count")], 12))

    if (nrow(as.data.frame(ego_rec)) > 0) {
      save_fig(dotplot(ego_rec, showCategory = 15) +
                 ggtitle("GO enrichment -- recurrently selected genes"),
               "06_GO_recurrent_dotplot.png", w = 8.5, h = 6.5)
      save_fig(barplot(ego_rec, showCategory = 15) +
                 ggtitle("GO enrichment (BP) -- recurrently selected genes"),
               "06_GO_recurrent_barplot.png", w = 8.5, h = 6.5)
      save_fig(emapplot(enrichplot::pairwise_termsim(ego_rec), showCategory = 20) +
                 ggtitle("GO term similarity map"),
               "06_GO_recurrent_emap.png", w = 9, h = 7)
    }
    if (nrow(as.data.frame(ego_panel)) > 0) {
      save_fig(dotplot(ego_panel, showCategory = 10) +
                 ggtitle(paste0("GO enrichment -- Core-", length(panel), " panel")),
               "06_GO_panel_dotplot.png", w = 8, h = 5)
      save_fig(cnetplot(ego_panel, showCategory = 5) + ggtitle("Panel genes -> GO terms"),
               "06_GO_panel_cnet.png", w = 8, h = 6)
    }
    cat("\nReading it: interferon signalling dominating the PANEL is the expected\n",
        "result, not a finding. Look at the RECURRENT emap for secondary axes\n",
        "(complement, myeloid/defence) -- signal a pure-interferon panel leaves unused.\n")
    save_ckpt(list(recurrent = ego_rec, panel = ego_panel), "s06_go")
  }
}

## ===========================================================================
## 07  INSPECTION  ("do I believe this panel?")
##     Q1  are these just the most abundant genes?
##     Q2  does the panel separate the classes in BOTH discovery cohorts?
## ===========================================================================

if (RUN[["inspection"]]) {
  section("07", "Inspection: abundance bias and panel separation")
  s03 <- load_ckpt("s03_integrated"); s05 <- load_ckpt("s05_nested")
  expr <- s03$logCPM; CORE <- s05$core
  y <- factor(s03$disc_meta2$group, levels = c("LTBI","ATB"))
  cohort <- factor(s03$disc_meta2$cohort)

  X_raw <- t(expr)
  X_std <- apply_cohort_scaler(X_raw, cohort, fit_cohort_scaler(X_raw, cohort))

  ## --- Q1: abundance bias --------------------------------------------------
  s04 <- tryCatch(load_ckpt("s04_descriptive_de"), error = function(e) NULL)
  if (!is.null(s04)) {
    tt <- s04$de_tables$limma
    tt <- tt[rownames(tt) %in% rownames(expr), ]
    df <- data.frame(gene = rownames(tt), mean_expr = rowMeans(expr)[rownames(tt)],
                     logFC = tt$logFC, absFC = abs(tt$logFC),
                     is_panel = rownames(tt) %in% CORE)
    df <- merge(df, s05$gene_freq[, c("gene","freq")], by = "gene", all.x = TRUE)
    df$freq[is.na(df$freq)] <- 0
    df$expr_rank <- rank(-df$mean_expr)

    pct <- 100 * df$expr_rank[df$is_panel] / nrow(df)
    names(pct) <- ens2sym(df$gene[df$is_panel])
    cat("\n===== Q1: are panel genes simply the top-expressed genes? =====\n")
    cat("Panel-gene expression percentile (0 = most expressed):\n")
    print(round(sort(pct), 1))
    cat(sprintf("Median percentile -- panel %.1f%% vs all genes 50.0%%\n", median(pct)))
    cat("Clustered near 0 would mean abundance bias. Spread across the range\n",
        "means they were selected for DISCRIMINATION.\n")
    cat(sprintf("\nCross-fold selection frequency correlates with:\n  mean expression    %+.3f\n  |log2 fold-change| %+.3f\n",
                cor(df$freq, df$mean_expr, use = "complete"),
                cor(df$freq, df$absFC, use = "complete")))
    cat("Higher correlation with fold-change is what we want.\n")

    p1 <- ggplot(df, aes(mean_expr, logFC)) +
      geom_point(data = subset(df, freq == 0), colour = "grey85", size = 0.5) +
      geom_point(data = subset(df, freq > 0 & !is_panel),
                 aes(colour = freq), size = 1.2, alpha = 0.75) +
      geom_point(data = subset(df, is_panel), colour = COL_ALT, size = 2.8) +
      scale_colour_gradient(low = "#BFD9DC", high = COL_MAIN, name = "fold freq") +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
      labs(title = "Panel genes are high fold-change, not high abundance",
           subtitle = "grey = never selected | teal = selected in some folds | red = consensus panel",
           x = "mean expression (log-CPM)", y = "log2 fold-change (ATB vs LTBI)") +
      theme_proj()
    if (requireNamespace("ggrepel", quietly = TRUE))
      p1 <- p1 + ggrepel::geom_text_repel(data = subset(df, is_panel),
                                          aes(label = ens2sym(gene)), size = 3,
                                          colour = COL_ALT, max.overlaps = 20)
    save_fig(p1, "07_abundance_vs_foldchange.png", w = 8, h = 5.5)

    p3 <- ggplot(subset(df, freq > 0), aes(absFC, freq)) +
      geom_point(aes(colour = mean_expr), size = 1.4, alpha = 0.7) +
      scale_colour_gradient(low = "grey80", high = COL_MAIN, name = "mean expr") +
      labs(title = "Cross-fold selection tracks fold-change, not abundance",
           x = "|log2 fold-change|", y = "fraction of folds selecting the gene") +
      theme_proj()
    save_fig(p3, "07_selection_vs_foldchange.png", w = 7.5, h = 5)
  } else {
    message("  Section 04 not run -- abundance-bias figures skipped.")
  }

  ## --- Q2: does the panel separate in BOTH cohorts? -----------------------
  Xp <- X_std[, CORE, drop = FALSE]; colnames(Xp) <- ens2sym(CORE)
  long <- reshape2::melt(data.frame(Xp, group = y, cohort = cohort, check.names = FALSE),
                         id.vars = c("group","cohort"),
                         variable.name = "gene", value.name = "expr")
  p_box <- ggplot(long, aes(group, expr, fill = group)) +
    geom_boxplot(outlier.size = 0.5, width = 0.6, alpha = 0.85) +
    geom_jitter(aes(shape = cohort), width = 0.15, size = 0.9, alpha = 0.5) +
    facet_wrap(~ gene, nrow = 2, scales = "free_y") +
    scale_fill_manual(values = PAL_GROUP) +
    labs(title = "Consensus panel: ATB vs LTBI (per-cohort standardised)",
         subtitle = "point shape = cohort; separation should hold in both",
         x = NULL, y = "standardised log-CPM") +
    theme_proj(10) + theme(legend.position = "top")
  save_fig(p_box, "07_panel_gene_boxplots.png", w = 10, h = 5.5)

  p_box_c <- ggplot(long, aes(group, expr, fill = group)) +
    geom_boxplot(outlier.size = 0.5, width = 0.6, alpha = 0.85) +
    facet_grid(cohort ~ gene, scales = "free_y") +
    scale_fill_manual(values = PAL_GROUP) +
    labs(title = "Panel-gene separation within each cohort",
         subtitle = "separation in one cohort only would signal transferability risk",
         x = NULL, y = "standardised log-CPM") +
    theme_proj(9) + theme(legend.position = "top",
                          axis.text.x = element_text(angle = 45, hjust = 1))
  save_fig(p_box_c, "07_panel_gene_by_cohort.png", w = 11, h = 5)

  pc <- prcomp(X_std[, CORE, drop = FALSE], scale. = FALSE)
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  p_pca <- ggplot(data.frame(PC1 = pc$x[,1], PC2 = pc$x[,2], group = y, cohort = cohort),
                  aes(PC1, PC2, colour = group, shape = cohort)) +
    geom_point(size = 2.6, alpha = 0.9) +
    stat_ellipse(aes(group = group), type = "norm", linewidth = 0.4, alpha = 0.6) +
    scale_colour_manual(values = PAL_GROUP) +
    labs(title = paste0("Panel-only PCA -- Core-", length(CORE)),
         x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)")) +
    theme_proj(10)
  save_fig(p_pca, "07_panel_pca.png", w = 6, h = 4.5)

  ## co-expression structure: are the panel genes one module or several?
  cormat <- cor(X_std[, CORE, drop = FALSE])
  dimnames(cormat) <- list(ens2sym(CORE), ens2sym(CORE))
  ord <- hclust(as.dist(1 - cormat))$order; cormat <- cormat[ord, ord]
  mm <- reshape2::melt(cormat); colnames(mm) <- c("gene1","gene2","r")
  mm$gene1 <- factor(mm$gene1, levels = rownames(cormat))
  mm$gene2 <- factor(mm$gene2, levels = rownames(cormat))
  p_heat <- ggplot(mm, aes(gene1, gene2, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f", r)), size = 2.8,
              colour = ifelse(mm$r > 0.96, "white", "grey15")) +
    scale_fill_gradientn(colours = c("#F2F2F2","#7FB3B8",COL_MAIN),
                         limits = c(min(0.5, min(mm$r)), 1), name = "Pearson r") +
    labs(title = "Co-expression structure of the consensus panel",
         subtitle = "uniformly high r means one module -- and less redundancy than the gene count suggests",
         x = NULL, y = NULL) +
    theme_proj(10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
  save_fig(p_heat, "07_panel_correlation_heatmap.png", w = 7, h = 6)

  if (requireNamespace("pheatmap", quietly = TRUE)) {
    ann <- data.frame(group = y, cohort = cohort); rownames(ann) <- rownames(Xp)
    png(fig("07_panel_heatmap.png"), width = 1700, height = 900, res = 170)
    pheatmap::pheatmap(t(Xp), annotation_col = ann,
                       annotation_colors = list(group = PAL_GROUP,
                                                cohort = c(London = COL_WARN,
                                                           SouthAfrica = COL_MAIN)),
                       show_colnames = FALSE, scale = "none",
                       color = colorRampPalette(c("#3B4CC0","#F2F2F2","#B40426"))(50),
                       main = "Consensus panel across samples (standardised log-CPM)",
                       clustering_distance_cols = "correlation")
    dev.off()
  }
}

## ===========================================================================
## 08  EXTERNAL VALIDATION 1 -- INDIA (GSE101705)
##
##     Order matters and is not negotiable:
##       1. train the final model on ALL discovery data, using the panel that
##          Section 05 arrived at without ever seeing all 75 samples at once
##       2. LOCK the operating threshold at the TPP point on discovery
##       3. ONLY THEN unseal India, standardise it against its OWN baseline,
##          and score once at the locked threshold
##
##     Then degrade India and score again. This is the real device-transfer
##     test: a frozen model, an unseen population, and a noisy instrument.
##     Degrading discovery data (as a staged pipeline does) measures
##     robustness on the samples the panel was born from.
## ===========================================================================

if (RUN[["validation_1"]]) {
  section("08", "External validation 1: India (sealed until now)")
  s03 <- load_ckpt("s03_integrated"); s05 <- load_ckpt("s05_nested")

  CORE <- s05$core; CORE_SYM <- ens2sym(CORE)
  message("  LOCKED panel Core-", length(CORE), ": ", paste(CORE_SYM, collapse = ", "))

  Xd_log <- t(s03$logCPM)[, CORE, drop = FALSE]
  yd     <- factor(s03$disc_meta2$group, levels = c("LTBI","ATB"))
  cohort <- factor(s03$disc_meta2$cohort)

  ## --- honest discovery benchmark -----------------------------------------
  ## The correct discovery figure is the NESTED one. Re-scoring this fixed
  ## panel on discovery returns ~1.000 however it is cross-validated, because
  ## these genes were chosen on these samples for this separation.
  disc_auc_honest <- s05$curve$auc_mean[which.min(abs(s05$curve$k - length(CORE)))]
  cat(sprintf("\nDiscovery AUROC (nested, k=%d): %.3f\n", length(CORE), disc_auc_honest))

  ## --- final model + LOCKED threshold -------------------------------------
  sc_disc <- fit_cohort_scaler(Xd_log, cohort)
  Xd_std  <- apply_cohort_scaler(Xd_log, cohort, sc_disc)
  final_model <- ridge_fit(Xd_std, yd)
  prob_d <- ridge_prob(final_model, Xd_std)
  roc_d  <- roc(yd, prob_d, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
  LOCKED_THR <- locked_threshold(yd, prob_d, TPP_SPEC)
  ss_d <- sens_spec_at(yd, prob_d, LOCKED_THR)
  cat(sprintf("Locked threshold = %.4f (discovery fit: sens %.3f / spec %.3f)\n",
              LOCKED_THR, ss_d["sens"], ss_d["spec"]))
  if (!is.finite(LOCKED_THR))
    warning("Locked threshold is not finite -- all sens/spec results will be NA.")

  ## rank-based twin: fully scale-invariant, the cross-platform insurance
  Xd_rank <- do.call(rbind, lapply(levels(cohort), function(l) {
    i <- cohort == l; r <- rankcols(Xd_log[i, , drop = FALSE])
    rownames(r) <- rownames(Xd_log)[i]; r }))[rownames(Xd_log), ]
  m_rank <- ridge_fit(scale(Xd_rank), yd)

  ## --- UNSEAL India --------------------------------------------------------
  Xi_counts <- s03$val_counts; meta_i <- s03$val_meta
  yi <- factor(meta_i$group, levels = c("LTBI","ATB"))
  stopifnot(all(CORE %in% rownames(Xi_counts)))
  Xi_log  <- t(cpm(Xi_counts, log = TRUE))[, CORE, drop = FALSE]
  Xi_std  <- scale(Xi_log)              # label-blind: India's own mean/sd
  Xi_rank <- scale(rankcols(Xi_log))

  prob_i <- ridge_prob(final_model, Xi_std)
  roc_i  <- roc(yi, prob_i, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
  auc_i  <- as.numeric(auc(roc_i))
  auc_rank <- as.numeric(auc(roc(yi, ridge_prob(m_rank, Xi_rank),
                                 levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)))
  pred_i <- factor(ifelse(prob_i >= LOCKED_THR, "ATB", "LTBI"), levels = c("LTBI","ATB"))
  tab <- table(truth = yi, pred = pred_i)
  ss_i <- sens_spec_at(yi, prob_i, LOCKED_THR)
  sens_i <- ss_i["sens"]; spec_i <- ss_i["spec"]
  co_i <- coords(roc_i, x = TPP_SPEC, input = "specificity",
                 ret = "sensitivity", transpose = FALSE)

  cat("\n============  INDIA EXTERNAL VALIDATION (Core-", length(CORE), ")  ============\n", sep = "")
  cat(sprintf("n = %d (%d ATB / %d LTBI)\n", length(yi), sum(yi=="ATB"), sum(yi=="LTBI")))
  cat(sprintf("Discovery AUROC (nested, honest) : %.3f\n", disc_auc_honest))
  cat(sprintf("India AUROC (z-score)           : %.3f\n", auc_i))
  cat(sprintf("India AUROC (rank-based)        : %.3f\n", auc_rank))
  cat(sprintf("India at LOCKED threshold       : sens %.3f | spec %.3f\n", sens_i, spec_i))
  cat(sprintf("India sens @70%% spec (post-hoc)  : %.3f\n", co_i[[1]][1]))
  cat("Confusion (rows = truth, cols = predicted):\n"); print(tab)
  cat(sprintf("\nMeets WHO triage TPP (>=90/70) at locked threshold: %s\n",
              ifelse(sens_i >= TPP_SENS & spec_i >= TPP_SPEC, "YES", "NO")))

  summ <- data.frame(
    metric = c("Discovery AUROC (nested)","India AUROC (z)","India AUROC (rank)",
               "India sens @locked thr","India spec @locked thr","India sens @70% spec"),
    value = round(c(disc_auc_honest, auc_i, auc_rank, sens_i, spec_i, co_i[[1]][1]), 3))
  write.csv(summ, out("08_india_validation_summary.csv"), row.names = FALSE)

  ## Only the EXTERNAL curve is plotted. Overlaying the in-sample discovery fit
  ## would exaggerate the apparent drop; the honest number goes in the subtitle.
  plot_external_roc(roc_i,
                    sprintf("Core-%d: external validation on India (GSE101705)", length(CORE)),
                    sprintf("India AUROC %.3f (sealed)  |  discovery nested AUROC %.3f",
                            auc_i, disc_auc_honest), "08_roc_india.png")

  p_pp <- ggplot(data.frame(prob = prob_i, group = yi), aes(prob, fill = group)) +
    geom_histogram(bins = 20, alpha = 0.8, position = "identity") +
    geom_vline(xintercept = LOCKED_THR, linetype = "dashed") +
    annotate("text", x = LOCKED_THR, y = Inf, label = " locked thr",
             vjust = 2, hjust = 0, size = 3) +
    scale_fill_manual(values = PAL_GROUP) +
    labs(title = "India: predicted P(active TB) by true group",
         x = "predicted P(ATB)", y = "samples", fill = NULL) + theme_proj()
  save_fig(p_pp, "08_india_probability_dist.png", w = 7, h = 4.2)

  Xi_lab <- Xi_std; colnames(Xi_lab) <- CORE_SYM
  plot_panel_genes(Xi_lab, yi, "Consensus panel genes in India -- ATB vs LTBI",
                   "08_india_core_genes.png", "z (within India)")

  ## --- THE PANEL FAMILY on India ------------------------------------------
  ## Every panel is scored: both sizes and both composition variants. Each costs
  ## one ridge fit and one scoring, because all sizes were already fitted inside
  ## the same nested folds. This is the measurement that decides whether the
  ## correlation cap helps -- it is not assumed to.
  ##
  ## NOTE ON INTERPRETATION: K_STAR and the cap were both fixed on discovery
  ## data before this ran. Reading this table and then going back to change
  ## either would spend the validation cohort. The primary panel is the one
  ## declared in Section 05; the rest are reported for the trade-off curve.
  alt <- NULL
  if (!is.null(s05$panels) && length(s05$panels) > 1) {
    alt <- do.call(rbind, lapply(names(s05$panels), function(nm) {
      g <- s05$panels[[nm]]
      if (!all(g %in% colnames(t(s03$logCPM))) || !all(g %in% rownames(s03$val_counts)))
        return(NULL)
      Xd  <- t(s03$logCPM)[, g, drop = FALSE]
      scd <- fit_cohort_scaler(Xd, cohort)
      Xds <- apply_cohort_scaler(Xd, cohort, scd)
      md  <- ridge_fit(Xds, yd)
      pd  <- ridge_prob(md, Xds)
      thr <- locked_threshold(yd, pd, TPP_SPEC)
      Xi_l <- t(cpm(Xi_counts, log = TRUE))[, g, drop = FALSE]
      pi_  <- ridge_prob(md, scale(Xi_l))
      ## rank-based twin: scale-invariant, the cross-platform insurance
      mdr  <- ridge_fit(scale(rankcols(Xd)), yd)
      pir  <- ridge_prob(mdr, scale(rankcols(Xi_l)))
      ss   <- sens_spec_at(yi, pi_, thr)
      mr <- if (length(g) > 1) {
        cm <- abs(cor(Xds)); diag(cm) <- NA; round(max(cm, na.rm = TRUE), 3)
      } else NA_real_
      data.frame(panel = nm, k = length(g),
                 variant = ifelse(grepl("^capped", nm), "capped", "uncapped"),
                 primary = identical(sort(g), sort(CORE)),
                 max_abs_r = mr,
                 india_auc = round(auc_of(yi, pi_), 3),
                 india_auc_rank = round(auc_of(yi, pir), 3),
                 india_sens = round(ss["sens"], 3),
                 india_spec = round(ss["spec"], 3),
                 genes = paste(ens2sym(g), collapse = ", "))
    }))
    alt <- alt[order(alt$k, alt$variant), ]
    cat("\n=========  PANEL FAMILY vs EXTERNAL TRANSFER (India)  =========\n")
    print(alt[, setdiff(colnames(alt), "genes")], row.names = FALSE)
    write.csv(alt, out("08_india_panel_family.csv"), row.names = FALSE)

    ## does the correlation cap buy anything on a cohort never seen?
    cmp <- aggregate(cbind(india_auc, max_abs_r) ~ variant, alt, mean)
    cat("\nMean over sizes, by composition variant:\n"); print(cmp, row.names = FALSE)
    cat("If capped beats uncapped here, module diversity -- not marginal gene\n",
        "ranking -- is what drives external transfer. That is the finding.\n")

    p_alt <- ggplot(alt, aes(k, india_auc, colour = variant)) +
      geom_line(linewidth = 0.8) +
      geom_point(aes(size = primary)) +
      scale_size_manual(values = c(`FALSE` = 2, `TRUE` = 4.5), guide = "none") +
      scale_colour_manual(values = c(capped = COL_MAIN, uncapped = COL_ALT)) +
      scale_x_continuous(breaks = sort(unique(alt$k))) +
      geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey70") +
      labs(title = "Panel size, redundancy, and external transfer",
           subtitle = "India AUROC; large point = frozen primary panel",
           x = "panel size (genes)", y = "India AUROC", colour = NULL) +
      theme_proj() + theme(legend.position = "top")
    save_fig(p_alt, "08_india_panel_family.png", w = 7, h = 5)
  }

  ## --- degradation on the external cohort: OFF by default -----------------
  ## Robustness is now estimated from the 50 outer held-out folds in Section 05,
  ## which is better controlled than one fixed cohort of ~44 samples. This
  ## section is a pure TRANSFER test: does the frozen panel discriminate in a
  ## population it has never seen. Set EXT_DEGRADE <- TRUE to also answer the
  ## harder question -- measurement noise AND population shift together.
  deg_i <- NULL
  if (EXT_DEGRADE) {
    cat("\n--- Degrading India with the frozen model ---\n")
    deg_i <- degrade_external(Xi_log, yi, final_model)
    d <- plot_external_degradation(
      deg_i, "Measurement degradation on India, frozen panel",
      "model and threshold locked on discovery", "08_india_degradation.png")
    write.csv(d, out("08_india_degradation_curve.csv"), row.names = FALSE)
  }

  save_ckpt(list(model = final_model, model_rank = m_rank, core = CORE,
                 core_sym = CORE_SYM, scaler_discovery = sc_disc,
                 locked_threshold = LOCKED_THR, disc_auc_honest = disc_auc_honest,
                 india_auc = auc_i, india_auc_rank = auc_rank,
                 india_sens = sens_i, india_spec = spec_i,
                 india_prob = prob_i, india_truth = yi, roc_india = roc_i,
                 degradation = deg_i, panel_family = alt, summary = summ), "s08_india")
}

## ===========================================================================
## 09  EXTERNAL VALIDATION 2 -- GSE37250 (Kaforou, microarray)
##
##     A single small external cohort is a thin test. This one is ~4x larger
##     and on a DIFFERENT PLATFORM, so it tests population transfer and
##     technology transfer at once. Pre-committed: chosen before seeing the
##     result, and reported whatever it shows.
##
##     The RANK-based score is the number to trust most here -- it is fully
##     platform-agnostic, which matters when comparing array to RNA-seq.
## ===========================================================================

if (RUN[["validation_2"]]) {
  section("09", "External validation 2: GSE37250 (cross-platform)")
  s08 <- load_ckpt("s08_india")
  CORE <- s08$core; CORE_SYM <- s08$core_sym

  gse  <- getGEO("GSE37250", GSEMatrix = TRUE, getGPL = TRUE)[[1]]
  expr <- exprs(gse); pd <- pData(gse); fd <- fData(gse)

  dis_col <- grep("disease state|disease:ch1|group:ch1", colnames(pd),
                  value = TRUE, ignore.case = TRUE)[1]
  hiv_col <- grep("hiv", colnames(pd), value = TRUE, ignore.case = TRUE)[1]
  if (is.na(dis_col) || is.na(hiv_col)) {
    message("  Could not identify phenotype columns. Available:")
    print(grep("ch1|characteristic", colnames(pd), value = TRUE, ignore.case = TRUE))
    stop("Edit the two grep patterns above -- the only cohort-specific step.")
  }
  dis <- tolower(as.character(pd[[dis_col]])); hiv <- tolower(as.character(pd[[hiv_col]]))
  grp <- rep(NA_character_, length(dis))
  grp[grepl("active", dis)] <- "ATB"; grp[grepl("latent", dis)] <- "LTBI"
  keep <- !is.na(grp) & grepl("negative|neg", hiv)
  cat(sprintf("\nGSE37250 selected: %d samples (HIV-negative, ATB/LTBI)\n", sum(keep)))
  print(table(group = grp[keep]))

  expr_k <- expr[, keep, drop = FALSE]
  yk <- factor(grp[keep], levels = c("LTBI","ATB"))

  ## map Core symbols to array probes (highest-expressed probe per gene)
  sym_col <- grep("symbol|ILMN_Gene|gene.?symbol", colnames(fd),
                  value = TRUE, ignore.case = TRUE)[1]
  stopifnot(!is.na(sym_col))
  probe_sym <- setNames(as.character(fd[[sym_col]]), rownames(fd))
  pick_probe <- function(gene) {
    pr <- intersect(names(probe_sym)[probe_sym == gene], rownames(expr_k))
    if (length(pr) == 0) return(NA_character_)
    if (length(pr) == 1) return(pr)
    pr[which.max(rowMeans(expr_k[pr, , drop = FALSE]))]
  }
  probes <- vapply(CORE_SYM, pick_probe, character(1))
  cat("\nCore panel -> probe mapping:\n"); print(data.frame(gene = CORE_SYM, probe = probes))
  if (any(is.na(probes)))
    stop("Not all panel genes have a probe on this platform: ",
         paste(CORE_SYM[is.na(probes)], collapse = ", "))

  Xk <- t(expr_k[probes, , drop = FALSE]); colnames(Xk) <- CORE   # model's names/order
  if (max(Xk, na.rm = TRUE) > 100) { Xk <- log2(Xk + 1); message("  applied log2") }
  Xk_z <- scale(Xk); Xk_r <- scale(rankcols(Xk))

  prob_z <- ridge_prob(s08$model,      Xk_z)
  prob_r <- ridge_prob(s08$model_rank, Xk_r)
  roc_z <- roc(yk, prob_z, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
  roc_r <- roc(yk, prob_r, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
  auc_z <- as.numeric(auc(roc_z)); auc_r <- as.numeric(auc(roc_r))
  ss_k <- sens_spec_at(yk, prob_z, s08$locked_threshold)
  sens <- ss_k["sens"]; spec <- ss_k["spec"]
  co_k <- coords(roc_z, x = TPP_SPEC, input = "specificity",
                 ret = "sensitivity", transpose = FALSE)

  cat("\n============  GSE37250 EXTERNAL VALIDATION  ============\n")
  cat(sprintf("n = %d (%d ATB / %d LTBI, HIV-negative)\n",
              length(yk), sum(yk=="ATB"), sum(yk=="LTBI")))
  cat(sprintf("AUROC (z-score) : %.3f\n", auc_z))
  cat(sprintf("AUROC (rank)    : %.3f   <- the cross-platform number to trust\n", auc_r))
  cat(sprintf("At locked thr   : sens %.3f | spec %.3f\n", sens, spec))
  cat(sprintf("Sens @70%% spec   : %.3f\n", co_k[[1]][1]))
  cat(sprintf("Meets WHO TPP (>=90/70) at locked threshold: %s\n",
              ifelse(sens >= TPP_SENS & spec >= TPP_SPEC, "YES","NO")))

  summ <- data.frame(cohort = c("India (RNA-seq)","GSE37250 (microarray)"),
                     n = c(length(s08$india_truth), length(yk)),
                     AUROC_z = round(c(s08$india_auc, auc_z), 3),
                     AUROC_rank = round(c(s08$india_auc_rank, auc_r), 3))
  write.csv(summ, out("09_validation_two_cohorts.csv"), row.names = FALSE)
  cat("\nTwo-cohort external validation:\n"); print(summ, row.names = FALSE)

  plot_external_roc(roc_z, "Consensus panel: external validation on GSE37250",
                    sprintf("Malawi/South Africa microarray (n=%d)\nAUROC %.3f (z) / %.3f (rank)  |  India %.3f",
                            length(yk), auc_z, auc_r, s08$india_auc),
                    "09_roc_gse37250.png", colour = COL_MAIN)
  Xk_lab <- Xk_z; colnames(Xk_lab) <- CORE_SYM
  plot_panel_genes(Xk_lab, yk, "Consensus panel genes in GSE37250 -- ATB vs LTBI",
                   "09_gse37250_core_genes.png", "z (within cohort)")

  deg_k <- NULL
  if (EXT_DEGRADE) {
    cat("\n--- Degrading GSE37250 with the frozen rank-based model ---\n")
    deg_k <- degrade_external(Xk, yk, s08$model_rank, rank_mode = TRUE)
    d <- plot_external_degradation(
      deg_k, "Measurement degradation on GSE37250, frozen panel",
      "rank-based scoring; cross-platform and cross-population",
      "09_gse37250_degradation.png")
    write.csv(d, out("09_gse37250_degradation_curve.csv"), row.names = FALSE)
  }

  save_ckpt(list(auc_z = auc_z, auc_rank = auc_r, sens = sens, spec = spec,
                 n = length(yk), truth = yk, prob_z = prob_z,
                 degradation = deg_k, summary = summ), "s09_gse37250")
}

## ===========================================================================
## 10  REPORT
## ===========================================================================

if (RUN[["report"]]) {
  section("10", "Report assembly")
  grab <- function(nm) tryCatch(load_ckpt(nm), error = function(e) NULL)
  s05 <- grab("s05_nested"); s08 <- grab("s08_india"); s09 <- grab("s09_gse37250")

  rows <- list()
  add <- function(stage, metric, value) rows[[length(rows)+1]] <<-
    data.frame(stage = stage, metric = metric, value = as.character(value))

  if (!is.null(s05)) {
    add("05 Nested", "Candidate pool per fold (median)",
        as.integer(round(median(s05$pools$pool_size))))
    add("05 Nested", "Peak AUROC across panel sizes", sprintf("%.3f", max(s05$curve$auc_mean)))
    ## NOTE: there is no "pipeline AUROC including the size choice" any more --
    ## the inner CV that produced it was removed (it could not discriminate).
    ## Size now comes from a declared rule applied to the held-out curves, so
    ## the honest per-size figures ARE the curve.
    add("05 Nested", "K_STAR (declared size rule)", s05$k_star)
    add("05 Nested", "Panel composition rule", s05$panel_mode)
    add("05 Nested", "Primary panel", paste(ens2sym(s05$core), collapse = ", "))
    if (!is.null(s05$sweeney))
      add("05 Nested", "Sweeney 3-gene, same protocol", sprintf("%.3f", mean(s05$sweeney$auc)))
    if (!is.null(s05$robustness_by_size)) {
      rb <- s05$robustness_by_size
      add("05 Nested", "Most robust panel size", rb$k[which.max(rb$robustness_score)])
      add("05 Nested", "Robustness at that size", sprintf("%.3f", max(rb$robustness_score)))
      if ("worst_case_sens" %in% colnames(rb)) {
        i <- match(s05$k_star, rb$k)
        add("05 Nested", "Worst-case sens at chosen k (held-out)",
            sprintf("%.3f", rb$worst_case_sens[i]))
      }
      if ("combined_sens" %in% colnames(rb)) {
        i <- match(s05$k_star, rb$k)
        add("05 Nested", "All-stresses-at-once sens at chosen k",
            sprintf("%.3f", rb$combined_sens[i]))
      }
    }
    if (!is.null(s05$robustness_by_size) &&
        "binding_stress" %in% colnames(s05$robustness_by_size))
      add("05 Nested", "Binding failure mode at K_STAR",
          s05$robustness_by_size$binding_stress[
            match(s05$k_star, s05$robustness_by_size$k)])
    if (!is.null(s05$op_point))
      add("05 Nested", "Operating point",
          paste(names(s05$op_point), unlist(s05$op_point), sep = "=", collapse = ", "))
  }
  if (!is.null(s08)) {
    if (!is.null(s08$panel_family)) {
      pf <- s08$panel_family
      cm <- aggregate(india_auc ~ variant, pf, mean)
      add("08 India", "Mean AUROC, capped panels",
          sprintf("%.3f", cm$india_auc[cm$variant == "capped"]))
      add("08 India", "Mean AUROC, uncapped panels",
          sprintf("%.3f", cm$india_auc[cm$variant == "uncapped"]))
      add("08 India", "Best panel on India",
          paste0(pf$panel[which.max(pf$india_auc)], " (",
                 sprintf("%.3f", max(pf$india_auc)), ")"))
    }
    add("08 India", "AUROC (z-score)", sprintf("%.3f", s08$india_auc))
    add("08 India", "AUROC (rank)", sprintf("%.3f", s08$india_auc_rank))
    add("08 India", "Sens / spec at locked threshold",
        sprintf("%.3f / %.3f", s08$india_sens, s08$india_spec))
  }
  if (!is.null(s09)) {
    add("09 GSE37250", "AUROC (z-score)", sprintf("%.3f", s09$auc_z))
    add("09 GSE37250", "AUROC (rank)", sprintf("%.3f", s09$auc_rank))
    add("09 GSE37250", "Sens / spec at locked threshold",
        sprintf("%.3f / %.3f", s09$sens, s09$spec))
  }

  report <- do.call(rbind, rows)
  write.csv(report, out("10_headline_results.csv"), row.names = FALSE)
  cat("\n", strrep("=", 76), "\n  HEADLINE RESULTS\n", strrep("=", 76), "\n", sep = "")
  print(report, row.names = FALSE)

  txt <- c(
    "TB DIAGNOSTIC PANEL -- FULLY NESTED PIPELINE, RESULTS SUMMARY",
    paste("Generated:", Sys.time()), "",
    "DESIGN:",
    "  Every label-aware step -- gene filtering, TMM, differential expression,",
    "  gene ranking, panel-size choice -- happened inside a training fold.",
    "  The panel is a CONSENSUS across folds, never chosen by looking at all",
    "  75 discovery samples at once.", "",
    "TWO ESTIMANDS, NOT ONE:",
    "  * The Section-05 pipeline AUROC answers 'how well does this PROCEDURE",
    "    generalise?'. The panel differs in every fold by construction.",
    "  * Sections 08-09 answer 'how well does THIS PANEL work?'. The panel and",
    "    threshold were frozen before either cohort was unsealed.",
    "  Quoting either figure as the other would be wrong.", "",
    "SEALING RECORD:",
    "  India (GSE101705) and GSE37250 were loaded and gene-matched only. The",
    "  common-gene space is an intersection across all three cohorts, so India's",
    "  FEATURE LIST (row names only -- no expression value, no label) shaped the",
    "  search space. Neither cohort informed any filter, normalisation, DE test,",
    "  gene ranking, or the operating threshold. Both were scored once, at a",
    "  threshold locked on discovery beforehand, then degraded.", "",
    "OUTPUTS:",
    paste0("  tables  -> ", normalizePath(ROOT, mustWork = FALSE)),
    paste0("  figures -> ", normalizePath(FIG_ROOT, mustWork = FALSE)),
    paste0("  resume  -> ", normalizePath(CKPT, mustWork = FALSE)))
  writeLines(txt, out("10_summary.txt"))
  writeLines(capture.output(sessionInfo()), out("10_sessionInfo.txt"))
  message("\nPipeline complete. See ", out("10_headline_results.csv"))
}


###############################################################################
##  POSTER FIGURES  --  regenerate at print scale
##
##  Default ggplot output is sized for a screen. At A0, viewed from ~1.5 m, the
##  axis text is unreadable, the 0.3-pt gridlines vanish, and long subtitles get
##  clipped by the plot width. This rebuilds the two data figures with:
##
##    * base font size ~22 pt instead of 11
##    * thicker lines, larger points, visible gridlines
##    * subtitles moved into the poster caption (they were being truncated)
##    * annotation drawn INSIDE the panel rather than in the title area
##    * 300 dpi PNG at the exact column width
##
##  Run after the main pipeline, in the same session (needs the helpers and the
##  checkpoints). Writes into figures/ next to the poster HTML.
###############################################################################

suppressPackageStartupMessages({ library(ggplot2); library(pROC) })

FIGDIR <- "figures"; dir.create(FIGDIR, showWarnings = FALSE)

## column width on the A0 sheet is ~355 mm; figures sit at ~100% of it
COL_MM  <- 355
POSTER_DPI <- 300
mm2in <- function(mm) mm / 25.4

INK <- "#12232E"; SOFT <- "#4A5A63"; RULE <- "#C6CDC8"
TRAIN <- "#0F6E56"; DEG <- "#B4453F"; TARGET <- "#9A6A0B"; PAPER <- "#FFFFFF"

theme_poster <- function(base = 22) {
  theme_minimal(base_size = base, base_family = "sans") +
    theme(
      text             = element_text(colour = INK),
      plot.title       = element_text(size = base * 1.25, face = "bold",
                                      margin = margin(b = base * 0.5)),
      axis.title       = element_text(size = base * 1.02, colour = INK),
      axis.text        = element_text(size = base * 0.92, colour = SOFT),
      axis.title.x     = element_text(margin = margin(t = base * 0.5)),
      axis.title.y     = element_text(margin = margin(r = base * 0.5)),
      panel.grid.major = element_line(colour = RULE, linewidth = 0.5),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = PAPER, colour = NA),
      plot.background  = element_rect(fill = PAPER, colour = NA),
      legend.position  = "top",
      legend.text      = element_text(size = base * 0.95),
      legend.key.size  = unit(base * 0.9, "pt"),
      plot.margin      = margin(base * 0.7, base * 0.9, base * 0.5, base * 0.5)
    )
}

save_poster <- function(p, file, width_mm = COL_MM, ratio = 0.62) {
  ggsave(file.path(FIGDIR, file), p,
         width = mm2in(width_mm), height = mm2in(width_mm * ratio),
         dpi = POSTER_DPI, bg = PAPER)
  message("  wrote ", file.path(FIGDIR, file))
}

## ===========================================================================
## 1. Worst-case robustness vs panel size
##    The subtitle was being clipped mid-word on the poster; it now lives in
##    the figcaption instead, and the two series are labelled inside the panel.
## ===========================================================================
save_ckpt <- function(obj, name) {
  saveRDS(obj, file.path(CKPT, paste0(name, ".rds")))
  message("  [ckpt] saved ", name); invisible(obj)
}
load_ckpt <- function(name) {
  p <- file.path(CKPT, paste0(name, ".rds"))
  if (!file.exists(p)) stop("Missing checkpoint '", name, "'. Re-run that section.")
  message("  [ckpt] loaded ", name); readRDS(p)
}

CKPT <- "pipeline_v3_outputs/checkpoints"

s05 <- load_ckpt("s05_nested")
rb  <- s05$robustness_by_size
stopifnot(!is.null(rb), "worst_case_sens" %in% colnames(rb))

k_star <- s05$k_star
lab_x  <- max(rb$k) - 0.2

p1 <- ggplot(rb, aes(k, worst_case_sens)) +
  ## the chosen size, marked before anything else so it sits behind the data
  annotate("rect", xmin = k_star - 0.42, xmax = k_star + 0.42,
           ymin = -Inf, ymax = Inf, fill = TARGET, alpha = 0.10) +
  geom_hline(yintercept = TPP_SENS, linetype = "22", colour = TARGET, linewidth = 1.0) +
  geom_ribbon(aes(ymin = worst_case_sens - worst_case_se,
                  ymax = worst_case_sens + worst_case_se),
              fill = DEG, alpha = 0.18) +
  geom_line(aes(y = sens_mean), colour = TRAIN, linewidth = 1.1, linetype = "42") +
  geom_line(colour = DEG, linewidth = 1.6) +
  geom_point(colour = DEG, size = 3.6) +
  geom_point(data = rb[rb$k == k_star, ], colour = DEG, size = 6.4) +
  annotate("text", x = lab_x, y = max(rb$sens_mean), label = "clean",
           hjust = 1, vjust = -0.6, size = 7, colour = TRAIN, fontface = "bold") +
  annotate("text", x = lab_x, y = min(rb$worst_case_sens), label = "degraded",
           hjust = 1, vjust = 1.5, size = 7, colour = DEG, fontface = "bold") +
  annotate("text", x = 1, y = TPP_SENS, label = "WHO target 0.90",
           hjust = 0, vjust = -0.7, size = 6.4, colour = TARGET) +
  annotate("text", x = k_star, y = Inf, label = paste0("k = ", k_star),
           vjust = 1.6, size = 7, colour = TARGET, fontface = "bold") +
  scale_x_continuous(breaks = K_GRID) +
  labs(title = "Worst-case sensitivity vs panel size",
       x = "panel size (genes)", y = "sensitivity at 70% specificity") +
  theme_poster()
save_poster(p1, "poster_robustness_vs_size.png", ratio = 0.60)

## ===========================================================================
## 2. Missed India cases vs panel expression
##    The legend was ambiguous ("scored >= 0.10"); relabelled in plain words,
##    and the threshold line annotated inside the panel.
## ===========================================================================
s11 <- tryCatch(load_ckpt("s11_missed_cases"), error = function(e) NULL)
if (is.null(s11)) {
  message("  s11_missed_cases not found -- run the missed-cases section first.")
} else {
  atb <- s11$data[s11$data$truth == "ATB", ]
  atb$missed <- atb$prob < 0.10
  n_missed <- sum(atb$missed)
  
  p2 <- ggplot(atb, aes(panel_mean, prob)) +
    geom_hline(yintercept = 0.10, linetype = "22", colour = SOFT, linewidth = 0.9) +
    geom_point(aes(colour = missed), size = 5.4, alpha = 0.9) +
    scale_colour_manual(values = c(`FALSE` = SOFT, `TRUE` = DEG),
                        labels = c("detected", "missed by the panel"),
                        name = NULL) +
    annotate("text", x = min(atb$panel_mean), y = 0.10,
             label = "confidently missed below this line",
             hjust = 0, vjust = -0.7, size = 6.4, colour = SOFT) +
    annotate("text", x = min(atb$panel_mean), y = 0.97,
             label = paste0(n_missed, " of ", nrow(atb),
                            " confirmed active TB cases"),
             hjust = 0, vjust = 1, size = 7.2, colour = DEG, fontface = "bold") +
    scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
    labs(title = "Missed cases simply do not express the panel",
         x = "mean panel expression (z within India)",
         y = "predicted P(active TB)") +
    theme_poster()
  save_poster(p2, "poster_missed_cases.png", ratio = 0.58)
}

## ===========================================================================
## 3. Optional: external validation forest plot
##    Only produced if the finishing analyses have been run.
## ===========================================================================
s12 <- tryCatch(load_ckpt("s12_finishing"), error = function(e) NULL)
if (!is.null(s12) && !is.null(s12$intervals)) {
  iv <- s12$intervals
  iv$lab <- paste0(iv$model, "\n", iv$cohort, "  (n = ", iv$n, ")")
  iv$lab <- factor(iv$lab, levels = rev(iv$lab))
  p3 <- ggplot(iv, aes(auc, lab, colour = cohort)) +
    geom_vline(xintercept = 0.88, linetype = "22", colour = TARGET, linewidth = 1.0) +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.22, linewidth = 1.3) +
    geom_point(size = 5.2) +
    annotate("text", x = 0.88, y = 0.62, label = "Sweeney 2016, published",
             hjust = 0, vjust = 0, size = 6.2, colour = TARGET) +
    scale_colour_manual(values = c(India = DEG, GSE37250 = TRAIN), name = NULL) +
    labs(title = "External performance, 95% confidence intervals",
         x = "AUROC", y = NULL) +
    theme_poster() + theme(axis.text.y = element_text(size = 19, lineheight = 1.1))
  save_poster(p3, "poster_forest.png", ratio = 0.52)
}

message("\nDone. Figures are ", POSTER_DPI, " dpi at ", COL_MM, " mm wide.")
message("Copy figures/ next to poster_A0.html, then print to PDF at A0 landscape.")
