## ===========================================================================
##  validate_stable7.R  --  run ONCE
##
##  Scores the pre-registered Stable-7 panel on both sealed cohorts using
##  exactly the procedure Sections 08-09 already apply to Core-5: same final
##  fit, same locked threshold, same scaling, same Sweeney-3 benchmark, same
##  DeLong test. Nothing is re-tuned. The only change is which genes go in.
##
##  Requires PANEL_PREREGISTRATION.md to be countersigned and committed first.
##  The script refuses to run otherwise.
##
##  Usage, in a session with the pipeline sourced (all RUN flags FALSE):
##      source("validate_stable7.R")
## ===========================================================================

STABLE7 <- c("ENSG00000117228", "ENSG00000154451", "ENSG00000115415",
             "ENSG00000133106", "ENSG00000136514", "ENSG00000149131",
             "ENSG00000168062")

PREREG   <- "PANEL_PREREGISTRATION.md"
RESULTS  <- "STABLE7_RESULTS.md"


## === 0. Guards ==============================================================
## The scientific content of "run once" is enforced here, not by good intentions.

if (!file.exists(PREREG))
  stop("Commit ", PREREG, " before validating. The point of pre-registration\n",
       "  is that it exists before the result does.", call. = FALSE)

if (file.exists(RESULTS))
  stop(RESULTS, " already exists. This panel has been validated.\n",
       "  Re-running and keeping the better number is the failure mode this\n",
       "  whole exercise was built to avoid. Delete it deliberately, or\n",
       "  pre-register a new panel with a new date.", call. = FALSE)

stopifnot(length(STABLE7) == 7L, !anyDuplicated(STABLE7))


## === 1. Final model on discovery, threshold locked ==========================
## Identical to Section 08. The panel is fixed; only the gene set differs.

s03 <- load_ckpt("s03_integrated")
s05 <- load_ckpt("s05_nested")

PANEL     <- STABLE7
PANEL_SYM <- ens2sym(PANEL)
message("Validating Stable-7: ", paste(PANEL_SYM, collapse = ", "))

if (!all(PANEL %in% colnames(t(s03$logCPM))))
  stop("panel genes missing from discovery matrix: ",
       paste(setdiff(PANEL, colnames(t(s03$logCPM))), collapse = ", "))

Xd_log <- t(s03$logCPM)[, PANEL, drop = FALSE]
yd     <- factor(s03$disc_meta2$group, levels = c("LTBI", "ATB"))
cohort <- factor(s03$disc_meta2$cohort)

sc_disc <- fit_cohort_scaler(Xd_log, cohort)
Xd_std  <- apply_cohort_scaler(Xd_log, cohort, sc_disc)
final_model <- ridge_fit(Xd_std, yd)
prob_d <- ridge_prob(final_model, Xd_std)

LOCKED_THR <- locked_threshold(yd, prob_d, TPP_SPEC)
ss_d <- sens_spec_at(yd, prob_d, LOCKED_THR)
cat(sprintf("\nLocked threshold = %.4f (discovery fit: sens %.3f / spec %.3f)\n",
            LOCKED_THR, ss_d["sens"], ss_d["spec"]))
if (!is.finite(LOCKED_THR)) stop("locked threshold not finite; results would be NA")

## rank twin: scale-invariant, the cross-platform insurance
Xd_rank <- do.call(rbind, lapply(levels(cohort), function(l) {
  i <- cohort == l; r <- rankcols(Xd_log[i, , drop = FALSE])
  rownames(r) <- rownames(Xd_log)[i]; r }))[rownames(Xd_log), ]
m_rank <- ridge_fit(scale(Xd_rank), yd)

## The honest discovery figure is the NESTED one. Re-scoring this fixed panel
## on discovery returns ~1.000 whatever the cross-validation, because these
## genes were chosen on these samples for this separation.
disc_nested <- s05$curve$auc_mean[which.min(abs(s05$curve$k - length(PANEL)))]
cat(sprintf("Discovery AUROC (nested, k=%d): %.3f\n", length(PANEL), disc_nested))


## === 2. Cohort scorer =======================================================

score_cohort <- function(X_log, y, label) {
  X_z <- scale(X_log)                      # label-blind: cohort's own mean/sd
  X_r <- scale(rankcols(X_log))
  p_z <- ridge_prob(final_model, X_z)
  p_r <- ridge_prob(m_rank,      X_r)

  roc_z <- roc(y, p_z, levels = c("LTBI", "ATB"), direction = "<", quiet = TRUE)
  roc_r <- roc(y, p_r, levels = c("LTBI", "ATB"), direction = "<", quiet = TRUE)
  ci_z  <- as.numeric(ci.auc(roc_z))
  ss    <- sens_spec_at(y, p_z, LOCKED_THR)
  at70  <- coords(roc_z, x = TPP_SPEC, input = "specificity",
                  ret = "sensitivity", transpose = FALSE)

  cat(sprintf("\n============  %s (Stable-7)  ============\n", label))
  cat(sprintf("n = %d (ATB %d / LTBI %d)\n", length(y),
              sum(y == "ATB"), sum(y == "LTBI")))
  cat(sprintf("AUROC z-score : %.3f (95%% CI %.3f-%.3f)\n", ci_z[2], ci_z[1], ci_z[3]))
  cat(sprintf("AUROC rank    : %.3f\n", as.numeric(auc(roc_r))))
  cat(sprintf("At locked thr : sens %.3f / spec %.3f\n", ss["sens"], ss["spec"]))
  cat(sprintf("Sens at %d%% spec: %.3f\n", round(100 * TPP_SPEC),
              as.numeric(at70[[1]])))
  print(table(truth = y,
              pred = factor(ifelse(p_z >= LOCKED_THR, "ATB", "LTBI"),
                            levels = c("LTBI", "ATB"))))

  list(label = label, n = length(y), auc_z = ci_z[2], lo = ci_z[1], hi = ci_z[3],
       auc_rank = as.numeric(auc(roc_r)), sens = ss["sens"], spec = ss["spec"],
       roc = roc_z, prob = p_z, y = y)
}


## === 3. Sweeney-3 benchmark, as published ===================================
## Fixed weights, never refitted. Two directions: GBP5 and DUSP3 up, KLF2 down.

sweeney_score <- function(X_log, sym) {
  need <- c("GBP5", "DUSP3", "KLF2")
  if (!all(need %in% sym)) { message("  Sweeney-3 genes absent; skipping"); return(NULL) }
  z <- scale(X_log)
  colnames(z) <- sym
  z[, "GBP5"] + z[, "DUSP3"] - z[, "KLF2"]
}

compare_delong <- function(res, sw, label) {
  if (is.null(sw)) return(invisible(NULL))
  roc_s <- roc(res$y, sw, levels = c("LTBI", "ATB"), direction = "<", quiet = TRUE)
  tt <- roc.test(res$roc, roc_s, method = "delong", paired = TRUE)
  cat(sprintf("\n%s -- Stable-7 %.3f vs Sweeney-3 %.3f, paired DeLong p = %.4f\n",
              label, as.numeric(auc(res$roc)), as.numeric(auc(roc_s)), tt$p.value))
  invisible(list(auc_sweeney = as.numeric(auc(roc_s)), p = tt$p.value))
}


## === 4. India (GSE101705) ===================================================

Xi_counts <- s03$val_counts
yi <- factor(s03$val_meta$group, levels = c("LTBI", "ATB"))
if (!all(PANEL %in% rownames(Xi_counts)))
  stop("panel genes missing from India: ",
       paste(setdiff(PANEL, rownames(Xi_counts)), collapse = ", "))

Xi_log <- t(cpm(Xi_counts, log = TRUE))[, PANEL, drop = FALSE]
res_i  <- score_cohort(Xi_log, yi, "INDIA GSE101705")

sw_ens <- sym2ens(c("GBP5", "DUSP3", "KLF2"))
sw_i <- if (all(sw_ens %in% rownames(Xi_counts)))
  sweeney_score(t(cpm(Xi_counts, log = TRUE))[, sw_ens, drop = FALSE],
                c("GBP5", "DUSP3", "KLF2")) else NULL
cmp_i <- compare_delong(res_i, sw_i, "India")


## === 5. GSE37250 (Kaforou, microarray) ======================================
## Reuses the probe mapping already checkpointed by Section 09 so the two
## panels are compared on identically processed data.

s09 <- tryCatch(load_ckpt("s09_gse37250"), error = function(e) NULL)
if (is.null(s09) || is.null(s09$expr_matched)) {
  message("\nNo s09 checkpoint with a matched matrix. Re-run Section 09 for\n",
          "Core-5 first, or adapt its probe-mapping block here. Skipping.")
  res_k <- NULL; cmp_k <- NULL
} else {
  Xk_all <- s09$expr_matched            # samples x genes, symbols as colnames
  yk     <- s09$y
  miss <- setdiff(PANEL_SYM, colnames(Xk_all))
  if (length(miss))
    stop("panel symbols absent from GSE37250: ", paste(miss, collapse = ", "),
         "\n  Map them by hand rather than substituting genes -- substituting\n",
         "  after pre-registration would break the lock.")
  res_k <- score_cohort(Xk_all[, PANEL_SYM, drop = FALSE], yk, "GSE37250 MALAWI/S.AFRICA")
  sw_k  <- if (all(c("GBP5","DUSP3","KLF2") %in% colnames(Xk_all)))
    sweeney_score(Xk_all[, c("GBP5","DUSP3","KLF2")], c("GBP5","DUSP3","KLF2")) else NULL
  cmp_k <- compare_delong(res_k, sw_k, "GSE37250")
}


## === 6. Side by side with Core-5 ============================================
## Pulled from the existing checkpoints, not recomputed.

s08 <- tryCatch(load_ckpt("s08_india"), error = function(e) NULL)
cat("\n\n================ STABLE-7 vs CORE-5 ================\n")
cat(sprintf("%-26s %10s %10s\n", "", "Core-5", "Stable-7"))
cat(sprintf("%-26s %10s %10.3f\n", "India AUROC",
            if (!is.null(s08)) sprintf("%.3f", s08$auc) else "-", res_i$auc_z))
if (!is.null(res_k))
  cat(sprintf("%-26s %10s %10.3f\n", "GSE37250 AUROC",
              if (!is.null(s09)) sprintf("%.3f", s09$auc_z) else "-", res_k$auc_z))
cat("\nDerivation order: Core-5 first (frozen, then found to rest on the\n",
    "dropout defect), Stable-7 second. Report both, in that order.\n")


## === 7. Write the record ====================================================

con <- file(RESULTS, "w")
writeLines(c(
  "# Stable-7 validation results",
  "",
  sprintf("Run %s. Pre-registration: %s (locked before this ran).", Sys.Date(), PREREG),
  sprintf("Panel: %s", paste(PANEL_SYM, collapse = ", ")),
  sprintf("Locked threshold: %.4f", LOCKED_THR),
  sprintf("Discovery AUROC (nested, k=%d): %.3f", length(PANEL), disc_nested),
  "",
  "| Cohort | n | AUROC (z) | 95% CI | AUROC (rank) | Sens | Spec |",
  "|---|---|---|---|---|---|---|",
  sprintf("| %s | %d | %.3f | %.3f-%.3f | %.3f | %.3f | %.3f |",
          res_i$label, res_i$n, res_i$auc_z, res_i$lo, res_i$hi,
          res_i$auc_rank, res_i$sens, res_i$spec),
  if (!is.null(res_k))
    sprintf("| %s | %d | %.3f | %.3f-%.3f | %.3f | %.3f | %.3f |",
            res_k$label, res_k$n, res_k$auc_z, res_k$lo, res_k$hi,
            res_k$auc_rank, res_k$sens, res_k$spec) else NULL,
  "",
  "## Against Sweeney-3 (paired DeLong)",
  if (!is.null(cmp_i)) sprintf("- India: Sweeney-3 %.3f, p = %.4f",
                               cmp_i$auc_sweeney, cmp_i$p) else "- India: not computed",
  if (!is.null(cmp_k)) sprintf("- GSE37250: Sweeney-3 %.3f, p = %.4f",
                               cmp_k$auc_sweeney, cmp_k$p) else NULL,
  "",
  "## Predictions made before unsealing",
  "See section 6 of the pre-registration. Score each as met or not met, here,",
  "before writing any interpretation."
), con)
close(con)

saveRDS(list(panel = PANEL, panel_sym = PANEL_SYM, thr = LOCKED_THR,
             india = res_i, kaforou = res_k, date = Sys.time()),
        file.path(ROOT, "stable7_validation.rds"))

cat("\nWritten ", RESULTS, ". Score your predictions before interpreting.\n", sep = "")
