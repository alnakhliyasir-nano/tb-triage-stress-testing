###############################################################################
##  SECTION 12 (add-on)  --  FINISHING ANALYSES
##
##  Two things the main pipeline does not do, both needed before submission.
##
##  1. CONFIDENCE INTERVALS on the external AUROCs. India has n = 44; a point
##     estimate alone invites the reader to compare it with GSE37250 (n = 180)
##     as though the two were equally precise. They are not.
##
##  2. A FAIR SWEENEY BENCHMARK. The pipeline currently scores the Sweeney genes
##     by refitting ridge on them inside each fold. That is a 3-gene model USING
##     Sweeney's genes -- it is not Sweeney's signature, which has fixed weights
##     and is never refitted:
##
##         TB score = (log GBP5 + log DUSP3) / 2 - log KLF2
##
##     Refitting can only flatter the benchmark, so comparing against it
##     understates how the published signature would really perform. Both are
##     computed here so the difference is visible.
##
##     Published performance for reference (Sweeney 2016, Lancet Respir Med):
##     ATB vs LTBI, AUC 0.88 (95% CI 0.84-0.92) across 8 validation datasets.
##
##  Run after Section 09, in the same session. Requires pROC.
###############################################################################

section("12", "Finishing analyses: intervals and a fair Sweeney benchmark")
s03 <- load_ckpt("s03_integrated")
s08 <- load_ckpt("s08_india"); s09 <- load_ckpt("s09_gse37250")

## --- Sweeney's published fixed-weight score -----------------------------
## No fitting, no training data, no cohort scaler beyond the log transform.
## This is the whole point of the signature: it ports onto a cartridge because
## the weights are +0.5, +0.5, -1 and nothing else.
sweeney_score <- function(X_log, symbols) {
  need <- c("GBP5", "DUSP3", "KLF2")
  if (!all(need %in% symbols)) return(NULL)
  colnames(X_log) <- symbols
  as.numeric((X_log[, "GBP5"] + X_log[, "DUSP3"]) / 2 - X_log[, "KLF2"])
}

sw_ens <- s03$sweeney_ens
sw_sym <- ens2sym(sw_ens)
cat("\nSweeney genes resolved:", paste(sw_sym, collapse = ", "), "\n")

## --- INDIA ---------------------------------------------------------------
Xi_counts <- s03$val_counts
yi <- s08$india_truth
have_i <- all(sw_ens %in% rownames(Xi_counts))
cat("All three Sweeney genes present in India:", have_i, "\n")

results <- list()
add_res <- function(cohort, model, auc_obj, n) {
  ci <- as.numeric(ci.auc(auc_obj))          # DeLong by default
  results[[length(results) + 1]] <<- data.frame(
    cohort = cohort, model = model, n = n,
    auc = round(as.numeric(auc(auc_obj)), 3),
    lower = round(ci[1], 3), upper = round(ci[3], 3),
    width = round(ci[3] - ci[1], 3))
}

roc_panel_i <- s08$roc_india
add_res("India", paste0("Our panel (k=", length(s08$core), ")"),
        roc_panel_i, length(yi))

roc_sw_i <- NULL
if (have_i) {
  Xi_log <- t(cpm(Xi_counts, log = TRUE))[, sw_ens, drop = FALSE]
  sc_i <- sweeney_score(Xi_log, sw_sym)
  roc_sw_i <- roc(yi, sc_i, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
  add_res("India", "Sweeney-3 (published weights)", roc_sw_i, length(yi))
}

## --- GSE37250 ------------------------------------------------------------
## Re-fetch: the checkpoint stored predictions, not the expression matrix.
gse <- getGEO("GSE37250", GSEMatrix = TRUE, getGPL = TRUE)[[1]]
expr <- exprs(gse); pd <- pData(gse); fd <- fData(gse)
dis_col <- grep("disease state|disease:ch1|group:ch1", colnames(pd),
                value = TRUE, ignore.case = TRUE)[1]
hiv_col <- grep("hiv", colnames(pd), value = TRUE, ignore.case = TRUE)[1]
dis <- tolower(as.character(pd[[dis_col]])); hiv <- tolower(as.character(pd[[hiv_col]]))
grp <- rep(NA_character_, length(dis))
grp[grepl("active", dis)] <- "ATB"; grp[grepl("latent", dis)] <- "LTBI"
keep <- !is.na(grp) & grepl("negative|neg", hiv)
expr_k <- expr[, keep, drop = FALSE]
yk <- factor(grp[keep], levels = c("LTBI","ATB"))

sym_col <- grep("symbol|ILMN_Gene|gene.?symbol", colnames(fd),
                value = TRUE, ignore.case = TRUE)[1]
probe_sym <- setNames(as.character(fd[[sym_col]]), rownames(fd))
pick_probe <- function(gene) {
  pr <- intersect(names(probe_sym)[probe_sym == gene], rownames(expr_k))
  if (!length(pr)) return(NA_character_)
  if (length(pr) == 1) return(pr)
  pr[which.max(rowMeans(expr_k[pr, , drop = FALSE]))]
}
sw_probes <- vapply(c("GBP5","DUSP3","KLF2"), pick_probe, character(1))
cat("\nSweeney genes on the GSE37250 array:\n"); print(sw_probes)

roc_panel_k <- roc(s09$truth, s09$prob_z, levels = c("LTBI","ATB"),
                   direction = "<", quiet = TRUE)
add_res("GSE37250", paste0("Our panel (k=", length(s08$core), ")"),
        roc_panel_k, length(yk))

roc_sw_k <- NULL
if (!any(is.na(sw_probes))) {
  Xk_sw <- t(expr_k[sw_probes, , drop = FALSE])
  if (max(Xk_sw, na.rm = TRUE) > 100) Xk_sw <- log2(Xk_sw + 1)
  sc_k <- sweeney_score(Xk_sw, c("GBP5","DUSP3","KLF2"))
  roc_sw_k <- roc(yk, sc_k, levels = c("LTBI","ATB"), direction = "<", quiet = TRUE)
  add_res("GSE37250", "Sweeney-3 (published weights)", roc_sw_k, length(yk))
} else {
  cat("  Not all Sweeney genes have probes -- benchmark skipped for this cohort.\n")
}

res_tbl <- do.call(rbind, results)
cat("\n===== AUROC with 95% confidence intervals (DeLong) =====\n")
print(res_tbl, row.names = FALSE)
cat("\nPublished reference: Sweeney 2016, ATB vs LTBI, AUC 0.88 (0.84-0.92),\n")
cat("across eight independent validation datasets.\n")
write.csv(res_tbl, out("12_auroc_confidence_intervals.csv"), row.names = FALSE)

## --- paired comparison on the SAME samples -------------------------------
## DeLong's test for two correlated ROC curves. Correlated because both models
## score the same patients -- an unpaired test would be wrong here.
cat("\n===== Our panel vs Sweeney-3, same samples (DeLong paired) =====\n")
cmp_rows <- list()
if (!is.null(roc_sw_i)) {
  t_i <- roc.test(roc_panel_i, roc_sw_i, method = "delong", paired = TRUE)
  cat(sprintf("India   : ours %.3f vs Sweeney %.3f | difference %+.3f, p = %.3f\n",
              as.numeric(auc(roc_panel_i)), as.numeric(auc(roc_sw_i)),
              as.numeric(auc(roc_panel_i)) - as.numeric(auc(roc_sw_i)), t_i$p.value))
  cmp_rows[[1]] <- data.frame(cohort = "India",
                              ours = round(as.numeric(auc(roc_panel_i)), 3),
                              sweeney = round(as.numeric(auc(roc_sw_i)), 3),
                              p_delong = signif(t_i$p.value, 3))
}
if (!is.null(roc_sw_k)) {
  t_k <- roc.test(roc_panel_k, roc_sw_k, method = "delong", paired = TRUE)
  cat(sprintf("GSE37250: ours %.3f vs Sweeney %.3f | difference %+.3f, p = %.3f\n",
              as.numeric(auc(roc_panel_k)), as.numeric(auc(roc_sw_k)),
              as.numeric(auc(roc_panel_k)) - as.numeric(auc(roc_sw_k)), t_k$p.value))
  cmp_rows[[2]] <- data.frame(cohort = "GSE37250",
                              ours = round(as.numeric(auc(roc_panel_k)), 3),
                              sweeney = round(as.numeric(auc(roc_sw_k)), 3),
                              p_delong = signif(t_k$p.value, 3))
}
if (length(cmp_rows)) {
  cmp_tbl <- do.call(rbind, cmp_rows)
  write.csv(cmp_tbl, out("12_panel_vs_sweeney.csv"), row.names = FALSE)
  cat("\nA non-significant p means the two signatures are indistinguishable at\n")
  cat("these sample sizes -- which is the honest conclusion to report, not that\n")
  cat("one 'beat' the other on a point estimate.\n")
}

## --- bootstrap intervals for sens/spec at the locked threshold -----------
## Sens/spec at a FIXED threshold are proportions on small samples, so their
## intervals are wide. Bootstrapping the samples (not the threshold, which is
## locked) is the honest way to show that.
boot_sens_spec <- function(truth, prob, thr, B = 2000) {
  n <- length(truth)
  m <- replicate(B, {
    i <- sample(n, n, replace = TRUE)
    if (length(unique(truth[i])) < 2) return(c(NA, NA))
    sens_spec_at(truth[i], prob[i], thr)
  })
  data.frame(
    sens = sens_spec_at(truth, prob, thr)["sens"],
    sens_lo = quantile(m[1, ], 0.025, na.rm = TRUE),
    sens_hi = quantile(m[1, ], 0.975, na.rm = TRUE),
    spec = sens_spec_at(truth, prob, thr)["spec"],
    spec_lo = quantile(m[2, ], 0.025, na.rm = TRUE),
    spec_hi = quantile(m[2, ], 0.975, na.rm = TRUE),
    row.names = NULL)
}
if (is.finite(s08$locked_threshold)) {
  ss_i <- boot_sens_spec(yi, s08$india_prob, s08$locked_threshold)
  ss_k <- boot_sens_spec(s09$truth, s09$prob_z, s08$locked_threshold)
  ss <- rbind(cbind(cohort = "India", round(ss_i, 3)),
              cbind(cohort = "GSE37250", round(ss_k, 3)))
  cat("\n===== Sensitivity / specificity at the LOCKED threshold (bootstrap 95% CI) =====\n")
  print(ss, row.names = FALSE)
  cat(sprintf("\nWHO triage TPP requires sens >= %.2f and spec >= %.2f.\n",
              TPP_SENS, TPP_SPEC))
  cat("Judge against the interval, not the point estimate.\n")
  write.csv(ss, out("12_sens_spec_intervals.csv"), row.names = FALSE)
} else {
  cat("\nLocked threshold is not finite -- run the fixed Section 08 first.\n")
}

## --- figure: everything on one axis --------------------------------------
p_ci <- ggplot(res_tbl, aes(x = auc, y = interaction(model, cohort, sep = " | "),
                            colour = cohort)) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.18, linewidth = 0.7) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0.88, linetype = "dashed", colour = COL_WARN) +
  annotate("text", x = 0.88, y = 0.6, label = " Sweeney 2016 published (0.88)",
           hjust = 0, size = 3, colour = COL_WARN) +
  scale_colour_manual(values = c(India = COL_ALT, GSE37250 = COL_MAIN)) +
  labs(title = "External performance with 95% confidence intervals",
       subtitle = "overlapping intervals mean the point estimates should not be ranked",
       x = "AUROC", y = NULL, colour = NULL) +
  theme_proj() + theme(legend.position = "top")
save_fig(p_ci, "12_auroc_intervals.png", w = 8, h = 4.5)

save_ckpt(list(intervals = res_tbl,
               comparison = if (length(cmp_rows)) cmp_tbl else NULL,
               sens_spec = if (exists("ss")) ss else NULL), "s12_finishing")

cat("\nFOR THE WRITE-UP: the published Sweeney signature achieved AUC 0.88\n")
cat("(0.84-0.92) against latent TB. If your intervals overlap that, the honest\n")
cat("claim is parity with the field standard at a comparable panel size --\n")
cat("not superiority, and not failure.\n")
