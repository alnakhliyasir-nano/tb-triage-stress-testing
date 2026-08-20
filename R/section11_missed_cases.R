###############################################################################
##  SECTION 11 (add-on)  --  WHICH TB DOES THE SIGNATURE MISS?
##
##  Four active-TB samples in the India cohort score below P(ATB) = 0.1: not
##  borderline, confidently wrong. If they share a clinical feature, the finding
##  is about WHICH active TB an interferon signature detects -- which matters
##  more for deployment than the AUROC does.
##
##  TWO DESIGN CHOICES, both because n = 4 events is almost no power:
##   1. The outcome is the CONTINUOUS predicted probability within the 28 ATB
##      samples, not a binary misclassified/not label. That uses all 28.
##   2. Everything here is EXPLORATORY and hypothesis-generating. Raw p-values
##      are reported next to FDR-adjusted ones, and effect sizes are given
##      because at this sample size a p-value alone means very little.
##
##  Run after Section 08. Requires: pipeline checkpoints s03, s08.
###############################################################################

section("11", "Which TB does the signature miss? (exploratory)")
s03 <- load_ckpt("s03_integrated"); s08 <- load_ckpt("s08_india")

## --- 1. recover the FULL phenotype table --------------------------------
## Checkpoints kept only sample_id / gsm / group, so re-fetch the metadata.
## Metadata only -- no expression values, nothing that changes any model.
gse_i <- getGEO("GSE101705", GSEMatrix = TRUE, getGPL = FALSE)[[1]]
pd_i  <- Biobase::pData(gse_i)

cat("\n===== What phenotype data does GSE101705 actually carry? =====\n")
ch_cols <- grep("ch1|characteristic|title|source", colnames(pd_i),
                value = TRUE, ignore.case = TRUE)
for (cc in ch_cols) {
  v <- pd_i[[cc]]
  u <- unique(as.character(v))
  cat(sprintf("\n%-34s  %d unique value(s)\n", cc, length(u)))
  if (length(u) <= 12) print(table(as.character(v), useNA = "ifany"))
  else cat("   e.g. ", paste(head(u, 4), collapse = " | "), " ...\n")
}
cat("\nColumns with only one value carry no information and are ignored below.\n")

## --- 2. join predictions to metadata ------------------------------------
meta_i <- s03$val_meta
stopifnot(length(s08$india_prob) == nrow(meta_i))
dat <- data.frame(sample_id = meta_i$sample_id, gsm = meta_i$gsm,
                  truth = s08$india_truth, prob = as.numeric(s08$india_prob),
                  stringsAsFactors = FALSE)
key <- match(dat$gsm, rownames(pd_i))
stopifnot(!anyNA(key))
for (cc in ch_cols) dat[[cc]] <- as.character(pd_i[[cc]])[key]

## technical covariates -- a "biological" finding that is really sequencing
## depth would be embarrassing, so test them explicitly
cnt_i <- s03$val_counts
dat$lib_size    <- colSums(cnt_i)[dat$sample_id]
dat$n_detected  <- colSums(cnt_i > 0)[dat$sample_id]

dat$misclassified <- dat$truth == "ATB" & dat$prob < 0.10
atb <- dat[dat$truth == "ATB", ]
cat(sprintf("\nATB samples: %d | scoring below 0.10: %d\n",
            nrow(atb), sum(atb$prob < 0.10)))
cat("Lowest-scoring ATB samples:\n")
print(head(atb[order(atb$prob), c("sample_id","prob", ch_cols[1])], 6),
      row.names = FALSE)

## --- 3. test every informative variable against the SCORE ---------------
## Continuous outcome (prob within ATB) rather than the 4-event binary label.
testable <- c(ch_cols, "lib_size", "n_detected")
res <- do.call(rbind, lapply(testable, function(cc) {
  v <- atb[[cc]]
  if (all(is.na(v)) || length(unique(v[!is.na(v)])) < 2) return(NULL)

  ## numeric-looking strings (age, counts) -> correlation
  vn <- suppressWarnings(as.numeric(v))
  if (!any(is.na(vn)) && length(unique(vn)) > 4) {
    ct <- suppressWarnings(cor.test(vn, atb$prob, method = "spearman"))
    return(data.frame(variable = cc, type = "continuous", n = sum(!is.na(vn)),
                      effect = sprintf("rho = %+.2f", unname(ct$estimate)),
                      p = ct$p.value))
  }
  ## categorical with exactly 2 levels -> Wilcoxon + median difference
  f <- factor(v)
  if (nlevels(f) == 2) {
    a <- atb$prob[f == levels(f)[1]]; b <- atb$prob[f == levels(f)[2]]
    if (length(a) < 3 || length(b) < 3) return(NULL)
    wt <- suppressWarnings(wilcox.test(a, b))
    return(data.frame(variable = cc, type = "binary",
                      n = paste0(length(a), "/", length(b)),
                      effect = sprintf("median %.2f vs %.2f", median(a), median(b)),
                      p = wt$p.value))
  }
  ## 3+ levels -> Kruskal-Wallis
  if (nlevels(f) >= 3 && min(table(f)) >= 3) {
    kt <- suppressWarnings(kruskal.test(atb$prob ~ f))
    return(data.frame(variable = cc, type = paste0(nlevels(f), " groups"),
                      n = paste(table(f), collapse = "/"),
                      effect = sprintf("range of medians %.2f",
                                       diff(range(tapply(atb$prob, f, median)))),
                      p = kt$p.value))
  }
  NULL
}))

if (is.null(res) || !nrow(res)) {
  cat("\nNo testable covariate has enough variation. GSE101705 may carry only\n")
  cat("condition labels -- in which case say so: the misclassified samples\n")
  cat("cannot be characterised from the deposited metadata.\n")
} else {
  res$p_adj <- p.adjust(res$p, method = "BH")
  res <- res[order(res$p), ]
  cat("\n===== What predicts a LOW score among true ATB cases? =====\n")
  cat("Outcome = predicted P(ATB); exploratory, n = 28, read effect sizes not stars\n\n")
  print(res, row.names = FALSE)
  write.csv(res, out("11_india_misclassification_tests.csv"), row.names = FALSE)

  ## --- 4. plot the strongest candidate ----------------------------------
  top <- res$variable[1]
  v <- atb[[top]]
  vn <- suppressWarnings(as.numeric(v))
  p_top <- if (!any(is.na(vn)) && length(unique(vn)) > 4) {
    ggplot(data.frame(x = vn, prob = atb$prob), aes(x, prob)) +
      geom_point(size = 2.4, colour = COL_ALT, alpha = 0.85) +
      geom_smooth(method = "lm", se = TRUE, colour = COL_MAIN, linewidth = 0.6) +
      geom_hline(yintercept = 0.10, linetype = "dotted") +
      labs(title = paste0("Predicted P(ATB) vs ", top, " (true ATB cases only)"),
           subtitle = "dotted = the 0.10 line below which cases are confidently missed",
           x = top, y = "predicted P(ATB)") + theme_proj()
  } else {
    ggplot(data.frame(g = factor(v), prob = atb$prob), aes(g, prob)) +
      geom_boxplot(fill = "grey92", width = 0.55, outlier.shape = NA) +
      geom_jitter(width = 0.12, size = 2.2, colour = COL_ALT, alpha = 0.85) +
      geom_hline(yintercept = 0.10, linetype = "dotted") +
      labs(title = paste0("Predicted P(ATB) by ", top, " (true ATB cases only)"),
           subtitle = "dotted = the 0.10 line below which cases are confidently missed",
           x = top, y = "predicted P(ATB)") +
      theme_proj() + theme(axis.text.x = element_text(angle = 20, hjust = 1))
  }
  save_fig(p_top, "11_india_missed_cases_top_covariate.png", w = 7, h = 4.5)
}

## --- 5. is it the PANEL or the SAMPLE? -----------------------------------
## If the missed cases have low panel expression AND normal library size, the
## signature genuinely is not elevated in them -- a biological subgroup. If
## their libraries are also odd, it is a technical artefact and the biological
## reading is unsafe.
Xi_z <- scale(t(cpm(cnt_i, log = TRUE))[, s08$core, drop = FALSE])
colnames(Xi_z) <- s08$core_sym
panel_df <- data.frame(sample_id = rownames(Xi_z),
                       panel_mean = rowMeans(Xi_z),
                       stringsAsFactors = FALSE)
dat <- merge(dat, panel_df, by = "sample_id", all.x = TRUE)
atb <- dat[dat$truth == "ATB", ]

cat("\n===== Missed cases: biology or technical artefact? =====\n")
cmp <- data.frame(
  group = c("ATB, scored >= 0.10", "ATB, scored < 0.10"),
  n = c(sum(atb$prob >= 0.10), sum(atb$prob < 0.10)),
  mean_panel_z = round(c(mean(atb$panel_mean[atb$prob >= 0.10]),
                         mean(atb$panel_mean[atb$prob <  0.10])), 3),
  median_libM = round(c(median(atb$lib_size[atb$prob >= 0.10]),
                        median(atb$lib_size[atb$prob <  0.10])) / 1e6, 1),
  median_genes = c(median(atb$n_detected[atb$prob >= 0.10]),
                   median(atb$n_detected[atb$prob <  0.10])))
print(cmp, row.names = FALSE)
cat("\nLow panel z AND normal library size -> a real biological subgroup whose\n")
cat("interferon response is not elevated. Odd library size too -> technical,\n")
cat("and no biological claim should be made.\n")

p_bio <- ggplot(atb, aes(panel_mean, prob)) +
  geom_point(aes(colour = prob < 0.10), size = 2.6, alpha = 0.9) +
  scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = COL_ALT),
                      labels = c("scored >= 0.10", "missed"), name = NULL) +
  geom_hline(yintercept = 0.10, linetype = "dotted") +
  labs(title = "Are missed ATB cases simply not expressing the panel?",
       subtitle = "true ATB cases only; x = mean panel z-score within India",
       x = "mean panel expression (z)", y = "predicted P(ATB)") +
  theme_proj() + theme(legend.position = "top")
save_fig(p_bio, "11_india_missed_cases_panel_expression.png", w = 7, h = 4.5)

write.csv(dat[order(dat$prob), ], out("11_india_sample_level.csv"), row.names = FALSE)
save_ckpt(list(data = dat, tests = if (exists("res")) res else NULL,
               comparison = cmp), "s11_missed_cases")

cat("\nNOTE FOR THE WRITE-UP: this is exploratory. With 4 confidently-missed\n")
cat("cases, no result here is confirmatory. The honest framing is 'the missed\n")
cat("cases share X, suggesting the signature detects Y, which warrants testing\n")
cat("in a cohort powered for it' -- not 'the signature misses X'.\n")
