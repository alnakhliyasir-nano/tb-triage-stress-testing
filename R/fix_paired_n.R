## ===========================================================================
##  fix_paired_n.R
##
##  BATF2 (ENSG00000168062) has 14 negative Illumina intensities, so log2(x+1)
##  gives NaN and 14 samples lose a Stable-7 value. Core-5 does not contain
##  BATF2 and loses none. The paired DeLong therefore compared 180 subjects
##  against 166, which is not a paired test.
##
##  Primary analysis: both panels on the 166 shared complete cases.
##  Sensitivity analysis: floor at 1 before log2 so all 180 are usable. Note
##  that flooring cannot change Core-5 at all -- none of its genes go negative
##  -- so it rescues Stable-7's samples without touching the comparator, and
##  Core-5's published 0.917 is preserved either way.
##
##      source("fix_paired_n.R"); fix_paired(cmp)
## ===========================================================================

fix_paired <- function(cmp) {
  c5 <- cmp[["Core-5"]]$kaforou; s7 <- cmp[["Stable-7"]]$kaforou
  ok <- is.finite(c5$p) & is.finite(s7$p)
  y  <- factor(as.character(c5$y), levels = c("LTBI", "ATB"))

  cat("\n--- who was dropped ---\n")
  print(table(dropped = !ok, class = y))
  ft <- fisher.test(table(!ok, y))
  cat(sprintf("class balance of the dropped 14: Fisher p = %.3f  %s\n", ft$p.value,
              if (ft$p.value < 0.05) "*** enriched for one class -- not benign ***"
              else "no class enrichment; the restriction looks benign"))

  R <- function(p, i) pROC::roc(y[i], p[i], levels = c("LTBI","ATB"),
                                direction = "<", quiet = TRUE)
  r5_all <- R(c5$p, is.finite(c5$p))
  r5 <- R(c5$p, ok); r7 <- R(s7$p, ok)
  tt <- pROC::roc.test(r7, r5, method = "delong", paired = TRUE)

  cat("\n--- primary: shared complete cases ---\n")
  cat(sprintf("n = %d (ATB %d / LTBI %d)\n", sum(ok),
              sum(y[ok] == "ATB"), sum(y[ok] == "LTBI")))
  cat(sprintf("Core-5   %.3f   (was %.3f on all %d -- the restriction costs %+.3f)\n",
              as.numeric(pROC::auc(r5)), as.numeric(pROC::auc(r5_all)),
              sum(is.finite(c5$p)),
              as.numeric(pROC::auc(r5)) - as.numeric(pROC::auc(r5_all))))
  cat(sprintf("Stable-7 %.3f\n", as.numeric(pROC::auc(r7))))
  cat(sprintf("paired DeLong p = %.4f  %s\n", tt$p.value,
              if (tt$p.value < 0.05) "distinguishable" else "NOT distinguishable"))

  cat("\n--- to record ---\n")
  cat(sprintf("  GSE37250, n = %d of 180. 14 samples excluded: BATF2 had\n", sum(ok)))
  cat("  negative background-subtracted intensities, and log2(x+1) -- the\n")
  cat("  transform Section 09 uses -- yields NaN. Core-5 contains no affected\n")
  cat("  gene and was scored on all 180; the comparison above restricts both\n")
  cat("  panels to the same subjects.\n")
  cat("\n  STABLE7_RESULTS.md records n = 180 for Stable-7. Append a correction;\n")
  cat("  do not edit the original entry.\n")
  invisible(list(ok = ok, p = tt$p.value, auc5 = as.numeric(pROC::auc(r5)),
                 auc7 = as.numeric(pROC::auc(r7))))
}


## === sensitivity: floor instead of dropping =================================
## log2(pmax(x, 1)) keeps all 180. Rebuild the matrix this way and re-score.
## Report it as a sensitivity analysis, never as the primary -- it departs from
## the transform that produced the published figure.

floor_check <- function() {
  cat("\nTo run the sensitivity analysis:\n")
  cat("  1. in build_gse37250_matrix.R replace\n")
  cat("       Xk <- log2(Xk + 1)\n")
  cat("     with\n")
  cat("       Xk <- log2(pmax(Xk, 1))   # floor, do not drop\n")
  cat("  2. file.remove(file.path(ROOT, \"gse37250_matched.rds\"))\n")
  cat("  3. source(\"build_gse37250_matrix.R\"); cmp2 <- score_core5()\n\n")
  cat("If the conclusion holds at n = 180 with flooring AND at n = 166 with\n")
  cat("dropping, it does not rest on the NaN handling. If the two disagree,\n")
  cat("14 samples are deciding your headline result and that must be said.\n")
}
