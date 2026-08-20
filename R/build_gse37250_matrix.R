## ===========================================================================
##  build_gse37250_matrix.R
##
##  Section 09 never saved its expression matrix -- save_ckpt keeps auc_z,
##  sens, spec, truth and prob_z, but Xk is built inside the block and lost.
##  This rebuilds it, mapped to Stable-7's symbols instead of Core-5's.
##
##  The download and probe rules are Section 09's, unchanged: same phenotype
##  filter (HIV-negative, ATB or LTBI), same highest-expressed-probe-per-gene
##  rule, same log2 guard. Only the gene list differs, which is the point.
##
##  Run once, then run complete_stable7_gse37250.R.
## ===========================================================================

library(GEOquery); library(Biobase)

STABLE7 <- c("ENSG00000117228", "ENSG00000154451", "ENSG00000115415",
             "ENSG00000133106", "ENSG00000136514", "ENSG00000149131",
             "ENSG00000168062")
CORE5_SYM <- c("GBP1", "EPSTI1", "STAT2", "GBP6", "FCGR1A")

## The UNION of both panels. Core-5 and Stable-7 must be scored on one matrix
## with one probe mapping, or the paired DeLong compares two different
## processings of the array rather than two panels.
PANEL_SYM <- union(CORE5_SYM, ens2sym(STABLE7))
PANEL     <- unname(load_ckpt("s03_integrated")$sym2ens[PANEL_SYM])
if (anyNA(PANEL)) stop("symbols did not resolve: ",
                       paste(PANEL_SYM[is.na(PANEL)], collapse = ", "))
cat("Mapping", length(PANEL_SYM), "genes (Core-5 + Stable-7):",
    paste(PANEL_SYM, collapse = ", "), "\n")

## How to handle negative Illumina intensities.
##   FALSE (default) : log2(x + 1) -- exactly what Section 09 does. Negatives
##                     become NaN and those samples drop out.
##   TRUE            : log2(pmax(x, 1)) -- floor at the bottom of the scale.
##                     Below-detection is LOW, not MISSING.
## Set FLOOR_NEGATIVES <- TRUE BEFORE sourcing this file to switch.
if (!exists("FLOOR_NEGATIVES")) FLOOR_NEGATIVES <- FALSE
cat("negative-value handling:",
    if (FLOOR_NEGATIVES) "FLOOR (sensitivity analysis)" else "DROP (matches Section 09)", "\n")

OUT <- file.path(ROOT, "gse37250_matched.rds")
if (file.exists(OUT))
  stop(OUT, " exists. Delete it deliberately if you mean to rebuild.")


## --- 1. download and phenotype filter (Section 09, verbatim) ---------------

gse  <- getGEO("GSE37250", GSEMatrix = TRUE, getGPL = TRUE)[[1]]
expr <- exprs(gse); pd <- pData(gse); fd <- fData(gse)

dis_col <- grep("disease state|disease:ch1|group:ch1", colnames(pd),
                value = TRUE, ignore.case = TRUE)[1]
hiv_col <- grep("hiv", colnames(pd), value = TRUE, ignore.case = TRUE)[1]
if (is.na(dis_col) || is.na(hiv_col)) {
  print(grep("ch1|characteristic", colnames(pd), value = TRUE, ignore.case = TRUE))
  stop("Edit the two grep patterns above -- the only cohort-specific step.")
}
dis <- tolower(as.character(pd[[dis_col]])); hiv <- tolower(as.character(pd[[hiv_col]]))
grp <- rep(NA_character_, length(dis))
grp[grepl("active", dis)] <- "ATB"; grp[grepl("latent", dis)] <- "LTBI"
keep <- !is.na(grp) & grepl("negative|neg", hiv)

expr_k <- expr[, keep, drop = FALSE]
yk <- factor(grp[keep], levels = c("LTBI", "ATB"))
cat(sprintf("\nGSE37250 selected: %d samples\n", sum(keep))); print(table(group = yk))

## Section 09 reported n = 180 for Core-5. A different n here means the
## phenotype filter resolved differently, and the two panels would no longer be
## scored on the same people -- which would invalidate the paired comparison.
if (length(yk) != 180)
  warning("n = ", length(yk), ", but Core-5 was scored on 180. Reconcile before\n",
          "  running the paired DeLong; it assumes identical subjects.",
          call. = FALSE)


## --- 2. probe mapping, Stable-7 symbols ------------------------------------
## Same rule as Section 09: highest mean expression among probes for a gene.
## Note this maps against PANEL_SYM, not BENCH_SYMBOLS -- five of the seven are
## absent from that list and would silently drop out.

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
probes <- vapply(PANEL_SYM, pick_probe, character(1))

cat("\nStable-7 -> probe mapping:\n")
print(data.frame(gene = PANEL_SYM, probe = probes,
                 n_probes = vapply(PANEL_SYM, function(g)
                   length(intersect(names(probe_sym)[probe_sym == g],
                                    rownames(expr_k))), integer(1)),
                 row.names = NULL))

if (any(is.na(probes)))
  stop("No probe on this platform for: ", paste(PANEL_SYM[is.na(probes)], collapse = ", "),
       "\n  STOP. Do not substitute a gene -- that changes the pre-registered\n",
       "  panel. Record the absence, and report Stable-7 on India only, or\n",
       "  amend the pre-registration with a new date and say why.")


## --- 3. assemble ------------------------------------------------------------

Xk <- t(expr_k[probes, , drop = FALSE])
## Ensembl IDs, not symbols: ridge_prob subsets xte[, m$genes] and the model was
## fitted on a matrix whose columns are Ensembl IDs. Section 09 does the same,
## with the comment "model's names/order". Deviating from it breaks scoring.
colnames(Xk) <- PANEL
## Section 09 does exactly this -- log2(x + 1) with no flooring. Illumina
## background-subtracted intensities can be negative, which yields NaN. Kept
## identical so these numbers are comparable with the published 0.917, but
## the damage is measured rather than passed on silently.
neg <- sum(Xk < -1, na.rm = TRUE)
if (max(Xk, na.rm = TRUE) > 100) {
  Xk <- if (FLOOR_NEGATIVES) log2(pmax(Xk, 1)) else log2(Xk + 1)
  message("  applied log2", if (FLOOR_NEGATIVES) " with flooring at 1" else "")
}
nn <- colSums(is.nan(Xk)); bad <- sum(!complete.cases(Xk))
if (any(nn > 0)) {
  cat(sprintf("\n  !! %d values below -1 produced NaN\n", neg))
  print(nn[nn > 0])
  cat(sprintf("  %d of %d samples now have at least one NaN and will be\n",
              bad, nrow(Xk)))
  cat("  dropped from any ROC that uses them. Section 09 has the same\n")
  cat("  behaviour, so the published GSE37250 figure may not be on all 180.\n")
  cat("  Report the effective n, and say which genes were affected.\n\n")
} else cat("\n  no NaN produced; all", nrow(Xk), "samples usable\n\n")

saveRDS(list(Xk = Xk, yk = yk, probes = probes, panel = PANEL,
             panel_sym = PANEL_SYM, date = Sys.time()), OUT)

cat(sprintf("\nSaved %s  (%d samples x %d genes)\n", OUT, nrow(Xk), ncol(Xk)))
cat("\nNow in complete_stable7_gse37250.R, replace STEP 2's first two lines with:\n")
cat('  m <- readRDS(file.path(ROOT, "gse37250_matched.rds"))\n')
cat('  Xk_all <- m$Xk; yk <- m$yk\n')
