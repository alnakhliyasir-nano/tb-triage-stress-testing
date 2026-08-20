# Pre-registration: Stable-7 panel

**Derived** 2026-08-19, from discovery data only.
**Status at time of writing:** not yet scored against GSE101705 or GSE37250.

This document is written **before** validation and must not be edited afterwards.
Record results in a separate file. If anything here needs changing, that is a new
pre-registration with a new date, and both must be reported.

---

## 1. Disclosure

This is the **second** panel derived from this discovery set. The first, Core-5
(GBP1, EPSTI1, STAT2, GBP6, FCGR1A), was frozen before unsealing and has already
been validated: AUROC 0.879 on India, 0.917 on Malawi/South Africa.

Core-5's derivation was later found to depend on a coding defect. `OP_POINT$dropout`
was 0.15 while `STRESS_GRID$dropout` contained no 0.15, so the operating-point
lookup returned no dropout rows and the worst-case minimum was taken over three
stresses instead of four. Dropout is the binding stress. With it restored,
worst-case sensitivity at k = 5 is 0.808, not the ≥ 0.90 originally reported, and
the selected size moved to 6–14 depending on seed.

Stable-7 is therefore a re-derivation prompted by a known defect, not an attempt
at a better number. Its derivation used discovery data only. The validation
cohorts have been seen for Core-5 but were not consulted in choosing Stable-7.

**Both panels will be reported, with this order of derivation stated.**

## 2. Why the original rule was abandoned

Three findings, all from discovery data:

1. **Panel size is not identifiable at n = 75.** Bootstrapping over subjects
   (not fold assignments — repeats re-partition the same 75 people and add no
   information), no pair of panel sizes is distinguishable. k = 5 vs k = 7 gives
   +0.011, 95% CI [−0.091, +0.121]. Separating adjacent sizes at a resolution of
   0.02 would need roughly 5,600–39,000 subjects.

2. **No size demonstrably meets the WHO target.** Under subject-level
   uncertainty, P(worst-case sensitivity ≥ 0.90) peaks at 0.42 after isotonic
   smoothing. The admissible set — sizes whose lower bound clears 0.90 — is empty.

3. **The old rule was unstable.** Across 8 seeds it returned k ∈ {6, 9, 11, 11,
   11, 12, 12, 14}, with mean pairwise Jaccard of 0.43 between the resulting
   panels. A first-crossing threshold on a flat curve is a discontinuous
   functional; its variance is large however well the curve is estimated.

Selecting panel size from the performance curve is therefore not possible with
this data. The replacement decides composition and size from separate criteria,
neither of which uses that curve.

## 3. The rule, stated in full

**Composition — stability selection.** Pool each gene's selection frequency
across every training set: 8 seeds × 10 repeats × 5 folds = 400 sets of 60
subjects each. Include genes with frequency ≥ 0.80.

Threshold justified by the Meinshausen–Bühlmann bound, E[V] ≤ q²/((2π−1)p). With
q ≈ 10.6 average selected and p = 730 candidates, π = 0.80 gives **E[V] = 0.26**
expected false selections — under one gene.

**Size — dropout redundancy.** Panel size is set by the device requirement, not
by measured performance. With per-well failure probability 0.15 and m = 3
functioning genes required, P(at least 3 amplify) reaches 95% at **k = 5**. That
is a floor.

**Resolution.** Seven genes clear the frequency threshold; seven exceeds the
floor of five. No padding was required — every gene is included on evidence, and
the panel satisfies the device constraint simultaneously.

## 4. Invariance check performed before locking

Selection frequency is measured at each run's own reference size, and those
differed (k = 6 to 14). Larger panels mechanically inflate frequencies, so the
threshold count is condition-dependent — five genes clear 0.80 in low-k runs,
eight in high-k runs. **Set membership is not:** the top seven are the same seven
genes in both subsets. Membership is invariant; the count is not. Size is
therefore taken from redundancy, and the threshold serves only to confirm each
included gene is well supported.

At five genes the sets differ by one (ENSG00000149131 vs ENSG00000115415). This
is expected: PC1 explains 96% of panel variance, so two genes within one module
are interchangeable at the margin. Seven is the largest set whose membership is
invariant to measurement conditions.

## 5. The panel

| # | Ensembl ID | Symbol | Selection frequency |
|---|---|---|---|
| 1 | ENSG00000117228 | _fill_ | 0.985 |
| 2 | ENSG00000154451 | _fill_ | 0.968 |
| 3 | ENSG00000115415 | _fill_ | 0.955 |
| 4 | ENSG00000133106 | _fill_ | 0.950 |
| 5 | ENSG00000136514 | _fill_ | 0.950 |
| 6 | ENSG00000149131 | _fill_ | 0.932 |
| 7 | ENSG00000168062 | _fill_ | 0.880 |

Fill the symbols with `ens2sym()` before running validation. Do not alter the IDs.

**Note on the correlation cap.** `CORR_CAP = 0.95` was not applied. Core-5 used
it, and the consequence is visible: genes selected in 93% and 88% of training
sets never reached a Core-5 panel, while genes selected in 26% and 20% reached
every one. When one module carries 96% of the variance, everything reproducible
is correlated, so the cap systematically strips the stable genes and fills the
panel from the unstable tail. That is the mechanism behind the seed instability.
Stable-7 accepts within-module correlation deliberately: on a single-module
signature the redundancy the cap seeks is not available, and the cost is
measurable instability.

## 6. Predictions, recorded before unsealing

Stated so they can be wrong.

- Stable-7 AUROC on India ≥ 0.85, and on GSE37250 ≥ 0.90.
- Stable-7 ≥ Core-5 on GSE37250. Core-5 trailed Sweeney-3 there (0.917 vs
  0.966); if instability from the cap contributed, removing it should narrow
  that gap.
- Stable-7 vs Sweeney-3 on GSE37250: no prediction. Sweeney-3 spans two
  directions (GBP5 and DUSP3 up, KLF2 down); Stable-7, like Core-5, is drawn
  from an absolute fold-change filter and moves one way only.
- Seed stability: mean pairwise Jaccard ≥ 0.9, against 0.43 for the capped rule.

## 7. Analyses fixed in advance

Exactly as Sections 08–09 already do it, with no modification:

- Ridge fitted once on all 75 discovery samples, per-cohort scaler.
- Threshold locked at 70% specificity on the discovery fit; never refitted.
- India: log-CPM, scaled with India's own mean and SD, label-blind.
- GSE37250: highest-expressed probe per gene symbol; z-score and rank models.
- Sweeney-3 as published, fixed weights, never refitted.
- Comparison by paired DeLong, two-sided.
- Reported: AUROC with CI, sensitivity and specificity at the locked threshold,
  both z-score and rank variants.

**Run once.** No re-derivation after seeing these results. If Stable-7 validates
worse than Core-5, that is the finding and it will be reported as such.

## 8. What each outcome means

**Stable-7 ≥ Core-5 on both cohorts.** Stability selection beats correlation
capping on a single-module signature, and the seed instability was the cap
reaching past the reliable block. The methodological claim stands.

**Comparable.** The two panels are interchangeable, consistent with the finding
that panel differences are unresolvable at this sample size. The contribution is
then the identifiability result, not the panel.

**Stable-7 worse.** Correlation capping helps despite the instability, which
would be genuinely surprising and worth explaining. Report it.

In all three cases the primary result is unchanged: **panel size cannot be
selected from discovery-scale data, and the sample size required to do so is
quantified.**

---

*Locked. Countersign with supervisor and date before running `validate_stable7.R`.*

Supervisor: ______________________  Date: ______________
