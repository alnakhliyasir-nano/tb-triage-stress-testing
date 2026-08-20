# Stable-7 validation results

Run 2026-08-19. Pre-registration: PANEL_PREREGISTRATION.md (locked before this ran).
Panel: GBP1, GBP5, STAT1, EPSTI1, RTP4, SERPING1, BATF2
Locked threshold: 0.0684
Discovery AUROC (nested, k=7): 0.972

| Cohort | n | AUROC (z) | 95% CI | AUROC (rank) | Sens | Spec |
|---|---|---|---|---|---|---|
| INDIA GSE101705 | 44 | 0.902 | 0.807-0.996 | 0.895 | 0.929 | 0.750 |

## Against Sweeney-3 (paired DeLong)
- India: Sweeney-3 0.842, p = 0.3428

## Predictions made before unsealing
See section 6 of the pre-registration. Score each as met or not met, here,
before writing any interpretation.

## GSE37250 arm (completed separately)

Run 2026-08-19. India arm unchanged.
Model refitted with seed 20260819; locked threshold 0.0725 vs 0.0684 recorded (DIFFERS).

| Cohort | n | AUROC (z) | 95% CI | AUROC (rank) | Sens | Spec | Sens@70%spec |
|---|---|---|---|---|---|---|---|
| GSE37250 | 180 | 0.889 | 0.836-0.941 | 0.895 | 0.928 | 0.565 | 0.918 |

Paired DeLong vs Core-5 (0.917): p = 0.0085. Prediction Stable-7 >= Core-5: NOT MET.

Why this arm ran separately: the first attempt failed on an incorrect
checkpoint field name, before producing any result. Section 09 never saved
its expression matrix, so it was rebuilt with the same download, phenotype
filter and probe rule, mapped to Stable-7's symbols. No number was seen and
discarded.
## Mechanism tests (cached results, nothing refitted)

Run 2026-08-19.

| k | Jaccard uncapped | Jaccard capped |
|---|---|---|
| 5 | 0.66 | - |
| 7 | 0.94 | - |

Both at fixed panel size. The 0.43 reported from the seed sweep compared
panels of differing sizes (K_STAR 6-14) and understates agreement.

No new panel was derived. Two panels were pre-registered and reported:
Core-5 and Stable-7. This section tests the mechanism behind the
difference, it does not select a third.
### Capped arm (completed)

Run 2026-08-19. Correlation computed once on all 75 discovery samples,
not per training fold as the pipeline does. Declared, not hidden.

| k | Jaccard uncapped | Jaccard capped | genes in every uncapped panel | in every capped panel |
|---|---|---|---|---|
| 5 | 0.66 | 0.63 | 1 | 2 |
| 7 | 0.94 | 0.65 | 6 | 4 |

Internal correlation: Stable-7 mean |r| = 0.942, Core-5 0.858.
Effective dimension: Stable-7 1.32 of 7, Core-5 2.00 of 5.