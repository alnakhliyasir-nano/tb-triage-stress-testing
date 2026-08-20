# In silico stress-testing of transcriptomic biomarkers for deployable tuberculosis triage

**Project report**

Yasir Alnakhli · KAUST / University of Cambridge
Supervisors: Hugo Tavares, Andries van Tonder
Bioinformatics Specialization · August 2026

---

## 1. Summary

The project set out to develop a methodology for selecting the size and
composition of a blood host-response gene panel for tuberculosis triage, by
choosing panels for worst-case performance under simulated measurement failure
rather than peak accuracy under ideal laboratory conditions.

The original result was a five-gene panel, Core-5, selected as the smallest
panel whose worst-case degraded sensitivity cleared the WHO target of 0.90 by
one standard error. It validated at AUROC 0.879 on India (GSE101705) and 0.917
on Malawi/South Africa (GSE37250).

Applying the project's own stress-testing logic to the pipeline itself found
that this result was not reproducible. A coding defect had silently excluded the
binding failure mode from the selection criterion, and correcting it removed the
basis for k = 5. Investigating why, three things emerged:

1. **Panel size is not identifiable from a discovery-scale cohort.** No pair of
   panel sizes is distinguishable at n = 75. Separating adjacent sizes to a
   resolution of 0.02 would require roughly 5,600 to 39,000 subjects.
2. **Selection stability and transfer are in conflict on this signature.** A
   panel selected for maximal reproducibility (Stable-7, Jaccard 0.94) transfers
   significantly *worse* than the less reproducible Core-5 (0.889 vs 0.917,
   paired DeLong p = 0.0085, n = 180).
3. **The mechanism is measurable.** Core-5 spans an effective dimension of 2.00
   with five genes; Stable-7 spans 1.32 with seven. Reproducible selection
   concentrates on mutually correlated genes, which span fewer independent
   directions, which transfer worse.

The contribution is therefore not a new TB signature. It is an identifiability
result with a quantified sample-size requirement, and a measured counterexample
to standard advice about stability selection.

Two panels were pre-registered and both are reported. Four predictions were
recorded before unsealing; two were met and two were not.

---

## 2. Background and objective

A quarter of the world carries latent tuberculosis infection (LTBI): the
bacillus is present, the person is well and not infectious, and most never
progress. Active disease (ATB) is transmissible and lethal untreated.
Distinguishing the two is the diagnostic bottleneck.

<!-- Burden figures: WHO Global Tuberculosis Report 2025, 2024 data -->
In 2024, 10.7 million people fell ill with TB, 1.23 million died, and 2.4
million were never diagnosed or reported. Sputum-based tests are the standard
but fail where the burden is heaviest: children who cannot produce sputum, HIV
co-infection, extrapulmonary disease. Blood host-response signatures sidestep
the sample problem by reading the immune response rather than hunting the
pathogen.

WHO's target product profile for a triage test asks for **≥90% sensitivity at
≥70% specificity**. The asymmetry is deliberate: a false positive costs one
confirmatory cartridge, a false negative costs a life and continued
transmission.

The intended deployment platform is a low-cost RT-qPCR cartridge, the format
already used for Xpert MTB/RIF. Such a device brings assay noise, probe failure,
coarse readout and narrow dynamic range, on populations the signature has never
seen. None of this appears in a conventional discovery pipeline.

**Hypothesis as originally stated.** A panel should be selected for worst-case
performance under realistic measurement failure, not for peak accuracy under
ideal conditions.

---

## 3. Data

| Cohort | Accession | Platform | ATB | LTBI | Role |
|---|---|---|---|---|---|
| Berry — London | GSE107991 | RNA-seq | 17 | 16 | Discovery |
| Berry — South Africa | GSE107992 | RNA-seq | 16 | 26 | Discovery |
| India | GSE101705 | RNA-seq | 28 | 16 | Sealed |
| Kaforou — Malawi / South Africa | GSE37250 | Microarray | 97 | 83 | Sealed |

Discovery n = 75. Both external cohorts were downloaded and gene-matched, then
left untouched until the panel and its threshold were frozen. Neither informed
any filter, normalisation constant, DE test, gene ranking, panel size, or
threshold. The GSE37250 analysis uses the HIV-negative ATB/LTBI subset, n = 180.

---

## 4. Method as implemented

### 4.1 Nested cross-validation

Five stratified folds, repeated ten times. Every label-aware step occurs inside
the training fold: gene filtering (`filterByExpr`), TMM normalisation, edgeR
quasi-likelihood differential expression with design `~ cohort + group`,
per-cohort scaler fitting, elastic-net stability selection (50 subsamples of 36
samples, producing a ranking), and ridge fitting for k = 1 to 15 via
`cv.glmnet` with alpha = 0. Held-out samples are projected onto training genes,
scaled with the training scaler, and scored — clean and degraded. Nothing flows
backwards.

The nested cross-validation deliberately builds no model that survives. It
estimates how the *procedure* behaves and counts which genes recur. The deployed
classifier is fitted once afterwards on all 75 discovery samples using the
frozen panel.

### 4.2 Degradation model

Four failure modes, each applied separately across a severity grid:

| Stress | Grid | Operating point | Stochastic? |
|---|---|---|---|
| Noise (assay CV) | 0, .05, .10, .20, .35, .50 | 0.10 | Yes |
| Dropout (well failure) | 0, .05, .10, .20, .30 | 0.15 | Yes |
| Quantisation (readout levels) | 256, 64, 16, 8, 4 | 16 | No |
| Compression (usable logs) | 8, 6, 4, 3, 2 | 4 | No |

Stochastic stresses draw `DEG_REPS = 10` independent realisations per fold,
scored separately then averaged. Dropout imputes failed wells to the training
gene mean; the classifier is not told which wells failed.

### 4.3 Selection rules

- **Size.** Smallest k whose worst-case degraded sensitivity clears TPP_SENS by
  `SIZE_RULE_SE = 1` standard error, where the worst case is the minimum across
  the four stresses at their operating points, computed per repeat then averaged.
- **Composition.** Walk down the cross-fold selection frequency ranking, skipping
  any gene correlated above `CORR_CAP = 0.95` with one already chosen.
- **Benchmark.** Sweeney-3 (GBP5, DUSP3, KLF2), refitted per fold in the nested
  section as a same-protocol comparison.

---

## 5. The original result

**Core-5: GBP1, EPSTI1, STAT2, GBP6, FCGR1A.** All interferon-stimulated. GBP5
and STAT1 were excluded despite higher selection frequency as near-duplicates of
GBP1 (r = 0.99, 0.98).

| Cohort | n | Core-5 AUROC |
|---|---|---|
| Discovery (nested) | 75 | 0.977 |
| India | 44 | 0.879 (0.78–0.98) |
| Malawi / S. Africa | 180 | 0.917 (0.88–0.96) |

Supporting findings reported at the time: a staged pipeline reports 0.99 while
moving differential expression inside the fold gives 0.977, the difference being
optimism rather than signal; a single interferon module explains 96% of panel
variance; and 5 of 28 confirmed India cases mount no detectable response,
placing an irreducible ceiling on any host-response signature.

---

## 6. The defect

`OP_POINT$dropout` is 0.15. `STRESS_GRID$dropout` contains 0, .05, .10, .20 and
.30 — **no 0.15**. The outer-fold sweep evaluates only severities drawn from
`STRESS_GRID`, so `degr_sep` contains no dropout row at the operating point. The
lookup that builds the worst case,

```r
op_rows <- do.call(rbind, lapply(names(OP_POINT), function(st)
  degr_sep[degr_sep$stress == st & degr_sep$severity == OP_POINT[[st]], ]))
```

therefore returned zero dropout rows, silently. Every downstream quantity —
`worst_case_sens`, `K_STAR`, `binding_stress` — was a minimum over **three**
stresses, not four. Dropout is the binding stress: it is the only one that falls
below the target inside its own grid.

**Consequence.** With dropout restored, worst-case sensitivity at k = 5 is
**0.808**, not ≥ 0.90 — 0.092 below the target, a ratio of −2.04 against the
between-seed standard deviation. The selected size moved to 6–14 depending on
seed. The poster's headline result did not survive the correction.

Three further defects were found and fixed at the same time: exact `==`
comparison of doubles in the same lookup; `set.seed()` inside the UMAP plotting
helper resetting the global RNG mid-run, conditional on whether an optional
package is installed; and per-realisation degradation metrics being discarded
before they could be analysed.

---

## 7. Is panel size identifiable?

### 7.1 The uncertainty being used was the wrong uncertainty

`worst_case_se` is the spread across `N_REPEATS` divided by √10. Repeats
re-partition the *same 75 subjects*; they add no information about whether a
panel meets the target. Sensitivity is computed on roughly 33 ATB cases, so its
sampling standard error is near √(0.9 × 0.1 / 33) ≈ 0.05. The selection rule
required the curve to clear 0.90 by roughly 0.005–0.01 — thresholding at five to
ten times finer resolution than the data supports.

### 7.2 Bootstrap over subjects

Resampling subjects (stratified, from stored out-of-fold predictions, nothing
refitted):

| Comparison | Difference | 95% CI | Verdict | n to resolve 0.02 |
|---|---|---|---|---|
| k = 3 vs 5 | −0.152 | [−0.424, +0.003] | Not distinguishable | 34,231 |
| k = 5 vs 7 | +0.011 | [−0.091, +0.121] | Not distinguishable | 8,437 |
| k = 5 vs 10 | −0.010 | [−0.112, +0.061] | Not distinguishable | 5,599 |
| k = 7 vs 15 | +0.078 | [−0.109, +0.346] | Not distinguishable | 38,766 |

No pair is distinguishable. This is a resolution problem, not a tuning problem.

### 7.3 Seed instability of the original rule

Across eight seeds the rule returned k ∈ {6, 9, 11, 11, 11, 12, 12, 14}. A
first-crossing threshold is a discontinuous functional of a noisy curve; on a
curve that is flat near the threshold its variance is large however well the
curve is estimated.

### 7.4 No size demonstrably meets the target

Defining π(k) = P(worst-case sensitivity ≥ 0.90) over the subject bootstrap, and
smoothing with isotonic regression: π peaks at 0.673 raw (k = 8) and 0.420 after
smoothing. The admissible set — sizes whose lower bound clears 0.90 — is
**empty**. The replacement rule correctly returns NA rather than a number.

---

## 8. Redesigned selection

The performance curve cannot resolve size, so the decision was split into two
criteria that do not use it.

**Composition — stability selection.** Pool each gene's selection frequency
across all training sets: 8 seeds × 10 repeats × 5 folds = 400 sets of 60
subjects. Include genes with frequency ≥ 0.80. The Meinshausen–Bühlmann bound,
E[V] ≤ q²/((2π−1)p), with q = 10.75 average selected and p = 730 candidates,
gives **E[V] = 0.26** expected false selections at that threshold.

**Size — dropout redundancy.** With per-well failure probability 0.15 and m = 3
functioning genes required, P(at least 3 amplify) reaches 95% at **k = 5**:

| k | P(survive) |
|---|---|
| 3 | 0.614 |
| 4 | 0.890 |
| 5 | **0.973** |
| 6 | 0.994 |
| 7 | 0.999 |

Seven genes cleared the frequency threshold, exceeding the floor of five, so no
padding was required.

**Invariance check.** Frequencies are inflated at larger reference sizes, and
`K_STAR` differed across seeds. The *count* above threshold is therefore
condition-dependent (five clear it in low-k runs, eight in high-k runs) but *set
membership* is not: the top seven are the same seven genes in both subsets. Size
was taken from redundancy accordingly, and the threshold used only to confirm
each included gene is well supported.

---

## 9. Stable-7 and pre-registration

**Stable-7: GBP1, GBP5, STAT1, EPSTI1, RTP4, SERPING1, BATF2** (selection
frequencies 0.985, 0.968, 0.955, 0.950, 0.950, 0.932, 0.880).

This is the second panel derived from the same discovery set, after Core-5's
validation results were known. Its derivation used discovery data only, so the
validation estimate remains unbiased for this panel — but it is not
pre-registered in the original sense, and this is disclosed rather than
presented as a first attempt.

Four predictions were recorded before unsealing. The pre-registration was
countersigned and committed before the validation script would run; the script
refuses to execute a second time.

---

## 10. Validation results

| Cohort | n | AUROC (z) | 95% CI | AUROC (rank) | Sens | Spec | Sens @ 70% spec |
|---|---|---|---|---|---|---|---|
| India | 44 | 0.902 | 0.807–0.996 | 0.895 | 0.929 | 0.750 | 0.929 |
| GSE37250 | 180 | 0.889 | 0.836–0.941 | 0.895 | 0.928 | 0.565 | 0.918 |

Discovery AUROC (nested, k = 7): 0.972. Locked threshold 0.0684.

**Head to head, paired DeLong on identical subjects:**

| Cohort | Stable-7 | Core-5 | p | Verdict |
|---|---|---|---|---|
| India (n = 44) | 0.902 | 0.866 | 0.134 | Not distinguishable |
| GSE37250 (n = 180) | 0.889 | 0.917 | **0.0085** | Core-5 significantly ahead |

**Scorecard:**

| Prediction | Result |
|---|---|
| India AUROC ≥ 0.85 | Met — 0.902 |
| GSE37250 ≥ 0.90 | **Not met** — 0.889 |
| Stable-7 ≥ Core-5 on GSE37250 | **Not met** — worse, p = 0.0085 |
| Uncapped Jaccard ≥ 0.9 | Met at k = 7 (0.94); not at k = 5 (0.66) |

Two of four. The cohorts do not conflict: India is simply uninformative at
n = 44, which is the identifiability finding appearing again.

Sweeney-3, applied with published fixed weights (GBP5 + DUSP3)/2 − KLF2, gives
0.842 on India (p = 0.343 against Stable-7). Note this differs from the 0.876
previously reported, whose provenance is unresolved (§13).

---

## 11. Mechanism: stability against effective dimension

### 11.1 The correlation cap costs stability

Mean pairwise Jaccard between seeds, at fixed panel size:

| k | Uncapped | Capped | Gap | Genes in every uncapped panel | in every capped panel |
|---|---|---|---|---|---|
| 5 | 0.66 | 0.63 | +0.03 | 1 | 2 |
| 7 | **0.94** | **0.65** | **+0.29** | 6 | 4 |

At k = 5 the cap barely changes stability. At k = 7 it must reach past the
correlated block and stability collapses. The cost of decorrelation rises with
panel size. All eight capped panels were verified to be full length, so the
comparison is between like-sized sets.

The earlier figure of 0.43 compared panels of *differing* sizes (K_STAR 6–14)
and understates agreement; these numbers supersede it.

### 11.2 The cap buys effective dimension

| Panel | Genes | Mean pairwise \|r\| | Effective dimension |
|---|---|---|---|
| Stable-7 (uncapped) | 7 | 0.942 | **1.32** of 7 |
| Core-5 (capped) | 5 | 0.858 | **2.00** of 5 |

Effective dimension is the exponentiated entropy of the correlation eigenvalue
spectrum: the number of independent directions the panel actually spans. Core-5
spans 52% more with two fewer genes.

### 11.3 The chain

PC1 explains 96% of panel variance, so the signal is roughly one to two
dimensional. Panels of different sizes therefore carry near-identical
information, the performance curve is flat, and **k is not identifiable**. What
size buys is redundancy against well failure — a binomial question answering
k = 5. What gene *choice* buys is spanning the available dimensions. Stability
selection maximises reproducibility, and on a correlated module the reproducible
genes are the mutually correlated ones, so it concentrates within a single
dimension (1.32). The correlation cap forces spread across dimensions (2.00) at
the cost of reproducibility. **Spread wins on transfer.**

---

## 12. What the project now claims

1. **Panel size is not identifiable at discovery-cohort scale.** Adjacent sizes
   require thousands of subjects to separate. A selection rule that always
   returns a number under these conditions is reporting noise.
2. **Size should be set mechanistically, not empirically, when the curve is
   flat.** The dropout redundancy calculation gives k = 5 with no seed, no fold
   and no threshold on a noisy curve.
3. **Selection stability and generalisation are decoupled, and on a
   single-module signature they trade off.** Stability selection is standard
   advice in this setting; here it is counterproductive, with a measured
   mechanism and a pre-registered prediction that it would help, which failed.
4. **A hypothesis for others to test:** at equal panel size, panels spanning
   more effective dimensions transfer better, wherever one expression module
   dominates.

Claim 4 is inferred from a single comparison in a single cohort and is offered
as a falsifiable prediction, not a demonstrated result.

---

## 13. Threats to validity and open items

**Unresolved discrepancies.**

- `s08$india_auc` versus 0.866 recomputed from the stored India probabilities;
  0.879 appears on the poster. One of these is wrong and it must be established
  which before publication.
- Sweeney-3's reported external figures (0.876 India, 0.966 GSE37250) do not
  correspond to any code in the pipeline. Sections 08 and 09 do not score
  Sweeney-3 at all, and Section 05 refits it per fold rather than applying
  published weights. Provenance unknown.
- The methods summary describes degradation applied to the sealed cohorts, but
  `EXT_DEGRADE` is `FALSE`; the degradation results are on held-out discovery
  folds.

**Methodological caveats.**

- The final ridge model was not seeded and not saved on the India run. Refitting
  gave a locked threshold of 0.0725 against 0.0684 recorded, so the GSE37250
  numbers come from a slightly different model. AUROC is threshold-free and
  barely lambda-sensitive; sensitivity and specificity at threshold are
  secondary and this is stated.
- The mechanism test's correlation matrix covers 60 candidate genes (the union
  of those carrying a frequency), not the full ~730-gene pool, and is computed
  once on all 75 discovery samples rather than per training fold.
- Eight seeds is few. The low-k subset used for the invariance check comprised
  only two runs; set equality is robust, ordering within the top seven is not.
- `oof_degr` is re-initialised each repeat, so bootstrap intervals rest on one
  repeat's predictions and are somewhat conservative.
- Testing the stability of "the top seven" when seven was defined as the count
  above the frequency threshold is partly circular. The informative part is the
  contrast with k = 5, which is not.
- The locked threshold does not transfer across platforms: specificity fell to
  0.565 on GSE37250 despite sensitivity at 70% specificity of 0.918. This is a
  deployment problem independent of panel choice.
- Stable-7 was derived after Core-5's validation was seen. Two attempts,
  disclosed, with both reported.

---

## 14. Recommended next experiments

**1. Dropout scoring with the failure mask.** `corrupt_dropout` imputes failed
wells to the training mean and never tells the classifier which wells failed. A
real cartridge knows — an unamplified well is an observable event. Rescoring by
renormalising the linear predictor over surviving weights is more realistic and
may substantially change dropout robustness. The redundancy model says five
genes survive 15% dropout 97% of the time, yet measured sensitivity collapses;
those reconcile only if the damage comes from scoring with corrupted inputs
rather than from losing genes. This is the highest-value open experiment and it
uses predictions already computed.

**2. Test the effective-dimension hypothesis on a fresh cohort.** Fix k, vary
effective dimension across several panels, measure transfer. This cannot be done
on the sealed cohorts without further attempts on already-opened data.

**3. The combined stress condition.** `combined` is computed and stored but
unused; the worst case deliberately takes the minimum over the four separate
stresses. A cheap cartridge does not fail one way at a time, so a selection that
is stable under `combined` would be a stronger claim.

**4. Resolve the Sweeney-3 provenance** and benchmark both panels against one
consistent implementation.

**5. Seed hygiene** as patched: per-fold seeding rather than one global seed,
so that toggling `RUN` flags or running sections interactively no longer changes
results.

---

## 15. Reproducibility

**Code.** `tb_pipeline_v3_2.R` (original), `tb_pipeline_v3_3.R` (patched,
generated by `tb_stability.R`). Analysis scripts: `tb_stability.R`,
`stability_panel.R`, `select_k_redesign.R`, `validate_stable7.R`,
`build_gse37250_matrix.R`, `complete_stable7_gse37250.R`, `cap_mechanism.R`,
`cap_arm.R`, `deg_reps_analysis.R`.

**Records.** `PANEL_PREREGISTRATION.md` (locked before validation),
`STABLE7_RESULTS.md` (results and mechanism tests, append-only).

**Audit trail.** Both validation arms failed once before producing any number —
first on an incorrect checkpoint field name, then on column naming — and both
failures are recorded in the results file. Section 09 never saved its expression
matrix, so it was rebuilt with the same download, phenotype filter and probe
rule. No result was generated and discarded.

---

## 16. Closing note

The project's stated method was to stress-test biomarker pipelines and report
what breaks under realistic conditions. Applied to its own pipeline, it found a
defect that a conventional analysis would have carried to publication, and
replaced an unreproducible point estimate with a quantified identifiability
result and a measured mechanism.

The panel that survives as the better performer is Core-5 — the one whose
original derivation was defective. That is uncomfortable and it is reported as
such. Core-5's validation estimates remain unbiased regardless of how it was
chosen, because it was frozen before unsealing; what does not survive is the
claim that k = 5 was *identified* by a robust selection rule.
