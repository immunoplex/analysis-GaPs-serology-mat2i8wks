# IgG standardisation, v2: strategy and implementation

Chapter 7 · `R/C0_standardise_v2.R`
Supersedes Part 2 of `DATA_INTEGRITY_strategy.md` and the recommendations in
`STANDARDISATION_pooled_vs_within.md`

---

## Part 0 — What this is for, and what changed

The per-antibody ("IgG-standardised") features express each antigen-specific
measurement net of the matched antigen-specific total IgG. They exist so that
"quality" — how much a given quantity of antibody engages a receptor, fixes
complement, or neutralises — can be separated from "quantity".

Four analyses depend on them: A4 (subclass-resolved models), A6 (effector
pathway), A7 (panel-level coupling) and, indirectly, A3 wherever standardised
features enter a response calculation. Three problems surfaced while revising
those analyses. Two were straightforward; the third required a design decision
and is the substance of this document.

| # | Problem | Status |
|---|---|---|
| 1 | Residual files carried pre-`VISIT_RECODE` visit labels, so joins silently returned `NA` | Fixed in `C0_residual_repair.R` (load-time recode, idempotent) |
| 2 | `standardized_set()` called positionally with three arguments, leaving the include-lists `NULL` and emptying the merge | Fixed at the call sites |
| 3 | Residual variance exceeding raw variance within a visit (`PT_IgG3` at 2.82×) | **The subject of this document** |

I initially diagnosed problem 3 as a defect in the pooled fit. That was wrong,
and the correction matters because it determines what gets rebuilt: the pooled
fit is a deliberate and correct choice for between-visit comparison, and
replacing it with within-visit residualisation would have broken the response
calculations it was designed to serve.

---

## Part 1 — Why the anomaly occurs, and why it is not a bug

For a fit `f(x)` estimated across all visits, the residual within a single
visit *v* has variance

> var(e | v) = var(y | v) + var(f(x) | v) − 2·cov(y, f(x) | v)

For a linear `f` with slope *b*:

> var(e | v) = var(y | v) + b²·var(x | v) − 2b·cov(y, x | v)

This expression is minimised at *b* equal to the **within-visit** regression
coefficient. Any other value adds variance. Consequently, whenever the pooled
slope exceeds the within-visit slope, the pooled residual carries **more**
variance inside a visit than the raw feature did.

That is exactly the configuration this study creates. Across visits, both an
antigen-specific subclass and total IgG rise steeply after immunisation, so the
pooled slope is dominated by the between-visit trajectory of the means. Within a
single visit, a low-abundance subclass such as IgG3 may relate only weakly to
total IgG. The pooled slope is then far too steep for within-visit use, and
subtracting it injects `b²·var(x | v)` of total-IgG variation back into the
supposedly corrected feature.

**So the anomaly is a signature of slope mismatch, not of a coding error.** It
appears most severely in exactly the features where the within-visit and
between-visit relationships diverge most, which is why it concentrates in the
low-abundance subclasses.

### The consequence, stated precisely

| Use | Pooled adjustment | Verdict |
|---|---|---|
| Between-visit comparison, response and delta calculations | Level retained, coefficient common across visits | **Correct** |
| Within-visit cross-sectional analysis | Coefficient wrong for within-visit use; injects total-IgG variation with the wrong magnitude | **Wrong**, and by a feature-specific amount |

Two further contributors are worth naming because they are separable from the
above and were checked independently.

**Weighted fits.** Four of the six models are weighted. The stored `resid` was
the *unweighted* residual from a weighted fit, which is not minimised in the
unweighted sense, so `var(resid) > var(y)` can arise in-sample before any
pooling issue. v2 computes `residw` from the within-visit residual and stores
both, with the schema documenting which is which.

**Per-feature functional form.** `selmodel` varied by feature, so one feature
could carry a linear residual and another a monotone-smooth residual. Those are
not on comparable scales — and the downstream analyses compare features within
an antigen. This is the problem the antigen-level family rule solves, and it is
discussed in Part 3.

---

## Part 2 — The design: one fit, two quantities

The pooled model does two jobs simultaneously, and only one of them is wrong:

| Job | Requirement | Pooled model |
|---|---|---|
| **Adjustment coefficient** — how much total IgG to remove | Must be valid *within* visit, so the corrected value means the same thing at each visit | Contaminated by the between-visit trajectory of the means |
| **Reference level** — what counts as zero | The visit's level must be *retained*, so levels are comparable across visits | Correct: a pooled intercept leaves the visit level in the residual |

The fix is therefore to estimate the coefficient **within** visit while keeping
the level — not to residualise within visit.

### Specification

```
log_assay_value ~ factor(visit_name) + log_total_IgG_MFI          # linear
log_assay_value ~ s.incr(log_total_IgG_MFI) + factor(visit_name)  # cgam
```

The visit terms absorb the between-visit mean trajectory, so the slope (or
monotone shape) is the **common within-visit relationship**. Pooling across
visits still lends strength to that estimate, which is what stabilises it for
the low-variance subclasses that are currently pathological — a point worth
emphasising, because it means the fix improves precisely the features that
motivated it.

Crucially, the visit coefficients are **estimated but not subtracted**.

### Two derived quantities

| Output | Definition | Use |
|---|---|---|
| `adj_value` (*s*) | `s = y − f_common(x)`, where `f_common` is the total-IgG contribution only | **Between-visit**: response and delta calculations |
| `resid_within` (*e*) | `e = s − mean(s │ visit)` | **Within-visit**: cross-sectional per-antibody analyses |
| `resid_pooled` | residual from the same family and weighting with **no** visit term | Reproducing previously published numbers only |

**Why *s* is comparable across visits.** The coefficient is identical at every
visit and the level is retained, so *s* is "the feature expressed net of a fixed
multiple of total IgG". For a response calculation:

> s(t₂) − s(t₁) = [y(t₂) − y(t₁)] − b_W·[x(t₂) − x(t₁)]

the rise in the feature beyond the rise attributable to total IgG. This differs
from the current delta only in using `b_W` rather than the pooled `b_P` — so
**A3's response score changes too**, not only the cross-sectional analyses.

**Why *e* is clean within visit.** It is *s* centred within visit, and *s* uses
the variance-minimising within-visit coefficient, so `var(e │ v) ≤ var(y │ v)`
holds by construction. The retention anomaly disappears, and the validity screen
that flagged `PT_IgG3` should pass.

### Implementation note on the monotone family

For `cgam`, a parametric factor alongside `s.incr()` is attempted first. If
`cgam` refuses the specification, `.std_fit_one()` falls back to a short
backfitting loop: fit the smooth on visit-offset-removed *y*, update the offsets
as within-visit means of the resulting residual, repeat. This converges in two
or three passes because the two blocks are nearly orthogonal — the visit factor
is a set of group means and the smooth is monotone in a continuous covariate.
The output records `backfit = TRUE` whenever the fallback was used, so its use
is visible rather than silent.

Predictions for rows excluded from estimation (censored observations) are
obtained by monotone interpolation of the fitted smooth, which preserves the
monotonicity constraint rather than extrapolating linearly from it.

---

## Part 3 — Family selection at the antigen level

### The rule

**An antigen is fitted with `cgam` if any of its features prefers `cgam`.
Otherwise linear. Weighting remains per feature.**

### Why family must be consistent within antigen

The downstream analyses compare features **within** an antigen:

- **A4** ranks IgG1, IgG2, IgG3 and IgG4 against one another for a single
  antigen, and this ranking is the answer to the reviewer's C24 prediction.
- **A6** compared IgG1 against FcγR3b for a single antigen, and the conclusion
  about which dominates per antibody rested on that comparison.
- **A7** adjusts each antigen's Fc-receptor measure for that antigen's matched
  IgG1, so both must be on the same scale for the adjusted value to mean
  anything.

A residual from a linear fit and a residual from a monotone-smooth fit are not
on the same scale: they are deviations from differently-shaped references. A
ranking across features whose residuals come from different functional forms is
confounded by functional form. In A6 this is not hypothetical — the IgG1-versus-
FcγR3b retention gap that led to withdrawing the FcγRIIIb claim could in
principle have been partly a form difference, and that possibility could not be
excluded from the v1 output because `selmodel` varied by feature.

### Why promoting to `cgam` is the cheap direction

The monotone increasing smooth reproduces a straight line closely when the
underlying relationship is linear. Promoting a linear-preferring feature to
`cgam` therefore costs little in fit — a few degrees of freedom and a slightly
wider confidence band — whereas demoting a `cgam`-preferring feature to linear
discards real curvature and leaves structure in the residual that the
standardisation was supposed to remove. The asymmetry makes the direction of
promotion obvious.

This also reflects the biology of the assay: antigen-specific signal against
total IgG is expected to be monotone but need not be linear across four or five
logs of concentration, particularly near saturation. A monotone constraint is
the weaker and more defensible assumption; linearity is the stronger one.

### Why weighting need not be consistent

The weighting addresses influence and heteroscedasticity in that feature's own
scatter. It changes which observations dominate the fit, not the functional
scale on which the residual is expressed. Two features of the same antigen, one
fitted with discrete outlier weights and one with continuous influence weights,
still produce residuals that are deviations from a monotone function of total
IgG — which is what comparability requires. Forcing a common weighting would
mean applying one feature's outlier structure to another's data, which is worse
than the inconsistency it removes.

### What is reported

`std_family_by_antigen()` returns, per antigen: the assigned family, how many
features voted for each, how many had no significant trend, and a `promoted`
flag marking antigens where a linear-preferring feature was moved to `cgam`.
The `obs` output carries `family` and `family_promoted` per row, so any
downstream table can state the functional form its estimates rest on.

Features with no significant trend (`selmodel = 7`) do not vote but are still
fitted with the antigen's family, so their output remains on the common scale
rather than dropping out of the comparison.

---

## Part 4 — Non-detects must be settled first

The standardisation model regresses log feature on log total IgG. A substituted
floor does three things to that fit, in increasing order of severity:

1. **Biases the slope.** A spike of identical values at the floor flattens the
   fit at the low end, attenuating `b`. Since `b` is exactly what is subtracted,
   the bias propagates into **every** residual for that feature, including
   observations that were never censored.
2. **Distorts the monotone smooths.** `s.incr()` will place a flat region at the
   floor, so the fitted curve encodes the substitution rule rather than the
   assay relationship.
3. **Manufactures structure in the residual.** For a substituted observation the
   residual is the distance from the fit to an imputed number. All censored
   observations of a feature then have residuals that are a deterministic
   function of total IgG — a spurious point mass with an artificial correlation
   structure, which enters every downstream analysis as if it were data.

Point 3 is the one that matters most for A4, A6 and A7, because standardised
features are used there as **predictors**.

### How v2 handles it

`std_fit_feature(censor_col = "censored")` **excludes censored rows from
estimation** and predicts for them afterwards, so the slope is unbiased by the
substitution. The flag is carried into the output as `censored`, which is the
change that matters most: its absence is why this problem stayed invisible.
Downstream analyses can then treat those values as censored rather than
observed.

If fewer than five uncensored rows remain, the function falls back to using all
rows rather than failing, and this is visible in the `n_censored` column
alongside `nobs`.

**A censored-regression alternative** — fitting the standardisation model itself
with a left-censored likelihood — is more principled and uses all rows, but is
hard to reconcile with the weighted and monotone variants. It is worth
considering only for features with a large censored fraction. In this panel most
predictor features are 1–4% censored; the heavily censored ones are `WHOLE_SBA`
(58.6%), `PT_Bmem` (50%) and `FHA_Bmem` (33.8%), and of those only the Bmem
features would ever serve as predictors.

---

## Part 5 — The assumption that must be tested

The common-slope specification assumes **one adjustment coefficient serves every
visit**. `std_homogeneity()` tests it per feature:

```
anova( lm(y ~ factor(visit_name) + x),
       lm(y ~ factor(visit_name) * x) )
```

with BH correction across features, and returns a verdict column.

- **Interaction not significant** → a common coefficient is adequate. Use the
  Part 2 specification and report the test in Methods.
- **Interaction significant** → no single coefficient is valid across visits, so
  the adjusted value is *not* comparable between visits either. This is a
  finding about the assay rather than a modelling inconvenience: the
  relationship between the feature and total IgG changes with visit, so
  "per-antibody" means something different at each timepoint.

### Fallback: reference-standardised adjustment

If slopes differ by visit, fit visit-specific relationships `f_v` and evaluate
every observation at a **common reference** total IgG, `x*` (the grand mean is
the natural choice):

> s_iv = y_iv − f_v(x_iv) + f_v(x*)

Each observation is corrected using its own visit's relationship, so the
correction is right within visit; the shift to a common reference restores
cross-visit comparability. This is standard marginal standardisation and is
defensible in one Methods sentence. Its cost is that `f_v(x*)` inherits each
visit's fitting uncertainty, so the cross-visit comparison is noisier than under
a common slope.

Not implemented in v2, deliberately: it should only be built if the homogeneity
test requires it, and the test is cheap.

---

## Part 6 — Implementation map

| Function | Role |
|---|---|
| `.std_weights(d, family)` | Three weighting schemes — constant 1, discrete 0/1 by studentised residual and Cook's distance, continuous inverse-variance-function with Huber attenuation. Computed from a pilot fit **of the same family** that will be used finally. |
| `.std_fit_one(d, family, w, visit_term, fit_rows)` | One family × weighting fit. Returns `f_common` (the total-IgG contribution only), the slope where defined, and visit offsets. Handles the `cgam` parametric-factor attempt and the backfitting fallback. |
| `.std_select(stats, paired)` | The original decision tree, logic unchanged. Model numbering preserved: 1–3 linear const/disc/cont, 4–6 cgam const/disc/cont, 7 no trend. |
| `.std_paired(absresidw)` | Paired-*t* comparisons of weighted absolute residuals for the pairs the tree uses (1-2, 1-3, 1-4, 4-5, 4-6). |
| `std_fit_feature(df, feat, ...)` | All six models for one feature, plus selection and per-observation output. `families` restricts the set, which is how pass 2 enforces the antigen family. |
| `std_family_by_antigen(pref_tbl)` | The promotion rule, with vote counts and a `promoted` flag. |
| `std_standardise(df, ...)` | Two-pass orchestrator: pass 1 records family preference per feature; pass 2 refits each feature within its antigen's family and emits the output. |
| `std_homogeneity(df, ...)` | The slope-homogeneity test of Part 5. |

### Output schema

`std_standardise()$obs`, one row per subject × visit × feature:

| Column | Meaning |
|---|---|
| `adj_value` | *s* — level retained. **Between-visit / response use.** |
| `resid_within` | *e* — centred within visit. **Within-visit / cross-sectional use.** |
| `resid_pooled` | Legacy no-visit-term residual. Reproduction only. |
| `weight`, `residw`, `absresidw` | Weighting and weighted residuals, computed on `resid_within`. |
| `censored` | `TRUE` for non-detects. Excluded from estimation; values are predictions. |
| `antigen`, `family`, `family_promoted` | Functional form actually used, and whether promoted. |
| `selmodel`, `model_used` | Selector's preference within the assigned family, and the model whose output is in the row. |

**Rule of thumb for consumers:** between-visit or response → `adj_value`;
within-visit or concurrent → `resid_within`; reproducing v24 → `resid_pooled`.

---

## Part 7 — Execution sequence

1. **Audit the consumers** — `audit_residual_consumers.sh`. Establishes the blast
   radius before anything changes.
2. **Settle the non-detect rule** and add a `censored` flag to the assay data.
   This is a prerequisite, not a parallel task (Part 4).
3. **Decide `resid` versus `residw`** project-wide. v2 stores both; the schema
   fixes their meaning, but consumers must agree.
4. **Run `std_homogeneity()`**. This chooses between Part 2 and the Part 5
   fallback, and should be run before regenerating anything.
5. **Run `std_standardise()`** and inspect `family_map`: how many antigens were
   promoted, and whether any antigen is `cgam` on the vote of a single feature.
   A promotion resting on one marginal feature is worth a second look.
6. **Re-run the validity screen** (`screen_residual_validity()` on matched rows).
   Under the Part 2 specification `var(e │ v) ≤ var(y │ v)` should hold
   throughout, and the `PT_IgG3` class of anomaly should be gone. If it is not,
   the diagnosis in Part 1 is incomplete and should be revisited before
   proceeding.
7. **Re-run the analyses** — Part 8.

---

## Part 8 — What re-runs, and what does not

| Analysis | Uses | Re-run? |
|---|---|---|
| **A4** subclass models | Standardised arm is within-visit cross-sectional → `resid_within`. Also affected by the A8 tiering change and within-tier BH | **Yes**, both reasons |
| **A6** pathway | `igg_std` and `mixed` modes are within-visit → `resid_within` | **Yes**, standardised modes only |
| **A7** panel level | Standardised couplings are within-visit → `resid_within` | **Yes**, standardised rows only |
| **A3** responder phenotype | The fold-rise construct is on raw log values. Any standardised predictor in the signature models needs `adj_value` | **Partly** — check whether the signature models used standardised predictors |
| **Results J** | Already blocked on the within-arm response score | Yes, independently |

### What does not change

Every headline finding across the four registers comes from the raw mode:

- the convergence result and the standing-versus-response distinction (**A3**)
- the PRN accessibility result and the censored Fc-receptor decomposition (**A6**)
- IgG1 dominance and the total-IgG comparison (**A4**)
- cross-antigen concordance and the panel Fc-engagement score (**A7**)

**None depends on the standardised residuals.** What changes is the per-antibody
arm, which is currently reported as a limitation in A4 and as a withdrawn claim
in A6 — so the revision can only improve those sections.

### The upside worth doing this for

If the corrected standardisation restores `PT_IgG2/3/4` and `PRN_IgG3` to
validity, then the concentration-corrected PTNA model becomes fittable, and
C36's "while correcting for concentration" changes from a stated limitation into
a delivered analysis. That is the main reason to rebuild rather than document
around the problem.

There is a second, quieter upside. The antigen-level family rule removes a
confound from the A6 comparison that withdrew the FcγRIIIb claim. That
withdrawal will almost certainly stand — the variance-retention argument is
independent of functional form, and the FcγR decomposition that replaced it was
computed in raw mode — but it will stand on cleaner ground.

---

## Part 9 — Methods text

Draft for insertion, to be trimmed to house style.

> **Per-antibody (IgG-standardised) features.** Antigen-specific measurements
> were expressed net of matched antigen-specific total IgG. For each feature,
> six candidate specifications were fitted — a linear model and a monotone
> increasing constrained additive model (`cgam`), each unweighted, with discrete
> outlier weights derived from studentised residuals and Cook's distance, and
> with continuous weights from the inverse fitted absolute-residual trend with
> Huber attenuation — and the preferred specification selected by paired
> comparison of weighted absolute residuals. Functional family was then
> assigned at the level of the antigen: an antigen was fitted with the monotone
> model if any of its features preferred it, since the monotone fit closely
> approximates a linear relationship when the underlying relationship is linear
> whereas mixing functional forms within an antigen places its features on
> non-comparable scales. Weighting was allowed to differ between features, as it
> affects the influence of individual observations rather than the scale on
> which the adjusted value is expressed.
>
> Models included a visit factor, so the adjustment coefficient is the common
> within-visit relationship between the feature and matched total IgG rather
> than a mixture of that and the between-visit trajectory of the means. Visit
> terms were estimated but not subtracted, so that the adjusted value retains
> the visit level and remains comparable between timepoints. Two quantities were
> derived from each fit: an adjusted value, used for between-visit and response
> analyses, and the same quantity centred within visit, used for within-visit
> cross-sectional analyses. The assumption of a common adjustment coefficient
> across visits was tested per feature by comparing models with and without a
> visit-by-total-IgG interaction, with Benjamini-Hochberg correction across
> features. Observations below the assay detection limit were excluded from
> estimation of the standardisation model and predicted afterwards, so that
> substituted values could not bias the adjustment coefficient, and were
> flagged as censored in all downstream use.
