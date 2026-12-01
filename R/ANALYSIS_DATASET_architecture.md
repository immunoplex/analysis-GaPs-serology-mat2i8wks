# One dataset at C0: architecture and migration

Chapter 7 · `R/C0_build_analysis_dataset.R`
Supersedes the per-consumer repair approach in `DATA_INTEGRITY_strategy.md` and
`AUDIT_triage.md` Parts 1 and 6

---

## Part 0 — The case for this, from the evidence

Every defect found while revising A3, A4, A6 and A7 was a join or configuration
problem **repeated at each point of use**. Not one was difficult in itself. All
were difficult because they had to be got right in twenty places, and a
consumer that got them wrong produced empty or subtly wrong output rather than
an error.

The audit makes the pattern explicit. Two files call the same function on the
same data for the same purpose, and behave differently:

| File | Call | Outcome |
|---|---|---|
| `C1_arm_contrast.Rmd:273` | `standardized_set("IgG", d, res, include_feature, include_feature_wo)` | works |
| `C1_response_bubbles.Rmd:60` | `standardized_set("IgG", d, res)` | **returns only the total-IgG features** |

The second is not obviously wrong on inspection — it even pre-filters its data
to `BUBBLE_INCLUDE_FEATURE` before the call, which looks like the filtering has
been handled. But the function filters again internally against its own `NULL`
default, and empties the result. The visible symptom is a "standardized" panel
containing `PT_IgG`, `FHA_IgG` and the other totals and nothing else — sparse
rather than empty, which is exactly the kind of thing that survives review.

Five failure modes, all of the same shape:

| Failure | Where it bit | Symptom |
|---|---|---|
| Visit labels un-recoded in the residual files | A4 and A6, independently | all-NA columns, no error |
| Include-lists left `NULL` | `C1_response_bubbles` | only total-IgG features returned |
| Non-detect substitution with no censoring flag | everywhere | floor propagated into residuals and models |
| Pooled-visit adjustment used within visit | A4, A6, A7 | wrong coefficient, feature-specific magnitude |
| `selmodel` varying within an antigen | A4 rankings, A6 comparison | features compared on non-comparable scales |

**The remedy is to do the assembly once.** Join, recode, flag censoring,
standardise, validate — at C0, with gates that fail the build. Downstream code
then carries no data-assembly logic, and a new analysis cannot reintroduce a
defect it never touches.

---

## Part 1 — The dataset

Long format, one row per subject × visit × feature. Raw and standardised values
are **columns**, not separate datasets and not a `standstat` factor that doubles
the row count — a row is one measurement, and the scales of that measurement sit
beside each other.

| Column group | Columns | Notes |
|---|---|---|
| Identity | `subject_accession`, `visit_name`, `arm_name`, `infant_arm` | `visit_name` canonical on entry, never recoded again |
| Feature | `antigen`, `analyte`, `feature` | derived once from `feature` |
| Raw | `value_reported`, `log_assay_value` | untransformed |
| Censoring | `censored`, `lod_log` | **mandatory**; the build fails without it |
| Matched total | `log_total_IgG_MFI` | that antigen's total IgG at that visit |
| Standardised | `adj_value`, `resid_within`, `resid_pooled` | see the rule below |
| Provenance | `family`, `family_promoted`, `selmodel`, `model_used`, `weight` | functional form actually used |
| Diagnostics | `p_interaction`, `q_interaction` | slope-homogeneity test per feature |

### The scale rule, stated once so no consumer has to decide

| Use | Column | Accessor |
|---|---|---|
| Untransformed | `log_assay_value` | `ad_wide(ad, "raw")` |
| **Between-visit, response, delta** | `adj_value` | `ad_wide(ad, "adj")` |
| **Within-visit, cross-sectional** | `resid_within` | `ad_wide(ad, "within")` |
| Reproducing v24 | `resid_pooled` | `ad_wide(ad, "pooled")` |

`adj_value` retains the visit level, so differences between visits are
meaningful. `resid_within` is that quantity centred within visit, so
`var(resid_within | visit) ≤ var(raw | visit)` holds by construction and the
`PT_IgG3` anomaly cannot recur. Both come from one fit with one coefficient.

### The manifest

Carried as an attribute: build time, row and feature counts, visits present,
the antigen→family map with promotion flags, the censoring evidence table, the
full per-model statistics, and every validation result. `ad_manifest(ad)` prints
it. **A results document should print it too** — provenance then appears in the
output rather than living in someone's memory.

---

## Part 2 — Validation gates

These run at build time and **fail the build** under `strict = TRUE` (default).
That is the point: the failure mode behind all of this was invalid data existing
quietly, so an invalid dataset must not exist at all.

| Gate | Catches |
|---|---|
| Visit labels canonical | the recode defect |
| No pre-recode labels survive | the same defect from the other direction |
| `censored` present, no `NA` | a build that skipped censoring |
| `resid_within` populated in >50% of rows | the empty-merge defect |
| **`var(resid_within│visit) ≤ 1.05 × var(raw│visit)`** | the `PT_IgG3` anomaly — the specific thing that started this |
| `family` recorded for every standardised row | untracked functional form |
| **One family per antigen** | the cross-feature comparability defect |

Note the fifth and seventh gates encode findings from this revision directly.
If the v2 specification is right, they pass; if my Part 1 diagnosis in
`STANDARDISATION_v2_strategy.md` was incomplete, gate five fails and says so
before any analysis runs on it.

---

## Part 3 — What each consumer becomes

### Before

```r
data_raw <- load_serology_data(shared_utils("data/d_set.RData"),
                               object_name = "ebaa_extra2")
res_ap <- shared_utils(BUBBLE_RESIDUAL_AP, optional = TRUE)
res_wp <- shared_utils(BUBBLE_RESIDUAL_WP, optional = TRUE)
have_dt  <- requireNamespace("data.table", quietly = TRUE)
have_std <- have_dt && !is.null(res_ap) && !is.null(res_wp)
# ... 30-60 lines of recoding, filtering, standardized_set() calls,
#     bind_rows, antigen/analyte recomputation, pivot_wider ...
```

### After

```r
source(shared_utils("R/C0_build_analysis_dataset.R"))
ad <- load_analysis_dataset()
ad_manifest(ad)                                    # provenance into the output

W <- ad_wide(ad, "within", visit = "InfMon2", arms = c("TdaP", "TT"))
```

### Per-file migration

| File | Action | Lines removed (approx.) |
|---|---|---|
| `analysis/parts/C1_response_bubbles.Rmd` | **Keep as the single response-bubble analysis.** Replace the data-prep chunk with `ad_wide()`/`ad_long()`. Fixes the include-list defect by removing the call entirely | ~25 |
| `parts/04_response_bubbles.Rmd` | **Delete.** Older preliminary analysis, superseded | whole file |
| `analysis/C1_arm_contrast.Rmd` | Replace the `{r standardized}` chunk. Its call was correct, so this is simplification rather than repair | ~20 |
| `analysis/C4_subclass_function_rev1.Rmd` | Remove the `std-build` chunk and `.recode_residual_file` | ~60 |
| `analysis/C7_pathway_main_rev1.Rmd` | Remove the standardisation block, the recode helper, the validity screen and the integrity gate — all now upstream. **Keep** the censoring diagnostics (steps 16–18), which analyse the outcome rather than assemble it | ~120 |
| `analysis/parts/C7_step00_networks.Rmd` | **Align.** Carries its own `igg_std` handling and 14 standardised-mode references; never reviewed in A4/A6/A7 | ~40 |
| `analysis/C5_concurrent_models.Rmd` | **Align.** Driver for `C7_step00`; never reviewed | ~15 |
| `R/C0_residual_repair.R` | Becomes build-time only. `residual_env()` is used by the builder; `refit_within_visit()` stays a diagnostic | — |
| `scratch/C7_pathway_analysis_src.Rmd` | **Do not touch.** The v24 record. Add a header saying so | — |

Removing the `04_response_bubbles.Rmd` duplicate also removes the drift hazard:
identical calls at identical line numbers in two files, where fixing one leaves
the other wrong.

### The two files that need aligning

`C7_step00_networks.Rmd` and `C5_concurrent_models.Rmd` were never in scope for
A4, A6 or A7, and between them hold 15 standardised-mode references. Two
questions before they are migrated:

1. **Does anything in the manuscript derive from them?** If yes, they have been
   subject to every defect above and their outputs need checking, not just
   their code.
2. **Is `C7_step00`'s concurrent-blocks analysis still current**, or superseded
   by the branch respecification in A6? `C5` sources it as a child, and `C5`
   itself defers the standardised mode ("igg_std deferred"), which suggests it
   may never have run standardised at all.

If the answer to the second is "superseded", migration is unnecessary and they
should be moved to `scratch/` instead — which is cheaper and removes them from
future audits.

---

## Part 4 — Build order

1. **Delete `parts/04_response_bubbles.Rmd`.** Confirm first that
   `analysis/parts/C1_response_bubbles.Rmd` is the file actually included by its
   parent.
2. **Settle the non-detect rule.** `ad_flag_censored()` infers the detection
   limit from the spike-and-gap pattern and records its evidence per feature, so
   the inference is auditable — but if the pipeline's substitution rule is
   documented (`scratch/diagnose_censoring.R` may have it), pass the limits
   explicitly instead of inferring them.
3. **Run `std_homogeneity()`.** Decides between the common-slope specification
   and the reference-standardised fallback.
4. **Build**, with `strict = TRUE`. Inspect `ad_manifest()`: the family map
   (how many antigens promoted, and whether any on a single feature's vote), the
   censoring evidence, and all seven gates.
5. **Write to a NEW filename** — `data/analysis_serology_v2.RData`. The existing
   residual files stay untouched so v24 remains reproducible.
6. **Migrate consumers** in the Part 3 order, checking each against its previous
   output where one exists.
7. **Re-run A4, A6, A7** standardised arms.

---

## Part 5 — What this does and does not fix

**Fixed structurally** — cannot recur, because no consumer touches the
mechanism:

- visit-label mismatch
- include-list defaults
- missing censoring flag
- pooled-versus-within-visit confusion (the scale rule decides it)
- functional form varying within antigen
- residual-path drift and the six-file ambiguity

**Not fixed, because they are not data-assembly problems:**

- The outcome censoring itself. `WHOLE_SBA` is 30%/83% censored and that
  requires censored models in every analysis; the dataset flags it but cannot
  model it. A3, A4, A6 and A7 handle it; unrevised sections do not.
- Results J, which is blocked on the within-arm response score.
- Whether `_k_mat` and `_k_trn` are current products. The builder does not read
  them, but the question should still be answered so they can be archived.

**One risk worth naming.** A single canonical dataset concentrates trust: if the
build is wrong, everything downstream is wrong together, whereas twenty separate
assemblies at least fail independently. That is why the gates fail the build
rather than warn, why the manifest is carried in the object rather than a log,
and why `ad_wide(drop_censored = TRUE)` is the default — a censored value used
as a predictor is manufactured data, and the safe default should be the one that
refuses it.

The mitigation is that the gates encode the specific defects this revision
found. They are not generic sanity checks; each one is a failure that actually
occurred.
