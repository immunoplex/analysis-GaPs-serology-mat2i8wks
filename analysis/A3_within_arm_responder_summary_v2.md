# A3 — Within-arm responder status and its determinants

**Integrated summary, reviewer responses, and replacement manuscript text**

Chapter 7 v24 · Analysis register item **A3** · Reviewer comments **C19, C20, C21, C22**
Source runs: `C3_responder_phenotype_rev1.Rmd` → `C3_responder_phenotype_rev1.html` (knitted 2026-09-22)
Superseding specification: `C3_responder_phenotype_rev2.Rmd` (**not yet knitted**)
Engine: `R/C3_responder_helpers.R` **patched** 2026-09-22
Prepared: 22 September 2026 · revised 22 September 2026 (v2)

> **Status of this document.** Parts 1–3 report the **rev1** run, which is the
> only run with numbers so far. All three issues in Part 0 have since been
> addressed by design changes implemented in `C3_responder_phenotype_rev2.Rmd`
> and a patch to `R/C3_responder_helpers.R` — see **Part 6** for what each change
> does and which Part 1–3 numbers it will supersede. **Do not send the reviewer
> responses in Part 2, or paste the replacement text in Part 3, until rev2 has
> been knitted**, because several of the quoted figures will change and at least
> one headline feature (PRN IgG1) is deliberately removed from the rev2
> predictor pool.

---

## Part 0 — Read this first: three integrity issues in the run

These affect what you can legitimately write. Two are pre-existing (they affect v24 too), one is an interpretive limit of the design.

### 0.1 The logistic CLASS screen produced no usable p-values — bug in `fit_one()` · **FIXED**

In both arms, **every** covariate in the Low/High **class** (logistic) screen returned `p (model) = —` (NA) and `sig = —`. The pseudo-R² column simultaneously reports ≈0.26–0.29 for *every* covariate — including `Parity` at AUC exactly 0.500 and `Maternal BMI (continuous)` at AUC 0.498. A McFadden pseudo-R² of 0.26 is incompatible with an AUC of 0.50. These two symptoms together indicate the logistic path is not computing what it claims.

**Most likely mechanism** (I could not execute R in this environment, so treat this as a diagnosis to verify, not a confirmed trace): in `C3_responder_helpers.R::fit_one()`, the logit branch fits

```r
m  <- glm(f, data = data, family = binomial(), na.action = na.omit)
m0 <- update(m, . ~ 1)
```

`m` drops rows where the covariate is missing; `m0`, having no covariate in the formula, is refit on *all* rows with a non-missing outcome. The two models therefore have different `nobs`, so `anova(m0, m, test = "LRT")` errors out → `p_model = NA`, while `1 - logLik(m)/logLik(m0)` still returns a number — an inflated one, because `logLik(m0)` is computed over more observations. That explains both symptoms and explains why the **score** (`lm`) screens are unaffected (their p comes from the model's own F statistic, not from a refit null).

**Consequence for your write-up:** the line *"No covariate reached p < 0.05 in this arm"* under both class screens is **not a result**. `run_clinical_screen()` selects on `!is.na(p_model) && p_model < alpha`, so nothing could be selected once p was NA. You cannot report "no clinical covariate predicted responder class (all p > 0.05)" from this run.

**What you *can* report now:** (a) the **score** (lm) screens, whose p-values are valid; (b) the **class AUCs**, which are computed independently of the broken null comparison and are uniformly weak (TdaP 0.498–0.620; TT 0.511–0.612).

**RESOLVED.** Patched in `R/C3_responder_helpers.R` on 2026-09-22. A shared
`.null_glm_same_rows()` helper now refits the intercept-only model on
`model.frame(m)` and refuses to return a null model whose `nobs` disagrees with
the fitted model, so the failure cannot recur silently. **A second instance of
the identical bug was found and fixed in `run_multi()`**, where the same
`update(m, . ~ 1)` call was not even wrapped in `tryCatch` — so any
multivariable logistic model would have hit it too. `run_clinical_screen()` also
now returns BH-adjusted q-values and can select on q (`select_on = "q"`),
consistent with A1.

The patch applied was:

```r
m0 <- tryCatch(stats::glm(stats::reformulate("1", response = outcome_col),
                          data = stats::model.frame(m),
                          family = stats::binomial()),
               error = function(e) NULL)
```

**Still to verify against v24.** The defect predates rev1, so v24's own
Supplementary Tables S.9.A–D are affected. `S9_clinical_supplementary.Rmd`
regenerates S.9.A–D as a Word document for direct comparison; diff it against
the archived supplement. If the v24 tables carry blank p-values or the inflated
pseudo-R² column, the v24 claim *"none remained significant after adjustment for
vaccine group"* needs its support re-stated from the arm-adjusted `glm` (fit
separately in the Rmd and probably unaffected) rather than from the screen. Both
the rev2 Rmd and the S.9 Rmd now carry a health-check chunk that fails loudly if
an unpatched helper is on the search path.

### 0.2 Residual same-antigen circularity · **ADDRESSED IN REV2 (elevated to primary)**

The responder score is built from **PT_IgG, FHA_IgG, PRN_IgG** (total IgG). The predictor matrix excludes exactly those three names. But it retains `PRN_IgG1`, `PT_IgG1`, `FHA_IgG1`, `PT_IgG3`, `PRN_ADCD`, and so on — subclasses and effector readouts *of the same three antigens*, which are strongly correlated with the total IgG that defines the score.

This is not a marginal concern. In the **TdaP pre-vaccination model, all 8 selected features are PT/FHA/PRN** (Table C3b-TdaP), and in the TdaP all-visit model **all 12 are PT/FHA/PRN** (Table C3-TdaP). So the headline within-arm CV-AUC of 0.830 / 0.897 rests entirely on same-antigen information. "Higher PRN IgG1 predicts a higher PRN/PT/FHA total-IgG composite" is a substantially weaker statement than the manuscript's current framing of a panel-wide independent signature.

C22's reviewer is the same person who raised the circularity objection in C19. Reporting a within-arm model whose predictors are all subclasses of the defining antigens is likely to draw the objection again in the next round. **Recommendation:** run the sensitivity analysis in §4.1 (a signature restricted to *non-defining antigens* — DT, TT, FIM, IPV plus effector function) before finalising this section, and report it alongside.

### 0.3 The score averaged pre-vaccination and delivery · **ADDRESSED IN REV2**

`maternal_visits = c("PregEarly", "MatBirth")`, and the score is the mean Blom-z across both. Pre-vaccination serology therefore contributes to roughly half of the outcome it is being used to predict. This inflates the pre-vaccination CV-AUC in **both** arms, and it is more severe in TT, where no pertussis-antigen vaccine intervenes between the two draws — TT's within-arm score is close to "this mother's baseline pertussis antibody level", so predicting it from baseline PRN IgG1 (CV-AUC 0.845) is close to tautological.

This matters because it is not quite the question C22 asked. The reviewer wants
**pre-antenatal-vaccination variables that predict the Tdap-IPV *response***.

**ADDRESSED IN REV2.** Responder status is now the within-arm Blom-standardised
mean **log10 fold-rise** in PT/FHA/PRN total IgG from `PregEarly` to `MatBirth`
(`build_maternal_delta_responder_class()`), and predictors are restricted to the
`PregEarly` draw. The outcome is now a vaccine-response quantity and the
predictors are strictly antecedent to it. Two incidental benefits: because
`log_assay_value` is log10, the delta *is* a log10 fold-change, which aligns the
effect-size unit with the fold-change convention requested under **A1 (C15)**;
and mothers are no longer scored on a quantity that includes their own baseline.

**This converts the TT arm into a genuine negative control.** TT mothers
received no pertussis antigen, so their PT/FHA/PRN titres should not rise
between the two draws. If Table R1 confirms a clear Tdap-IPV rise and a flat TT
rise, then the TT column of the rev2 specification ladder is a **noise floor**:
whatever CV-AUC pre-vaccination serology achieves for "rise" in TT is the amount
attributable to noise and regression to the mean, and the Tdap-IPV figure should
be read against it. This is a much stronger use of the TT arm than rev1 could
support, and it is the main analytic payoff of the change.

**New caveat introduced by the change — regression to the mean.** Regressing a
change score on its own baseline induces a negative association through
mathematical coupling, even under the null. The artefact's direction is **high
baseline → smaller rise**. So a *positive* baseline → High-rise association is
conservative (it runs against the artefact), while a *negative* one must not be
interpreted without a coupling-aware sensitivity analysis. Dropping PT/FHA/PRN
IgG/IgG1/IgG3 (§0.2) substantially weakens the coupling, but PRN_IgG2 and
PRN_ADCD still correlate with PRN total IgG. Part 3 of the rev2 Rmd quantifies
the within-antigen coupling directly (Table R3) so the artefact's scale is
reportable rather than assumed.

**Expect the headline CV-AUC to fall.** Some of rev1's 0.830 was the
pre-vaccination draw predicting itself. Ladder step S1b → S2 isolates exactly
how much.

### 0.4 Smaller corrections · **ALL APPLIED**

- **TT is the larger arm**, not the smaller: TT n = 153, TdaP n = 130. My rev1
  Rmd header claim ("TT is the smaller, unboosted arm") was wrong. **Applied:**
  the rev2 Rmd carries no such claim, and the framing of TT is now the negative
  control described in §0.3 rather than an underpowered afterthought. TT remains
  the *unboosted* arm, which is the part that matters.
- **PAM succeeded in both arms** in rev1 (no tertile fallback), so that caveat
  did not materialise. **Applied:** the speculative fallback warning is gone;
  rev2 reports the method actually used per arm (Table R2) instead of
  pre-emptively caveating one.
- **Clinical-covariate coverage is ~75%**: 97/130 TdaP and 114/153 TT have
  `clin_assess` data. **Applied:** coverage is now reported inline per arm in
  rev2 Part 4, in the replacement Results text (§3.1), in the Table 2B footnote
  (§3.3), and as a dedicated column in **Table S.9.D**.
- **New, from the rev2 design:** mothers without a complete `PregEarly` /
  `MatBirth` pair on at least two defining features cannot be scored under the
  rise definition, so `n_delta` may be below `n_avg`. rev2 Table R2 reports both
  side by side, and the accounting section states the exclusion explicitly. This
  is a new source of attrition that the average score did not have, and it must
  be carried into the manuscript's participant accounting.

---

## Part 1 — Integrated summary of findings

### 1.1 The v24 construct is reproduced exactly, which validates the comparison

Arm alone classified the **pooled** Low/High split at **AUC 0.780**, and the pooled class sizes were **129 Low / 154 High** — matching the manuscript's reported 0.78 and 129/154 exactly. The rev1 pipeline therefore reproduces v24 before diverging from it, so every difference below is attributable to the within-arm redefinition rather than to a pipeline change.

### 1.2 Redefining the class within arm relabels a large minority of mothers

| Arm | n | Relabelled vs pooled v24 | Detail |
|---|---|---|---|
| Tdap-IPV | 130 | **60 (46.2%)** | Of 110 mothers who were pooled-"High", 60 become within-arm **Low** |
| TT | 153 | **35 (22.9%)** | Of 109 mothers who were pooled-"Low", 35 become within-arm **High** |

Within-arm class sizes: **TdaP 80 Low / 50 High**; **TT 74 Low / 79 High**.

This is the single most useful number for the response letter. The pooled definition had compressed nearly all Tdap-IPV mothers into "High" — 110 of 130 — which is precisely the circularity C19 identified. Restricting to within-arm ranks recovers a genuine 80/50 internal contrast among vaccinated mothers.

**Important interpretive constraint:** within-arm High/Low are *relative ranks internal to each arm*. TT's 51.6% "High" versus TdaP's 38.5% "High" carries no biological meaning, and the two arms' "High" labels are not on a common scale. The manuscript must not compare them as though they were.

### 1.3 The class remains a coordinated multi-antigen construct in both arms

| Arm | Antigen | High−Low Δz | AUC (class) | Loading on score |
|---|---|---|---|---|
| TdaP | PRN IgG | 1.206 | 0.907 | 0.821 |
| TdaP | PT IgG | 1.092 | 0.914 | 0.845 |
| TdaP | FHA IgG | 0.992 | 0.898 | 0.827 |
| TT | PT IgG | 1.385 | 0.925 | 0.825 |
| TT | FHA IgG | 1.337 | 0.916 | 0.875 |
| TT | PRN IgG | 1.243 | 0.888 | 0.835 |

All three antigens load positively in both arms (0.82–0.88), and AUCs are 0.898–0.914 (TdaP) and 0.888–0.925 (TT) — essentially unchanged from the pooled 0.90–0.93. The "coordinated profile rather than any single antigen" claim survives arm restriction intact. Note these AUCs are decompositional, not predictive: each antigen is a component of the score it is being scored against.

The dominant antigen differs by arm (PRN in TdaP, PT in TT), but the Δz gaps are close enough that I would not build an argument on the ordering.

### 1.4 Clinical covariates: null in Tdap-IPV; two nominal hits in TT that do not survive multiplicity

**Tdap-IPV — responder score (valid p-values):** nothing significant. All 17 tests p ≥ 0.219 (lowest: delivery mode 0.219, infant sex 0.312, birth weight 0.352). R² ≤ 0.018 throughout. This is a clean, reportable null, and it is now a genuinely *within-vaccinated-group* null rather than a "beyond the arm" null.

**TT — responder score:** two nominal hits out of 17 tests:
- `vaccine_birth_interval_days` (continuous), R² = 0.043, **p = 0.027**
- `maternal_age` (tertile), R² = 0.059, **p = 0.035**

Multivariable (TT, lm): interval β = 0.0108 (p = 0.031); maternal age T2-mid β = 0.451 (p = 0.011); T3-high β = 0.211 (p = 0.229).

**These should not be reported as findings.** Three reasons: (a) 17 tests at α = 0.05 yields ~0.85 expected false positives, and two hits is entirely consistent with chance; (b) under BH correction across the 17 tests neither survives (smallest q ≈ 0.45); (c) the maternal-age effect is non-monotonic — the middle tertile exceeds both the low and high tertiles — which is the signature of noise rather than a dose-response. Given that **A1 (C9/C15) commits you to harmonising multiplicity correction across the chapter**, reporting an uncorrected p = 0.027 here while applying BH elsewhere would be internally inconsistent and the reviewer would be right to flag it.

The interval association in TT is also difficult to interpret substantively: TT mothers received tetanus toxoid, so "vaccination-to-delivery interval" for them indexes gestational timing rather than pertussis-antigen exposure, while the outcome is a *pertussis* IgG composite. Worth noting that the R² of 0.043 is consistent with the manuscript's existing statement that the interval explained little variation (partial R² ≤ 0.05).

**Class (logistic) screens:** uninterpretable p-values in both arms (§0.1). AUCs are uniformly weak — TdaP 0.498–0.620 (best: infant sex 0.620), TT 0.511–0.612 (best: gestational age at delivery, tertile, 0.612). The pooled v24 range was 0.45–0.66, so the within-arm picture is the same: no clinical discrimination worth reporting.

### 1.5 The serological signature survives arm restriction — this is the headline result

| Model | TdaP CV-AUC | TT CV-AUC |
|---|---|---|
| Pre-vaccination serology only (`PregEarly`) — **primary per C22** | **0.830** (8 features) | 0.845 (25 features) |
| All maternal-visit serology — secondary | **0.897** (12 features) | 0.852 (14 features) |

Predictor matrices: 86 features across both maternal visits, 43 at `PregEarly`, identically sized in both arms.

Compared with v24's arm-adjusted pooled figures (all-visit 0.92, pre-vaccination 0.88), the within-TdaP values are modestly attenuated (0.897, 0.830) but **the substantive conclusion is unchanged, and now non-circular**. This is the strongest point available for the response letter: the reviewer's objection was that the finding might be an artifact of pooling, and it is not.

**The strongest single feature moves from delivery to pre-vaccination.** v24 reported PRN IgG1 *at delivery* as the leading non-defining feature (AUC 0.91). Within Tdap-IPV, the leader is now **PRN IgG1 at pre-vaccination (AUC 0.854)**, with delivery PRN IgG1 at 0.817 and delivery PT IgG1 at 0.841. In the penalised pre-vaccination model, `PRN_IgG1@PregEarly` carries by far the largest coefficient (0.577, next largest 0.215). This shift *supports* the "phenotype partly pre-dates vaccination" reading more directly than v24 did.

**DT and IPV contributions were an artifact of pooling.** v24 reported "diphtheria-specific and co-administered poliovirus-specific responses" among the retained features. Within Tdap-IPV, **no DT or IPV feature is selected in either model**. This is exactly what should happen: Tdap-IPV contains diphtheria toxoid and inactivated poliovirus, so DT- and IPV-specific antibodies were tracking vaccine allocation, and vaccine allocation was tracking the pooled responder class. Removing the arm removes them. This is a clean, concrete illustration that C19's objection was correct, and volunteering it will read well.

**Cross-arm generalisability:** `PRN_IgG1@PregEarly` is the top pre-vaccination feature in **both** arms (TdaP coefficient 0.577; TT 0.995). Read with the §0.3 caveat, this supports pre-existing PRN-directed IgG1 as a general marker of maternal pertussis-antibody standing rather than something specific to the vaccine response. TdaP univariate leaders also include ADCD readouts (`PRN_ADCD@MatBirth` 0.768, `PT_ADCD@MatBirth` 0.761, `FHA_ADCD@PregEarly` 0.751), consistent with the coordinated-profile framing.

The TT pre-vaccination model selected 25 of 43 features with many small negative coefficients on DT/TT/IPV terms (`DT_IgG2` −0.238, `IPV1_IgG2` −0.237, `TT_IgG` −0.194). I would not interpret these individually: 25 features on n = 153 with a dense, weakly-shrunk solution is a regime where individual coefficient signs are unstable. Report the TT CV-AUC and the PRN IgG1 concordance; leave the rest.

### 1.6 One-line bottom line

Within vaccinated (Tdap-IPV) mothers, responder status is **not** explained by routine clinical or obstetric variables, but **is** substantially predictable from the mother's own pre-vaccination antibody profile (CV-AUC 0.830, rising to 0.897 with delivery serology) — led by pre-vaccination PRN-specific IgG1. The same pre-vaccination leader appears in TT, suggesting a general pre-existing-immunity trait. The v24 conclusion therefore holds, with the arm-circularity removed, one previously-reported component (DT/IPV) withdrawn as an artifact, and the temporal emphasis shifted toward the pre-vaccination draw.

---

## Part 2 — Comment-by-comment responses

> **Contingent on rev1.** Drafted against rev1 numbers. The C21 reply is now
> safe to finalise once the repaired screen is re-run (§0.1 is fixed). The C22
> reply quotes CV-AUC 0.83/0.90 and names PRN IgG1 — **both will change under
> rev2**, and PRN IgG1 is no longer in the primary predictor pool. Hold C22
> until rev2 is knitted.

Drafted for the tracker's **ASSESSMENT AND RATIONALE** and **REPLY FOR THE RESPONSE LETTER** boxes. All four are **Accept**.

### C19 — "Responder status is largely a proxy for the vaccine arm — circularity"

**Triage:** Accept.

**Assessment.** The reviewer is right, and the magnitude is now quantified. Under the pooled definition, 110 of 130 Tdap-IPV mothers were classified "High" and arm alone recovered the split at AUC 0.780. Rather than adding a caveat sentence, we removed the circularity by re-deriving the class within each arm; 46.2% of Tdap-IPV mothers are relabelled as a result. The caveat the reviewer proposed is no longer needed in that form, because responder status is no longer a mixed vaccine-plus-serology construct — though we now state explicitly that within-arm classes are relative ranks and are not comparable between arms.

**Reply for the response letter.**
> We agree, and have addressed this structurally rather than with a caveat. Responder status is now defined within each vaccine arm, so vaccine allocation can no longer contribute to the classification (analysis A3; Results C, Table 2, Figure 4). We quantify the extent of the original problem in the revised text: 46.2% of Tdap-IPV mothers are reclassified under the within-arm definition. We also note explicitly that within-arm High/Low are relative ranks and are not comparable across arms.

### C20 — "Define responders within the Tdap-IPV group rather than across both arms"

**Triage:** Accept.

**Assessment.** Implemented. `build_maternal_responder_class()` is now applied to each arm's own subset of the serology data, so all Blom ranks, the PAM clustering, and the resulting threshold are internal to the arm. PAM selected k = 2 successfully in both arms. Within Tdap-IPV this yields 80 Low / 50 High. The per-antigen decomposition is essentially unchanged (AUCs 0.898–0.914, loadings 0.82–0.85), so the "coordinated multi-antigen profile" characterisation is not an artifact of pooling.

We additionally ran the identical procedure in the TT arm. This goes beyond the comment, and we explain why in the revised text: TT mothers received no pertussis antigen, so within-TT variation reflects pre-existing or naturally-acquired immunity, which makes TT a generalisability check on any predictor found in Tdap-IPV.

**Reply for the response letter.**
> Done. The Low/High classification is now derived separately within each arm, using each arm's own rank distribution and clustering (Methods; Results C). Within Tdap-IPV, 130 mothers split 80 Low / 50 High. The per-antigen structure of the class is unchanged (AUC 0.90–0.91, loadings 0.82–0.85), indicating that the coordinated multi-antigen character of the phenotype was not an artifact of pooling the arms. We also report the same analysis within the TT arm as a generalisability check, since TT mothers received no pertussis antigen and their within-arm variation therefore indexes pre-existing immunity.

### C21 — "Have you tried univariate regression in the Tdap-IPV group only? Does it look the same?"

**Triage:** Accept.

**Assessment.** Yes, and it looks the same — null. Within Tdap-IPV, none of the ten covariates (continuous or tertile form) is associated with the responder score; all 17 tests give p ≥ 0.219 and R² ≤ 0.018, and univariate class AUCs span 0.498–0.620. The v24 conclusion that routine clinical and obstetric variables add nothing is therefore not a consequence of the arm dominating the model — it holds inside the vaccinated group, where there is no arm left to dominate.

Two nominal associations appear in the TT arm (vaccination-to-delivery interval, p = 0.027; maternal age tertile, p = 0.035), but neither survives BH correction across the 17 tests, the age effect is non-monotonic, and we do not report them as findings.

**Pending, per §0.1:** the logistic class-screen p-values must be recomputed before this response is finalised. The narrative above rests on the linear score screen (valid) and the class AUCs (valid); it does not depend on the class-screen p-values, but the revised text should not cite them either, and v24's Supplementary Tables S.9.A–D should be checked for the same defect.

**Reply for the response letter.**
> Yes — we have now run the full univariate screen within the Tdap-IPV group alone, and the result is unchanged: no clinical or obstetric covariate was associated with responder status (all p ≥ 0.22; R² ≤ 0.02; univariate class AUC 0.50–0.62; Results C, Supplementary Table S.9). The absence of clinical predictors is therefore not an artifact of vaccine allocation absorbing the signal. For completeness we report the same screen in the TT arm, where two covariates reached nominal significance but neither survived correction for multiple testing.

### C22 — "Run the penalised responder model in Tdap-IPV only; pre-vaccination serology is the policy-relevant predictor"

**Triage:** Accept.

**Assessment.** Implemented, and the finding holds. Restricted to Tdap-IPV mothers, with no arm term (arm is constant), the pre-vaccination model reaches a cross-validated AUC of **0.830** and the all-maternal-visit model **0.897**, versus 0.88 and 0.92 in the pooled arm-adjusted version. We have restructured the section to lead with the pre-vaccination model, as the reviewer suggests, since it is the only one that could inform practice without a vaccination study.

Two changes to the reported detail follow directly from the arm restriction, and we flag both as corrections rather than burying them:

1. The strongest individual non-defining feature moves from **PRN IgG1 at delivery** (v24, pooled, AUC 0.91) to **PRN IgG1 at pre-vaccination** (within-arm, AUC 0.854; largest penalised coefficient in the baseline model). This strengthens rather than weakens the "partly pre-existing" interpretation.
2. The diphtheria- and poliovirus-specific contributions reported in v24 **disappear entirely** within Tdap-IPV. Tdap-IPV contains DT and IPV, so those features were proxies for vaccine allocation. Removing them sharpens the signature to a pertussis-specific pre-existing-immunity profile.

We also note the same pre-vaccination leader (PRN IgG1) tops the TT model, which suggests it reflects a general property of maternal pertussis-antibody standing.

**Two limitations we should state rather than have raised in round two** (see §0.2, §0.3): every feature selected in the within-Tdap-IPV models is a subclass or effector readout of one of the three defining antigens, so the model is less independent of the score than "excluding the three defining features" implies; and the score averages the pre-vaccination and delivery draws, so pre-vaccination serology contributes to roughly half of its own outcome. Both are addressable — see §4.

**Reply for the response letter.**
> Done, and we have made the pre-vaccination model primary as you suggest. Restricted to Tdap-IPV vaccinees, pre-vaccination serology alone classified within-arm High versus Low responders with a cross-validated AUC of 0.83, rising to 0.90 when delivery serology was added (Results C, Table 2, Figure 4) — close to the pooled estimates and no longer dependent on vaccine allocation. The leading feature is now pre-vaccination PRN-specific IgG1, which supports your reading that the informative signal is measurable before vaccination. We also report two corrections that follow from the restriction: the strongest feature moves from the delivery to the pre-vaccination draw, and the diphtheria- and poliovirus-specific contributions reported previously do not survive, since those antigens are components of Tdap-IPV and were tracking allocation. We have added a limitation noting that the retained features are subclasses of the defining antigens, and report a sensitivity analysis restricted to non-defining antigens.

---

## Part 3 — Replacement manuscript text

> **Contingent on rev1.** Every figure quoted below comes from the rev1 run.
> §3.1 paragraph 3 and the Table 2B serology rows will need renumbering after
> rev2, and the "pre-vaccination PRN-specific IgG1" clause must either move to a
> clearly-labelled secondary model or come out. The structural edits — removing
> the arm rows from Table 2, re-plotting Figure 4, the within-arm framing, the
> coverage footnotes — are unaffected by rev2 and can be actioned now.

All numbers below come from the rev1 run. Decimal-separator style is inconsistent in v24 (both `0.78` and `0·90`); I have used periods throughout and flag this for harmonisation under **A1**.

> **Contingency:** §3.1 paragraph 2 and the Table 2B clinical row are worded to avoid the broken class-screen p-values (§0.1). If you patch `fit_one()` and the class p-values come back non-significant as expected, you may optionally add "and none reached significance in the logistic class model" — but do not add it before that run.

### 3.1 Results C — replacement paragraphs

Replaces the three paragraphs beginning *"Because the two maternal vaccine groups diverged before delivery…"* through *"…with pre-vaccination PRN- and FHA-specific IgG1 also retained."*

> **C. Pre-existing serological breadth identifies mothers with higher antibody responses within each vaccine group**
>
> Having established that the two maternal vaccine groups diverged before delivery, we next asked what distinguished mothers who mounted a strong ("High") from a weak ("Low") pertussis-specific response. Because vaccine allocation is itself the dominant influence on pertussis-specific IgG, classifying responders across both arms would largely recover allocation rather than any response phenotype: when the classification was derived across the pooled cohort, vaccine group alone recovered it with an AUC of 0.78 and 110 of 130 Tdap-IPV mothers were assigned to the High class. We therefore derived responder status **separately within each arm**, using each arm's own rank distribution, so that allocation cannot contribute to the classification (see Methods). Relative to the pooled definition, 46.2% of Tdap-IPV mothers and 22.9% of tetanus-toxoid mothers were reclassified. Within Tdap-IPV, 130 mothers divided into 80 Low and 50 High responders; within tetanus toxoid, 153 mothers divided into 74 Low and 79 High. High and Low are relative ranks within an arm and are not comparable between arms. Responder status continued to reflect a coordinated profile rather than any single antigen: within Tdap-IPV, PT-, FHA- and PRN-specific IgG each discriminated the class (AUC 0.90–0.91) and loaded positively on the score (0.82–0.85), with closely similar values within tetanus toxoid (AUC 0.89–0.93; loadings 0.83–0.88; Table 2A).
>
> Routine clinical and obstetric variables did not distinguish responders within either arm (Supplementary Tables S.9.A–D). Across ten covariates (maternal age, body-mass index, parity, haemoglobin, gestational age at vaccination and at delivery, the vaccination-to-delivery interval, delivery mode, birthweight and infant sex), each tested in continuous and tertile form, no covariate was associated with the responder score within Tdap-IPV (all p ≥ 0.22; R² ≤ 0.02), and univariate discrimination of the Low/High class was weak (AUC 0.50–0.62). Within tetanus toxoid, the vaccination-to-delivery interval and maternal age reached nominal significance (p = 0.027 and p = 0.035 respectively) but neither survived correction for multiple testing across the covariate set, and the maternal-age association was non-monotonic across tertiles; we do not interpret either as a determinant of responder status. Clinical covariate analyses were restricted to mothers with complete clinical assessment (97 of 130 Tdap-IPV; 114 of 153 tetanus toxoid).
>
> By contrast, the mother's own antibody profile predicted her responder status within her own arm. Among Tdap-IPV vaccinees, a penalised model restricted to **pre-vaccination (early-pregnancy) serology**, excluding the three IgG measures used to define the score, classified within-arm High versus Low responders with a cross-validated AUC of 0.83; adding the delivery draw raised this to 0.90 (Table 2B, Figure 4). Because pre-vaccination serology can be measured without a vaccination study, this is the more directly informative of the two models. The leading individual feature was **pre-vaccination PRN-specific IgG1** (univariate AUC 0.85; largest coefficient in the penalised pre-vaccination model), followed by PT-specific IgG1 at delivery (0.84) and PRN-specific IgG1 at delivery (0.82), with further contributions from PT- and PRN-specific IgG2, IgG3 and IgG4, FHA-specific IgG1, and antibody-dependent complement deposition to PT, FHA and PRN. The same within-arm analysis in the tetanus-toxoid group gave a comparable cross-validated AUC (0.85 for pre-vaccination serology) and identified the same leading feature, pre-vaccination PRN-specific IgG1, indicating that this signal is not specific to the vaccine response but reflects pre-existing pertussis-directed immunity. Diphtheria- and poliovirus-specific responses, which contributed in a pooled analysis, were not retained within Tdap-IPV; because these antigens are components of Tdap-IPV, their apparent contribution reflected vaccine allocation rather than responder status.

### 3.2 Interval-sensitivity paragraph — small amendment

The existing paragraph (*"Because delivery titres contributed to the responder definition…"*) still stands, but two edits are needed:

- Add after *"(within-group partial R²≤0·05; all p>0·1)"*: "consistent with the small, non-significant association between the interval and the within-arm responder score observed in the tetanus-toxoid group (R² = 0.04)".
- Change *"did not materially alter responder classification or the vaccine-group association"* → *"did not materially alter within-arm responder classification"*. The vaccine-group association is no longer part of this construct.

### 3.3 Table 2 — replacement structure

**Table 2A** — add an arm column; drop the pooled n:

| Arm | Defining antigen | High−Low Δz | AUC (class) | Loading on score |
|---|---|---|---|---|
| Tdap-IPV (n=130) | PT IgG | 1.09 | 0.91 | 0.85 |
| | FHA IgG | 0.99 | 0.90 | 0.83 |
| | PRN IgG | 1.21 | 0.91 | 0.82 |
| Tetanus toxoid (n=153) | PT IgG | 1.39 | 0.93 | 0.83 |
| | FHA IgG | 1.34 | 0.92 | 0.88 |
| | PRN IgG | 1.24 | 0.89 | 0.84 |

*Caption:* **A. Per-antigen decomposition of the within-arm responder categories.** For each defining antigen, the maternal Blom-standardised response (averaged over the two maternal visits, ranked within arm): the High-minus-Low difference, the antigen's discrimination of the within-arm class, and its loading (correlation) on the within-arm score. All three contribute positively in both arms. High and Low are relative ranks within an arm and are not comparable between arms. Values are decompositional, not predictive: each antigen is a component of the score against which it is scored.

**Table 2B** — the arm rows must go; the ladder is now per-arm:

| Predictor of within-arm Low/High responder status | Metric | Tdap-IPV | Tetanus toxoid | Interpretation |
|---|---|---|---|---|
| Ten clinical / pregnancy covariates | score p; class AUC | all p ≥ 0.22; 0.50–0.62 | 2/17 nominal, none after correction; 0.51–0.61 | no demographic predictor |
| Pre-vaccination (early-pregnancy) serology | CV-AUC | **0.83** | 0.85 | responder status partly pre-existing |
| All maternal serology (IgG1-led) | CV-AUC | **0.90** | 0.85 | coordinated, panel-wide breadth |

*Caption:* **B. Determinants of within-arm maternal responder status** (Tdap-IPV n = 130, 80 Low / 50 High; tetanus toxoid n = 153, 74 Low / 79 High). Responder status, the covariate screen and the penalised models were all derived separately within each arm; no arm term is included, as arm is constant within each analysis. The serology matrix excluded the three total-IgG features defining the score (86 features across both maternal draws; 43 at the pre-vaccination draw). Clinical analyses were restricted to mothers with complete clinical assessment (97 and 114 respectively). Univariate serology leaders within Tdap-IPV: pre-vaccination PRN IgG1 0.85, delivery PT IgG1 0.84, delivery PRN IgG1 0.82, pre-vaccination FHA IgG1 0.79, pre-vaccination PT IgG1 0.77. Retained features are subclasses and effector readouts of the three defining antigens; see Limitations. Descriptive/predictive, not causal.

**Rows to delete:** "Maternal arm only — AUC 0.78 — the vaccine is the dominant input" and the arm OR 15.9 parenthetical. Both are properties of the discarded pooled construct. If you want to retain the 0.78 anywhere, it belongs in the Results C first paragraph as *justification for the redesign* (where §3.1 puts it), not in Table 2 as a determinant.

### 3.4 Figure 4 — re-plot required

The current left panel is a three-rung ladder (arm alone 0.78 → +pre-vaccination 0.88 → +all serology 0.92). That ladder no longer exists: there is no arm rung, and the remaining two rungs are per-arm. **Figure 4 cannot be patched by editing the caption; the underlying panels need regenerating.**

Suggested replacement, retaining the three-panel structure:

- **(Left)** Within-arm cross-validated AUC for pre-vaccination serology and for all maternal serology, grouped by arm (four bars). Optionally annotate the pooled v24 values as a greyed reference to make the comparison explicit for the reviewer.
- **(Middle)** Univariate discrimination of the leading **pre-vaccination** features, within Tdap-IPV. This is the panel C22 most directly asks for, and putting Tdap-IPV alone here keeps it clean.
- **(Right)** Univariate discrimination of leading features across both maternal draws, within Tdap-IPV, hatched/solid for pre-vaccination/delivery as at present.

If you want the TT comparison in the figure rather than text-only, Figure C1 from the rev1 HTML (top-15 by arm, faceted) is already a usable panel; it would suit a supplementary figure better than main-text Figure 4.

*Draft caption:*
> **Figure 4. Determinants of within-arm maternal responder status.** Mothers were classified as High or Low pertussis-specific responders from a breadth score combining maternal PT, FHA and PRN IgG across the two pregnancy draws, derived **separately within each vaccine arm** (Tdap-IPV n = 130, 80 Low / 50 High; tetanus toxoid n = 153, 74 Low / 79 High). High and Low are relative ranks within an arm and are not comparable between arms. **(Left)** Cross-validated discrimination of within-arm High versus Low responders by pre-vaccination (early-pregnancy) serology and by all maternal serology, within each arm; penalised models exclude the three IgG features used to define the score and contain no arm term. **(Middle)** Univariate discrimination (AUC) of the leading pre-vaccination serology features within Tdap-IPV. **(Right)** Univariate discrimination of the leading maternal serology features within Tdap-IPV across both draws; hatched bars denote pre-vaccination and solid bars delivery measurements. Bars are coloured by antigen and exclude the three score-defining features. Clinical and obstetric covariates (not shown) did not discriminate responder status within either arm. *[abbreviation list unchanged]*

### 3.5 Results J — flagged dependency, text not yet replaceable

Section J currently reports:

> *"The continuous responder score added predictive information beyond vaccine arm alone (ΔCV-R² +0.105 for PTNA, +0.161 for SBA and +0.088 for B. pertussis-specific total IgG binding), whereas the binary High/Low class added less (+0.029, +0.059 and +0.004)."*

Every number here is computed from the **pooled** responder score and is framed as an increment "beyond vaccine arm alone". Both the input and the framing are superseded by A3. The increments must be recomputed using the within-arm score before this paragraph can be rewritten, and the "beyond vaccine arm" comparison needs replacing with a within-arm baseline.

I have not drafted replacement text for Section J because it would require inventing numbers. This is a **downstream dependency of A3 that is not yet discharged** — see §5.

Note also that the substantive conclusion of Section J may *change direction*, not just shift: a large part of the pooled score's apparent predictive value beyond "vaccine arm" could have been the arm information embedded in the score itself. If so, the within-arm score may add less than +0.105/+0.161/+0.088, and the section's conclusion ("informative beyond vaccine arm, but most of its value captured by matched IgG1") could become simply "largely captured by matched IgG1". Worth anticipating.

### 3.6 Methods summary sentence

Replaces *"We then classified mothers as low or high responders from their pertussis-specific … total IgG and tested whether clinical covariates or a wider maternal-serology signature (arm-adjusted elastic-net logistic regression, cross-validated AUC) predicted this phenotype beyond the vaccine arm; a pre-vaccination model and an interval-adjustment analysis tested whether it pre-dated vaccination."*

> We then classified mothers as low or high responders from their pertussis-specific (PT, filamentous haemagglutinin and pertactin) total IgG, deriving the classification **separately within each maternal vaccine arm** so that vaccine allocation could not contribute to it, and tested within each arm whether clinical covariates or a wider maternal-serology signature (elastic-net logistic regression, cross-validated AUC, with no arm term) predicted this phenotype. A model restricted to pre-vaccination serology was specified as the primary analysis, since pre-vaccination measurements are obtainable without a vaccination study; an interval-adjustment analysis tested whether the signal reflected delivery timing.

### 3.7 Discussion — replacement paragraph

Replaces *"The predominantly quantitative effect of maternal Tdap-IPV arose mainly during the maternal response…"* through *"…independent predictors of infant antibody variation."*

> The predominantly quantitative effect of maternal Tdap-IPV arose mainly during the maternal response between vaccination and delivery. Because vaccine allocation is the dominant influence on pertussis-specific IgG, we characterised responder heterogeneity within each arm rather than across them; a pooled classification would largely have recovered allocation itself. Within Tdap-IPV vaccinees, responder status was not explained by routine clinical or pregnancy variables in this healthy, HIV-negative cohort. Instead, it reflected a coordinated multi-antigen, multi-subclass serological profile that was already substantially detectable before vaccination: pre-vaccination serology alone discriminated within-arm High from Low responders with a cross-validated AUC of 0.83, led by pre-vaccination pertactin-specific IgG1. The same leading feature emerged within the tetanus-toxoid group, whose mothers received no pertussis antigen, indicating that this reflects pre-existing pertussis-directed immunity — shaped by prior vaccination, infection and immune memory — rather than a property of the vaccine response itself. Conversely, the diphtheria- and poliovirus-specific contributions apparent in a pooled analysis did not survive restriction to Tdap-IPV, as those antigens are components of the vaccine and tracked allocation. These findings extend previous work linking higher baseline pertussis antibodies to stronger post-vaccination responses, including associations between pre-existing FIM antibodies and broader subsequent immunity^16^, and between maternal childhood priming and antibodies transferred after Tdap during pregnancy^17^. Pre-vaccination antibody breadth and composition may therefore help explain maternal response heterogeneity, although these analyses do not establish them as clinical biomarkers or as independent predictors of infant antibody variation.

**What changed and why:**
- "Although vaccine allocation was the strongest determinant of responder status, high and low responders occurred in both study arms" is **removed**. It described the pooled construct, and "occurred in both arms" is now definitionally true rather than a finding.
- The pre-existing-immunity claim is **strengthened**, because it is now supported non-circularly and by concordance across two arms.
- The DT/IPV withdrawal is **added** — it is a clean illustration of why the redesign mattered.

### 3.8 Limitations — additions

Append to the limitations paragraph (*"Several limitations should also be considered…"*):

> Responder status was derived within each vaccine arm, so High and Low denote relative rank within an arm and are not comparable between arms; within-arm analyses also have lower power than the pooled analysis they replace. The serological features retained by the within-arm penalised models were predominantly IgG subclasses and effector readouts of the same three antigens (PT, FHA and PRN) whose total IgG defines the responder score; although the defining measures themselves were excluded, the signature is therefore not fully independent of the phenotype it predicts, and a sensitivity analysis restricted to non-defining antigens is reported in the Supplementary information. The responder score also averages the pre-vaccination and delivery draws, so pre-vaccination serology contributes to part of the outcome it is used to predict; this limits interpretation of the pre-vaccination model as a purely prospective predictor of the vaccine response, particularly in the tetanus-toxoid group, where no pertussis antigen was administered between the two draws.

---

## Part 4 — Status of the recommended follow-ups

All three §0.1–0.3 items are now implemented rather than pending. What remains is
execution and two open choices.

| Item | Status | Where |
|---|---|---|
| Repair the logistic null-model refit (§0.1) | **Done** | `R/C3_responder_helpers.R`, `.null_glm_same_rows()`; second instance in `run_multi()` also fixed |
| BH multiplicity correction on the covariate screen (A1 consistency) | **Done** | `run_clinical_screen(..., select_on = "q")`, `q_model` column |
| Restricted antigen-class predictor pool (§0.2) | **Done, elevated to primary** | `build_predictor_exclusions()`, `classify_antigen_group()`, rev2 spec S3 |
| Rise-based responder endpoint (§0.3) | **Done, primary** | `build_maternal_delta_responder_class()`, rev2 |
| Regenerate S.9.A–D for comparison | **Done (needs knitting)** | `S9_clinical_supplementary.Rmd` → Word |
| Knit rev2 and read the ladder | **Outstanding — blocks Parts 2 and 3** | — |
| IPV in or out of the primary pool | **Decided: out**, applied to all specs | `include_ipv: FALSE` |
| Confirm the S.9.A–D panel mapping | **Open — see §4.2** | — |

### 4.1 Knitting rev2 is the gate on everything downstream

Parts 1–3 of this document report rev1. The reviewer replies and replacement
paragraphs are drafted against rev1 numbers, and several will move. Read the
rev2 ladder (Table C2) in this order:

1. **S1b → S2** (same predictor pool, average → rise outcome): how much of
   rev1's 0.830 was the pre-vaccination draw predicting itself.
2. **S2 → S3** (same outcome, rev1 pool → restricted pool): how much was
   same-antigen information.
3. **S3 → S4** (restricted → no defining antigen at all): whether any signal
   survives in genuinely independent antigens.
4. **TdaP vs TT within each row**: the noise floor, given TT should not rise.

The honest possibilities include S3 landing near 0.5–0.6 in Tdap-IPV, which
would mean the pre-existing-serology claim rests on same-antigen information and
the Discussion needs materially weaker wording than §3.7 currently drafts. That
is a real outcome worth knowing before the response letter commits.

### 4.2 The S.9.A–D panel mapping is inferred, not known

I do not have the v24 supplementary file, so I inferred the A–D structure from
how the manuscript cites it (S.9.A–D for the clinical/obstetric screen; S9c–d
cited again in Section J for clinical predictors of function). My regenerated
set is:

| Panel | Content |
|---|---|
| **S.9.A** | Univariate linear association with the responder score, by arm |
| **S.9.B** | Univariate logistic discrimination of the Low/High class, by arm (**the panel the bug affected**) |
| **S.9.C** | Multivariable models among covariates surviving BH correction |
| **S.9.D** | Form selection, coverage and missingness, by arm |

If v24's S.9.C/S.9.D actually hold the Section J functional-prediction
covariates rather than form selection, the mapping is wrong and the panels need
renumbering. **Upload the v24 supplementary file and I will realign the panels
and produce a side-by-side diff of the changed cells.**

### 4.3 Remaining open item not yet addressed

The `MatBirth`-inclusive predictor pool is deliberately dropped for the rise
outcome, because `MatBirth` is one of the two terms in the delta and including it
would be circular by construction. This means rev2 has **no equivalent of v24's
"all maternal serology, CV-AUC 0.92" model**. If you want a concurrent-serology
model for the manuscript, it has to be framed against a different outcome (e.g.
delivery-only responder status), not against the rise. Spec S1 retains the
all-visit model against the average score as the reference for that row.

## Part 5 — Downstream dependencies created by A3

| Consumer | What breaks | Action |
|---|---|---|
| **Results J** / `C6_responder_in_model` | Uses the pooled responder score and frames increments "beyond vaccine arm". Both superseded. | Re-run with within-arm score; rewrite §3.5. Conclusion may change, not just numbers. |
| **Figure 4** | Left-panel ladder includes an arm rung that no longer exists. | Re-plot (§3.4). Caption edit alone is insufficient. |
| **Table 2A/2B** | Pooled n = 283; arm-only and arm-adjusted rows. | Replace per §3.3. |
| **Methods summary** | Describes arm-adjusted model and pooled classification. | Replace per §3.6. |
| **Supplementary S.9.A–D** | Pooled screens; possibly affected by §0.1 defect. | Regenerate within-arm; audit for NA p-values. |
| **Abstract** | Check for any "beyond the vaccine arm" phrasing tied to the responder phenotype. | Not reviewed here — worth a grep. |
| **A4, A5** | A5 (C39) is prospective prediction of infant function from pre-vaccination maternal parameters, and now shares the rise-endpoint machinery (`maternal_delta_matrix()`). A4 is independent. | Run A5 on the rev2 engine. |
| **A1 (C9/C15)** | rev2 emits BH q-values and log10 fold-change units, so A3 is now consistent with A1 ahead of A1 being formally settled. | Confirm BH (not Bonferroni) is the chapter-wide choice. |
| **Participant accounting** | The rise definition excludes mothers without a complete draw pair, a new source of attrition. | Carry `n_delta` into the flow/accounting. |

---

## Appendix — key numbers at a glance

| Quantity | Pooled (v24) | Within Tdap-IPV | Within TT |
|---|---|---|---|
| n | 283 | 130 | 153 |
| Class split | 129 Low / 154 High | 80 Low / 50 High | 74 Low / 79 High |
| Classification method | PAM | PAM | PAM |
| Relabelled vs pooled | — | 60 (46.2%) | 35 (22.9%) |
| Arm-alone AUC | 0.780 | n/a (constant) | n/a (constant) |
| Defining-antigen class AUC | 0.90–0.93 | 0.898–0.914 | 0.888–0.925 |
| Defining-antigen loadings | 0.86–0.89 | 0.82–0.85 | 0.83–0.88 |
| Clinical — score screen | (arm-adjusted, all NS) | all p ≥ 0.219; R² ≤ 0.018 | 2/17 nominal; none after BH |
| Clinical — class AUC | 0.45–0.66 | 0.498–0.620 | 0.511–0.612 |
| Pre-vaccination serology CV-AUC | 0.88 (arm-adjusted) | **0.830** (8 feat.) | 0.845 (25 feat.) |
| All maternal serology CV-AUC | 0.92 (arm-adjusted) | **0.897** (12 feat.) | 0.852 (14 feat.) |
| Top non-defining feature | PRN IgG1 @ delivery (0.91) | **PRN IgG1 @ pre-vacc (0.854)** | PRN IgG1 @ pre-vacc |
| DT / IPV features retained | yes | **none** | few, small, negative |
| Clinical data coverage | — | 97/130 | 114/153 |

---

## Part 6 — What changed in this revision (v2 of this document)

### Engine patch — `R/C3_responder_helpers.R`

| Change | Detail |
|---|---|
| `.null_glm_same_rows()` added | Refits the intercept-only model on `model.frame(m)`; returns `NULL` rather than a mismatched model if `nobs` disagree, so the defect cannot recur silently. |
| `fit_one()` logistic branch | Now uses the helper. Fixes the all-NA `p_model` and the inflated McFadden pseudo-R². |
| `run_multi()` logistic branch | **Second instance of the same bug**, previously un-`tryCatch`ed. Now uses the helper. |
| `run_clinical_screen()` | Gains `p_adjust_method` and `select_on`; emits `q_model` and `sig_q`. BH correction is applied over unique covariates (each covariate's better-fitting form), so the continuous and tertile forms of one covariate count as one hypothesis rather than two. |
| `maternal_delta_matrix()` | New. Subject × feature Blom-standardised log10 fold-rise between two visits. |
| `build_maternal_delta_responder_class()` | New. Rise-based within-arm Low/High classification (PAM k=2, median fallback), with a `min_features` completeness rule. |
| `maternal_delta_long()` | New. Raw per-mother fold-rises for construct-validity reporting. |
| `ANTIGEN_CLASS_MAP`, `classify_antigen_group()`, `split_feature()` | New. The agreed four-class antigen taxonomy. |
| `build_predictor_exclusions()` | New. Builds the exclusion vector; `include_ipv` defaults to **FALSE** per the agreed spec, and a `drop_defining_antigens_entirely` flag gives the strict bound. |
| `describe_predictor_pool()` | New. Reports the composition of a retained feature pool by antigen class. |

The patch is additive apart from the two bug sites, so existing callers of
`build_maternal_responder_class()` and `run_clinical_screen()` keep working;
`select_on` defaults to `"p"`, preserving historical selection behaviour unless
asked for `"q"`.

### New analysis files

- **`C3_responder_phenotype_rev2.Rmd`** — rise endpoint, restricted antigen-class
  pool (IPV excluded throughout), repaired screen with BH q, construct-validity check (Table R1/Figure R1),
  regression-to-the-mean diagnostic (Table R3), average-vs-rise concordance
  (Table R2), the S1–S4 specification ladder (Table C2), and antigen-class
  coefficient shares (Table C4). Carries a chunk that halts if an unpatched
  helper is on the path.
- **`S9_clinical_supplementary.Rmd`** — regenerates **S.9.A–D** as a Word
  document for direct upload alongside the archived supplement. Leads with a
  plain-language note on what changed and what to expect when diffing, and
  includes a diagnostic confirming the p-value repair. Switch
  `score_definition: "average"` to regenerate the panels against the rev1-style
  outcome instead, which is the closer like-for-like comparison with v24.

### Honest limitation of this revision

I cannot execute R in this environment — no R runtime and no network to install
one — so none of the rev2 code has been run. It is written against the actual
function signatures in your helper files and checked for brace/paren balance and
for the absence of both bug sites, but **the numbers do not exist yet and every
rev2 claim in this document is a description of what the code will compute, not
a result**. Knit both new Rmds before using anything from them.
