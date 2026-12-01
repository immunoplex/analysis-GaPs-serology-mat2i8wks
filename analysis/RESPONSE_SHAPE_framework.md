# Response shape: what C7 is actually asking, and how to answer it

Chapter 7 · Reviewer comment **C7** · bears on **A6**, **A7**, and the framing of
the whole normalisation strategy

---

## Part 1 — The two halves of C7, and why the second is the important one

The comment contains a compliment and a warning, and it is easy to read only the
compliment.

**The compliment.** *"What you are trying to do here… is to 'correct' for Ab
quantity to determine if quality per IgG quantity is altered by the intervention…
Anyway, I think this is your overarching strategy?"* — yes, and he is telling you
to stop defending it. Present the normalisation as a given and spend the space on
what the normalised results mean.

**The warning, which is a substantive statistical claim.** *"It may be possible
that some 'functional' responses are not completely linear with quantity though,
e.g. you may need a certain 'threshold' of antibodies to bind before something
like SBA or neutralization actually occurs."*

If that is true, **the normalisation does not do what the paper says it does**,
and the two halves of the comment are connected: you cannot present the
normalisation as a given while the linearity it rests on is untested. The way to
earn the right to treat it as a given is to show it holds — in one paragraph,
not a defence.

---

## Part 2 — What "correcting for quantity" assumes

Write function as a product of quantity and quality:

> function = quantity^β × quality

Take logs:

> log(function) = β · log(quantity) + log(quality)

Residualising log(function) — or log(feature) — on log(quantity) recovers
log(quality) **only if the fitted exponent is the true β**, and the residual is
interpretable as "per unit antibody" **only if β ≈ 1**. Three cases:

| Fitted exponent | Meaning | Consequence for the residual |
|---|---|---|
| β ≈ 1 | function proportional to antibody | residual ≈ log(function / quantity), a clean per-antibody measure |
| β > 1 | **supralinear / cooperative** — doubling antibody more than doubles function | a threshold emerges naturally; "per antibody" understates the effect of quantity at low levels |
| β < 1 | compressive / saturating | function plateaus; residual absorbs part of quantity |

**You already estimate β.** The v2 standardisation fits

```
log10(feature) ~ factor(visit) + log10(matched total IgG)
```

and its slope *is* the exponent. Reporting it — one number per feature, with the
homogeneity test already built — converts the normalisation from an assertion
into a demonstrated approximation. That is the cheapest possible answer to the
first half of C7.

---

## Part 3 — Why the threshold is not speculative here, and has a mechanism

Two things make the reviewer's threshold concrete rather than hypothetical.

**First, the data already show it.** SBA sits at its detection floor for 30% of
infants of Tdap-IPV-vaccinated mothers and 83% of infants of
tetanus-toxoid-vaccinated mothers. Something threshold-like is unquestionably
happening. What is *not* yet established is which of two quite different things
it is — see Part 4.

**Second, complement killing has a mechanistic reason to be supralimear.** C1q
binds IgG **hexamers**, not monomers: complement activation requires enough
antibody on the bacterial surface for IgG molecules to associate into a
hexameric platform. Below that surface density, C1q engagement is
disproportionately poor. That predicts β > 1 for SBA — a cooperative,
threshold-like dose-response — and it is the same hexamerisation argument A6
already invokes when explaining why galactosylation promotes C1q binding.

**And it predicts a contrast.** Toxin neutralisation is steric blockade by Fab:
approximately stoichiometric, no cooperativity required. So:

| Endpoint | Mechanism | Predicted shape |
|---|---|---|
| **SBA** | C1q needs IgG hexamers on the surface | **β > 1**, threshold-like, then saturating |
| **PTNA** | Fab blocks the toxin, roughly 1:1 | **β ≈ 1**, then saturating as toxin is exhausted |

That is a real hypothesis with a mechanistic basis and a falsifiable contrast,
rather than a curve-fitting exercise. It is also the kind of thing a reviewer who
raised C7 will be pleased to see tested.

---

## Part 4 — The question that decides the model: censoring or hurdle?

This is the crux, and the two possibilities have been conflated so far.

**Measurement floor (what Tobit assumes).** A graded bactericidal response exists
below a titre of 4 but the assay cannot read it. The latent relationship with
antibody is smooth and continuous; we simply observe it truncated. Under this
model the floor carries information — a subject at the floor has *some* value
below it — and the censored-normal likelihood is correct.

**Biological threshold (a hurdle).** Killing genuinely does not occur until
enough antibody is bound. Below the threshold the response is **truly zero**, not
unmeasured. The process has two parts: whether any killing occurs at all, and how
much given that it does. Tobit is the wrong model, because it assumes a latent
value exists where in fact there is none.

**These are distinguishable.** Under the Tobit model the probability of falling
at the floor is determined by the same linear predictor that governs the
magnitude — one set of coefficients does both jobs. Under a hurdle model they can
differ. So:

1. Fit both. Compare on AIC and, more informatively, compare the observed
   proportion at the floor against the Tobit-predicted proportion **within strata
   of antibody concentration**. If the Tobit under-predicts the floor at low
   antibody and over-predicts at high, the floor is not simple censoring.
2. Test whether the detectability coefficients differ from the magnitude
   coefficients. If a feature predicts *whether* killing occurs but not *how
   much*, or vice versa, one model cannot serve both.

**Why this matters beyond model fit.** A6 currently reports its FcγR findings
from censored regressions. If the floor is a hurdle, the right statement changes
shape: Fc-receptor engagement may govern *crossing the threshold* rather than
scaling the response above it — which is a more interesting claim, and closer to
what the reviewer is reaching for with "roles outside complement deposition".

---

## Part 5 — The sharp version of the quantity/quality question

Residualising is one way to separate quantity from quality, and it is the weakest
one because it presumes the functional form. In a dose-response framework the
distinction becomes geometric and much harder to argue with:

> **Quantity** moves a subject **along** a fixed dose-response curve.
> **Quality** **shifts the curve** — same antibody concentration, different
> function.

So the question "does maternal vaccination alter quality?" becomes: **does the
antibody-to-function curve differ between arms?** That is a testable
interaction, with three distinguishable answers:

| Finding | Interpretation |
|---|---|
| Curves coincide; arms differ only in where subjects sit on them | Pure quantity. Maternal vaccination raises antibody; function follows |
| Curves differ in **EC50 / threshold** | Quality: the same antibody achieves function at a lower concentration |
| Curves differ in **maximum (Emax)** | Quality: a different ceiling of achievable function |

This answers C7 in the reviewer's own terms, it does not depend on the residual
being interpretable, and it accommodates the threshold rather than being
defeated by it. **I would make this the primary framing of the revised Results H
and demote residualisation to a supporting analysis.**

---

## Part 6 — Candidate models, and what each is for

| # | Model | Tests | Use |
|---|---|---|---|
| 1 | Censored-normal, linear in log10 Ab | current specification | reference, continuity with the present draft |
| 2 | Censored-normal + spline in log10 Ab | curvature of any form | is linearity adequate? |
| 3 | **Hurdle**: logistic(detectable) + linear(magnitude \| detectable) | biological threshold | is the floor structural? |
| 4 | **Hill / 4-parameter logistic**: floor, Emax, EC50, slope | explicit threshold and saturation, with interpretable parameters | characterise the curve; test arm shifts in EC50 and Emax |
| 5 | **Ordinal proportional odds** on the titre ladder | assumption-light monotone dose-response | primary model for PTNA; robustness check for SBA |

### On the ordinal question you raised

**For PTNA, yes — and it is the more defensible primary model.** PTNA takes
**eight distinct values**. That is a serial-dilution titre ladder, which is
ordinal by construction; treating it as continuous asserts that the spacing
between adjacent titres is metrically equal, which for a two-fold dilution series
is an assumption, not a fact. A proportional-odds model respects the ladder,
needs no distributional assumption, handles the floor naturally as the lowest
category, and yields an odds ratio per unit log10 antibody that is directly
interpretable. The cost is the proportional-odds assumption itself, which is
testable.

**For SBA, no — as a primary model.** It has 91 distinct values, so the ladder is
interpolated and finer; binning it to ordinal categories would discard real
resolution. Use the hurdle or Hill model as primary and ordinal as a robustness
check. Where it *is* worth being ordinal for SBA is the tetanus-toxoid arm, where
83% sit at the floor and there are only 10–13 distinct values — there the
continuous model is a fiction and detectability is close to all the information
present.

### What I would not do

Do not simply dichotomise SBA everywhere. It throws away the graded information
in the Tdap-IPV arm, where 70% of subjects are above the floor and the
magnitude is informative. The hurdle model keeps both parts and reports each.

---

## Part 7 — The assessment, in order

**Step 1 — Report the exponent.** Per feature, the within-visit slope of
log10(feature) on log10(matched total IgG), with the homogeneity test. If it
clusters near 1, say so in one sentence and the normalisation is thereafter a
given, exactly as the reviewer asks. If it does not, the per-antibody language
needs qualifying — and it is far better to find that yourself.

**Step 2 — Characterise the curve.** For SBA and PTNA against antigen-specific
antibody, fit models 1, 2, 4 and 5. Read: is the spline term significant
(non-linearity), is the Hill slope above 1 (cooperativity), where does EC50 sit
relative to the observed antibody range?

**Step 3 — Censoring or hurdle.** Fit model 3, compare with model 1 on AIC and on
observed-versus-predicted floor proportions within antibody strata. Decide which
likelihood the paper uses, and say why.

**Step 4 — Test for a curve shift by arm.** Arm × antibody interaction in the
Hill and hurdle models. This is the answer to C7's substantive question and
should drive the Results H framing.

**Step 5 — Re-express the A6/A7 findings in whichever geometry survives.** If the
hurdle wins, the FcγR result becomes a statement about threshold-crossing. If the
Hill model wins with an arm shift in EC50, it becomes a statement about
efficiency per unit antibody — which is "quality" in the reviewer's sense, stated
without relying on a residual.

---

## Part 8 — What this does to the existing registers

| Register | Effect |
|---|---|
| **A6** | Framing changes; the numbers may change. The FcγR-beyond-subclass result was estimated under model 1. If model 3 or 4 fits better it must be re-estimated there, and the interpretation may sharpen from "contributes to SBA" to "contributes to crossing the SBA threshold" |
| **A7** | Panel Fc-engagement score unaffected in construction, but its outcome model should match whichever wins |
| **A4** | PTNA models should become ordinal. The IgG1 dominance is unlikely to move — it is large — but the coefficients will be odds ratios, not beta on a log scale |
| **A3** | Unaffected. It models antibody, not function |
| **A1** | Units interact: an ordinal model reports odds ratios, and a Hill model reports EC50 in concentration units. Neither is a fold-change, so the A1 convention needs one added sentence covering them |

**An honest caution.** This is a reframing that could change reported results, not
only presentation. If the hurdle or Hill model displaces the censored-normal, the
A6 numbers in the response letter change and the letter must be written after the
re-fit, not before. The alternative — presenting C7 as purely a framing comment
and answering it in text — is defensible if the exponent turns out to be near 1
and the spline term is null. **Step 1 and Step 2 tell you which situation you are
in, and they are cheap. Do those before committing to anything.**
