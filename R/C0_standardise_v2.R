## =============================================================================
## C0_standardise_v2.R — IgG standardisation, v2
## -----------------------------------------------------------------------------
## Refactor of the .fit_feature() machinery in C0_standardise.Rmd. Four changes,
## each motivated in STANDARDISATION_v2_strategy.md:
##
##  1. FAMILY SELECTION IS NOW PER ANTIGEN, NOT PER FEATURE.
##     If any feature of an antigen prefers a cgam monotone fit, every feature
##     of that antigen is fitted with cgam. The monotone smooth approximates a
##     straight line reliably when the underlying relationship is linear, so
##     promoting costs almost nothing, while mixing families within an antigen
##     puts the features on non-comparable scales — which invalidates exactly
##     the comparisons the downstream analyses make (subclass rankings within an
##     antigen; IgG1 against FcgR3b for the same antigen).
##
##  2. WEIGHTING REMAINS PER FEATURE.
##     Deliberately not consolidated. The weighting addresses influence and
##     heteroscedasticity in that feature's own scatter and does not change the
##     meaning of the fitted scale, so it need not agree across features.
##
##  3. THE ADJUSTMENT COEFFICIENT IS NOW ESTIMATED WITHIN VISIT.
##     A visit factor enters the model, so the slope (or monotone shape) is the
##     common WITHIN-visit relationship rather than a mixture of that and the
##     between-visit trajectory of the means. The visit terms are estimated but
##     NOT subtracted, so the level is retained and cross-visit comparison
##     survives.
##
##  4. TWO STANDARDISED QUANTITIES ARE EMITTED FROM ONE FIT.
##       adj_value    s = y - f_common(x)          level retained -> BETWEEN-visit
##       resid_within e = s - mean(s | visit)      centred        -> WITHIN-visit
##     plus resid_pooled, the legacy no-visit-term residual, for reproduction of
##     previously published numbers. A censoring flag is carried throughout.
##
## Requires: cgam, MASS. Optional: tidyr (only for the legacy long format).
## Nothing here writes to disk; the caller decides what to save.
## =============================================================================


## ---- 0. Small statistics shared with the original implementation ------------

#' R-squared computed from stored resid/fitted columns, as in the original.
.std_r2 <- function(d) {
  ss_res <- sum(d$resid^2, na.rm = TRUE)
  ss_tot <- sum((d$log_assay_value - mean(d$log_assay_value, na.rm = TRUE))^2,
                na.rm = TRUE)
  if (!is.finite(ss_tot) || ss_tot <= 0) return(NA_real_)
  1 - ss_res / ss_tot
}

.std_adj_r2 <- function(n, k, r2) {
  if (!is.finite(r2) || n <= k) return(NA_real_)
  1 - (1 - r2) * (n - 1) / (n - k)
}

#' R-squared over inliers only (discrete weight == 1), as in the original.
.std_r2_inlier <- function(d) {
  keep <- if ("wclas" %in% names(d)) d$wclas >= 1 else rep(TRUE, nrow(d))
  if (sum(keep, na.rm = TRUE) < 5) return(NA_real_)
  dd <- d[keep, , drop = FALSE]
  ss_res <- sum(dd$resid^2, na.rm = TRUE)
  ss_tot <- sum((dd$log_assay_value - mean(dd$log_assay_value, na.rm = TRUE))^2,
                na.rm = TRUE)
  if (!is.finite(ss_tot) || ss_tot <= 0) return(NA_real_)
  1 - ss_res / ss_tot
}


## ---- 1. Weight scaffolding --------------------------------------------------

#' Build the three weighting schemes for one feature's scatter.
#'
#' Unchanged in intent from the original:
#'   w_const  constant 1            — unweighted
#'   w_disc   discrete 0/1          — outlier exclusion by studentised residual
#'                                    and Cook's distance, with 0 replaced by
#'                                    0.001 so the fit remains estimable
#'   w_cont   continuous in (0, 1]  — inverse of the fitted absolute-residual
#'                                    trend, i.e. a variance-function weight,
#'                                    then Huber-attenuated
#'
#' Weights are computed from a pilot fit of the SAME family that will be used
#' for the final fit, so that a cgam-family feature is weighted by cgam
#' influence rather than by linear influence. In the original, linear weights
#' were computed from a linear pilot and gam weights from a gam pilot; that is
#' preserved, with the family now supplied rather than implied.
#' Maximum permitted ratio between the largest and smallest continuous weight.
#' Beyond this the fit is effectively carried by a subset of observations.
MAX_WEIGHT_RATIO <- 20

.std_weights <- function(d, family = c("linear", "cgam"), numknots = 2L) {
  family <- match.arg(family)
  d <- as.data.frame(d); rownames(d) <- NULL
  n <- nrow(d)
  out <- list(w_const = rep(1, n))

  pilot_resid <- NULL; pilot_fitted <- NULL; pilot_lm <- NULL
  if (family == "linear") {
    pilot_lm <- stats::lm(log_assay_value ~ log_total_IgG_MFI,
                          data = d, na.action = stats::na.omit)
    pilot_resid  <- stats::residuals(pilot_lm)
    pilot_fitted <- stats::fitted(pilot_lm)
  } else {
    fit <- tryCatch(cgam::cgam(
      log_assay_value ~ cgam::s.incr(log_total_IgG_MFI, numknots = numknots,
                                     knots = 0, var.knots = 0, space = "Q",
                                     db.exp = TRUE),
      data = d, cic = FALSE, nsim = 100),
      error = function(e) NULL, warning = function(w) NULL)
    if (is.null(fit)) {
      pilot_lm <- stats::lm(log_assay_value ~ log_total_IgG_MFI, data = d)
      pilot_resid  <- stats::residuals(pilot_lm)
      pilot_fitted <- stats::fitted(pilot_lm)
    } else {
      ## Same alignment guard as the main fit: if muhat does not match the rows
      ## we passed, fall back to the linear pilot rather than recycling.
      mu <- as.numeric(fit$muhat)
      yy <- tryCatch(as.numeric(fit$y), error = function(e) NULL)
      if (length(mu) != nrow(d) || is.null(yy) || length(yy) != length(mu)) {
        pl <- stats::lm(log_assay_value ~ log_total_IgG_MFI, data = d)
        pilot_resid  <- stats::residuals(pl)
        pilot_fitted <- stats::fitted(pl)
        pilot_lm <- pl
      } else {
        pilot_fitted <- mu
        pilot_resid  <- yy - mu
      }
    }
  }

  ## continuous: inverse fitted absolute-residual trend, Huber-attenuated.
  ##
  ## BOUNDED. The first version computed abs(1 / fitted(vf)) and then divided by
  ## max(w). fitted(vf) is a PREDICTED absolute residual, so where it approaches
  ## zero the reciprocal explodes; dividing by the maximum then pushed every
  ## other weight toward zero. The fit became determined by a handful of
  ## observations and described the rest badly -- 11 of 13 variance-gate
  ## failures were cgam with these weights, and their WEIGHTED variance ratios
  ## were worse still (up to 4.6), which is the signature of weight mass sitting
  ## on a narrow slice of the response.
  ##
  ## Three changes: floor the predicted residual before inverting, winsorise the
  ## resulting weights, and normalise to MEAN one rather than maximum one so the
  ## bulk of observations retain their influence.
  vf <- tryCatch(stats::lm(abs(pilot_resid) ~ pilot_fitted), error = function(e) NULL)
  if (is.null(vf)) {
    w_cont <- rep(1, n)
  } else {
    pred <- stats::fitted(vf)
    ## floor at a positive quantile of the observed |residual| so a near-zero
    ## prediction cannot dominate
    fl <- stats::quantile(abs(pilot_resid), 0.10, na.rm = TRUE)
    if (!is.finite(fl) || fl <= 0) fl <- stats::mad(pilot_resid, na.rm = TRUE)
    if (!is.finite(fl) || fl <= 0) fl <- 1e-6
    pred <- pmax(abs(pred), fl)
    w_cont <- 1 / pred
  }
  w_cont[!is.finite(w_cont) | w_cont <= 0] <- NA_real_
  w_cont <- w_cont * MASS::psi.huber(pilot_resid)
  w_cont[!is.finite(w_cont) | w_cont <= 0] <- NA_real_
  if (all(is.na(w_cont))) {
    w_cont <- rep(1, n)
  } else {
    ## winsorise to the central 90%, then cap the spread so no fit can be
    ## carried by a few points
    qs <- stats::quantile(w_cont, c(0.05, 0.95), na.rm = TRUE)
    w_cont <- pmin(pmax(w_cont, qs[1]), qs[2])
    w_cont[is.na(w_cont)] <- stats::median(w_cont, na.rm = TRUE)
    rng <- max(w_cont) / max(min(w_cont), 1e-12)
    if (is.finite(rng) && rng > MAX_WEIGHT_RATIO) {
      ## shrink toward 1 until the spread is acceptable
      g <- log(MAX_WEIGHT_RATIO) / log(rng)
      w_cont <- w_cont^g
    }
    w_cont <- w_cont / mean(w_cont, na.rm = TRUE)       # mean 1
  }
  out$w_cont <- w_cont

  ## discrete: 0/1 outlier flag, 0 softened to 0.001
  if (!is.null(pilot_lm)) {
    rstud <- tryCatch(stats::rstudent(pilot_lm), error = function(e) rep(0, n))
    cooks <- tryCatch(stats::cooks.distance(pilot_lm), error = function(e) rep(0, n))
    keep  <- as.numeric(abs(rstud) < 3 & abs(cooks) < 4 / n)
  } else {
    ## no lm available (cgam pilot): flag by robust residual scale instead
    s <- stats::mad(pilot_resid, na.rm = TRUE)
    keep <- as.numeric(abs(pilot_resid) < 3 * ifelse(s > 0, s, 1))
  }
  keep[!is.finite(keep)] <- 1
  out$w_disc <- ifelse(keep == 0, 0.001, 1)
  out
}


## ---- 2. One fit -------------------------------------------------------------

#' Fit one family x weighting, with an optional visit term.
#'
#' `visit_term = TRUE` adds factor(visit_name), which is what makes the slope or
#' monotone shape the COMMON WITHIN-VISIT relationship. For the linear family
#' this is a single extra term in the formula. For cgam, a parametric factor
#' alongside s.incr() is attempted first; if cgam refuses it, a short
#' backfitting loop is used instead (fit the smooth on visit-offset-removed y,
#' update the offsets as within-visit means of the resulting residual, repeat).
#' Backfitting converges in two or three passes here because the two blocks are
#' nearly orthogonal — the visit factor is a set of group means and the smooth
#' is monotone in a continuous covariate.
#'
#' `fit_rows` restricts ESTIMATION to a subset (used to exclude censored
#' observations) while predictions are returned for every row.
.std_fit_one <- function(d, family = c("linear", "cgam"), w,
                         visit_term = TRUE, numknots = 3L,
                         fit_rows = NULL) {
  family <- match.arg(family)
  if (is.null(fit_rows)) fit_rows <- rep(TRUE, nrow(d))
  if (sum(fit_rows) < 5L) return(NULL)
  d$.w <- as.numeric(w)
  dfit <- d[fit_rows, , drop = FALSE]
  has_visit <- visit_term && "visit_name" %in% names(d) &&
               length(unique(as.character(dfit$visit_name))) > 1L

  if (family == "linear") {
    f <- if (has_visit) log_assay_value ~ factor(visit_name) + log_total_IgG_MFI
         else           log_assay_value ~ log_total_IgG_MFI
    m <- tryCatch(stats::lm(f, data = dfit, weights = dfit$.w,
                            na.action = stats::na.omit), error = function(e) NULL)
    if (is.null(m)) return(NULL)
    cf <- stats::coef(m)
    slope <- unname(cf["log_total_IgG_MFI"])
    ## f_common(x): the total-IgG contribution only, excluding visit offsets.
    ## This is what gets subtracted to form the adjusted value, so the visit
    ## level is retained by construction.
    f_common <- slope * d$log_total_IgG_MFI
    smry <- summary(m)
    pbeta <- tryCatch(smry$coefficients["log_total_IgG_MFI", 4],
                      error = function(e) NA_real_)
    list(f_common = f_common, slope = slope, pbeta = pbeta,
         k = length(cf), model = m, converged = TRUE, backfit = FALSE,
         visit_offsets = if (has_visit) .std_visit_offsets(m, dfit) else NULL)

  } else {
    ## EVERY exit from this branch is now accounted for. The previous run had
    ## cgam fitting 0 of 74 features while fit_failures was EMPTY, which means
    ## this branch returned NULL by a route that neither logged nor errored --
    ## and static reading did not find it. So the whole body is wrapped: an
    ## error returns a failure record carrying its message, and a NULL or
    ## malformed return is converted into a failure record too. Nothing can
    ## leave here silently.
    .cgam_fail <- function(msg, n_fit = NA_integer_) list(
      f_common = NULL, failed = TRUE, cgam_messages = msg,
      n_fit = n_fit, n_distinct_x = NA_integer_, n_visits = NA_integer_)

    .out <- tryCatch(
      .std_fit_cgam(d, dfit, has_visit, numknots, fit_rows),
      error = function(e)
        .cgam_fail(paste("branch error:", conditionMessage(e))))
    if (is.null(.out))
      .out <- .cgam_fail("cgam branch returned NULL with no condition raised")
    if (is.null(.out$f_common) && !isTRUE(.out$failed))
      .out$failed <- TRUE
    return(.out)
  }
}

#' The cgam branch, factored out so it can be wrapped and so its exits are
#' explicit. Returns either a fit list or a failure record.
.std_fit_cgam <- function(d, dfit, has_visit, numknots, fit_rows) {
  {
    ## cgam: ALWAYS estimate the shape from visit-centred y.
    ##
    ## The previous version first tried `s.incr(x) + factor(visit_name)` and
    ## recovered the smooth by subtracting visit offsets read out of
    ## `m$zcoefs` -- cgam internals I inferred rather than verified. When that
    ## recovery is wrong, `smooth_fit` is not a function of x alone, the
    ## monotone interpolation onto all rows takes the first of several values
    ## per x, and f_common becomes jagged. Subtracting a jagged function ADDS
    ## variance, which is why cgam features failed the variance gate even
    ## UNWEIGHTED (PT_Bmem, selmodel 4, ratio 2.15) -- impossible for a genuine
    ## least-squares fit on the same rows.
    ##
    ## Removing the visit means from y BEFORE fitting the smooth achieves the
    ## same thing without touching any internals: the shape is then estimated
    ## from within-visit variation only, which is exactly the common
    ## within-visit shape we want, and f_common is a pure function of x by
    ## construction. Two or three backfitting passes refine the visit means,
    ## which depend weakly on the shape.
    ## RETRY LADDER. cgam failed outright for 23 features on the previous run,
    ## including PRN_IgG1/IgG3 and PT_IgG1/IgG3 -- features the downstream
    ## analyses depend on. A monotone smooth failing where a straight line fits
    ## is almost always the knot specification rather than the data: quantile
    ## knot placement produces duplicate knots when a feature has few distinct
    ## predictor values, and cgam then errors. So try progressively weaker knot
    ## specifications before conceding, and record which one succeeded.
    ##
    ## Rung 1: numknots as configured, quantile spacing, db.exp
    ## Rung 2: numknots - 1, quantile spacing
    ## Rung 3: cgam's own defaults -- no knot arguments at all
    ## The error message is CAPTURED, not discarded. The retry ladder rescued
    ## nothing (147 successes, all on rung 1), so the 25 failures are not knot
    ## placement -- and three successive hypotheses of mine about them have been
    ## wrong. They fall in a precise pattern: {IgG1, IgG2, IgG3, IgG4, ADCD} for
    ## DT, FHA, PRN, PT and TT, which is exactly the set measured at EVERY visit
    ## rather than at the infant visits only. Guessing further is less useful
    ## than reading what cgam actually says.
    .cgam_msg <- character()
    .cgam_try <- function(dat, yvar, rung) {
      arg <- switch(rung,
        sprintf(" ~ cgam::s.incr(log_total_IgG_MFI, numknots = %d, knots = 0, var.knots = 0, space = 'Q', db.exp = TRUE)", numknots),
        sprintf(" ~ cgam::s.incr(log_total_IgG_MFI, numknots = %d, knots = 0, var.knots = 0, space = 'Q')", max(2L, numknots - 1L)),
        " ~ cgam::s.incr(log_total_IgG_MFI)")
      ## A WARNING IS NOT A FAILURE. The previous version passed
      ## `warning = function(w) NULL` to tryCatch, whose warning handler ABORTS
      ## the call and returns the handler's value -- so any fit that merely
      ## warned was discarded as though it had errored. All 25 "cgam failures"
      ## were in fact the single recycling warning
      ##   "longer object length is not a multiple of shorter object length"
      ## fired at every rung, which is why the retry ladder rescued nothing and
      ## why the failing set was exactly the larger, all-visit features.
      ##
      ## withCallingHandlers records the warning and muffles it, letting the
      ## fitted model through. Only a genuine error yields NULL.
      ## CALL HYGIENE. Two candidate causes of the "non-conformable arrays"
      ## error were tried together, which was a mistake: the second masked the
      ## first.
      ##
      ##  * RETAINED -- reset row names. `dc` inherits non-sequential names from
      ##    the double subset (d -> dfit -> dc), and code that indexes by
      ##    position while assuming 1..n fails exactly this way.
      ##  * REVERTED -- passing the bare column name `weights = .w` produced
      ##    "object '.w' not found": cgam evaluates `weights` in the FORMULA's
      ##    environment, not inside `data`, so the expression `dat$.w` was
      ##    correct all along.
      ##
      ## This leaves the row-name fix tested on its own, which is the state that
      ## was never actually tried.
      dat <- as.data.frame(dat)
      rownames(dat) <- NULL
      .wv <- dat$.w
      tryCatch(
        withCallingHandlers(
          cgam::cgam(stats::as.formula(paste0(yvar, arg)),
                     data = dat, weights = .wv, cic = FALSE, nsim = 100),
          warning = function(w) {
            .cgam_msg <<- c(.cgam_msg,
              sprintf("rung %d (warning, fit retained): %s", rung,
                      conditionMessage(w)))
            invokeRestart("muffleWarning")
          }),
        error = function(e) {
          .cgam_msg <<- c(.cgam_msg,
            sprintf("rung %d (error): %s", rung, conditionMessage(e)))
          NULL
        })
    }
    .cgam_rung <- NA_integer_
    sm <- function(dat, yvar) {
      ## once a rung has worked for this feature, stay on it so the backfitting
      ## iterations are all fitting the same specification
      if (!is.na(.cgam_rung)) return(.cgam_try(dat, yvar, .cgam_rung))
      for (rg in 1:3) {
        f <- .cgam_try(dat, yvar, rg)
        if (!is.null(f)) { .cgam_rung <<- rg; return(f) }
      }
      NULL
    }

    ## Fit on a PRE-CLEANED frame so cgam cannot drop rows behind our back.
    ##
    ## ROOT CAUSE of the "25 cgam failures". cgam's muhat does NOT reliably
    ## align row-for-row with the data passed in -- it drops rows internally
    ## (these features have a duplicate predictor value: n_fit 1969 against
    ## n_distinct_x 1968). My loop then did
    ##     r <- dfit$log_assay_value - smooth_fit
    ## with smooth_fit shorter than dfit, which RECYCLED. That produced the
    ## "longer object length is not a multiple of shorter object length"
    ## warning -- from my code, not cgam's -- and garbage visit offsets, so the
    ## next iteration passed NAs to cgam and it errored with "the row number of
    ## delta must equal the length of y !".
    ##
    ## Two changes: restrict the fitting frame to rows complete on every model
    ## variable, and CHECK the returned length instead of assuming it. A length
    ## mismatch now fails the rung explicitly rather than silently recycling.
    vkey_all <- as.character(dfit$visit_name)
    ok_fit <- is.finite(dfit$log_assay_value) &
              is.finite(dfit$log_total_IgG_MFI) &
              is.finite(dfit$.w) & dfit$.w > 0 & !is.na(vkey_all)
    if (sum(ok_fit) < 10L)
      return(list(f_common = NULL, failed = TRUE,
                  cgam_messages = "fewer than 10 complete rows for the cgam fit",
                  n_fit = sum(ok_fit), n_distinct_x = NA_integer_,
                  n_visits = NA_integer_))
    dc <- dfit[ok_fit, , drop = FALSE]
    rownames(dc) <- NULL
    vkey <- as.character(dc$visit_name)

    off <- stats::setNames(rep(0, length(unique(vkey))), unique(vkey))
    smooth_fit <- NULL; mfit <- NULL
    for (it in seq_len(4L)) {
      dc$.y_adj <- dc$log_assay_value - off[vkey]
      if (any(!is.finite(dc$.y_adj))) {
        .cgam_msg <- c(.cgam_msg,
          sprintf("iteration %d: non-finite offsets, aborting backfit", it))
        break
      }
      mfit <- sm(dc, ".y_adj")
      if (is.null(mfit)) break
      mu <- as.numeric(mfit$muhat)
      if (length(mu) != nrow(dc)) {
        ## Do NOT recycle. Report and stop this rung.
        .cgam_msg <- c(.cgam_msg, sprintf(
          "muhat length %d != rows passed %d (cgam dropped rows); refusing to recycle",
          length(mu), nrow(dc)))
        mfit <- NULL; break
      }
      smooth_fit <- mu
      if (!has_visit) { off[] <- 0; break }
      r <- dc$log_assay_value - smooth_fit
      new_off <- tapply(r, vkey, mean, na.rm = TRUE)
      new_off[!is.finite(new_off)] <- 0
      if (max(abs(new_off[names(off)] - off), na.rm = TRUE) < 1e-6) {
        off <- new_off; break
      }
      off <- new_off
    }
    if (is.null(smooth_fit) || is.null(mfit))
      return(list(f_common = NULL, failed = TRUE,
                  cgam_messages = unique(.cgam_msg),
                  n_fit = nrow(dc),
                  n_distinct_x = length(unique(round(dc$log_total_IgG_MFI, 6))),
                  n_visits = length(unique(vkey))))
    f_common <- .std_interp_monotone(dc$log_total_IgG_MFI, smooth_fit,
                                     d$log_total_IgG_MFI)
    return(list(f_common = f_common, slope = NA_real_,
                pbeta = NA_real_, k = numknots + 1L, model = mfit,
                converged = TRUE, backfit = TRUE, visit_offsets = off,
                cgam_rung = .cgam_rung,
                cgam_warned = length(.cgam_msg) > 0L,
                cgam_messages = unique(.cgam_msg)))
  }
}

#' Visit offsets from a linear fit, as deviations from the reference level.
#'
#' Restored: a splice that rewrote the cgam branch cut from `vkey <- ...` down
#' to the interpolation helper, and this function sat between them. It is used
#' by the LINEAR branch, so removing it broke linear fits while the rewrite was
#' aimed at cgam.
.std_visit_offsets <- function(m, dfit) {
  cf <- stats::coef(m)
  ix <- grep("^factor\\(visit_name\\)", names(cf))
  if (!length(ix)) return(NULL)
  lv <- sort(unique(as.character(dfit$visit_name)))
  off <- stats::setNames(rep(0, length(lv)), lv)
  nm <- sub("^factor\\(visit_name\\)", "", names(cf)[ix])
  keep <- nm %in% lv
  off[nm[keep]] <- unname(cf[ix][keep])
  off
}

#' Monotone interpolation of a fitted smooth onto new x, so predictions exist
#' for rows excluded from estimation (censored observations).
.std_interp_monotone <- function(x_fit, y_fit, x_new) {
  o <- order(x_fit)
  xs <- x_fit[o]; ys <- y_fit[o]
  keep <- !duplicated(xs)
  stats::approx(xs[keep], ys[keep], xout = x_new, rule = 2)$y
}


## ---- 3. Model selection -----------------------------------------------------

#' The original decision tree, applied to a stats table of the six fits plus
#' paired-t comparisons of weighted absolute residuals. Returns the preferred
#' model number (1-6) or 7 for "no significant trend".
#'
#' Unchanged in logic. Model numbering is preserved:
#'   1 linear/const  2 linear/disc  3 linear/cont
#'   4 cgam/const    5 cgam/disc    6 cgam/cont    7 no trend
.std_select <- function(stats_tbl, paired) {
  ## Family-agnostic. The first version hard-coded `modeln %in% 1:3` for the
  ## no-trend test, which is correct only when both families are present. In
  ## pass 2 the family is RESTRICTED, so for a cgam-only antigen that vector was
  ## empty, `!length(p_trend)` was TRUE, and the selector returned 7 (no trend)
  ## for every feature of every cgam antigen -- silently turning the adjustment
  ## into a no-op for seven of the nine antigens. The tell was that no cgam
  ## antigen ever appeared in the variance diagnostic, because a mean-only
  ## adjustment gives a ratio of exactly 1.
  ##
  ## Now the candidate set is whatever is actually present, and the weighting
  ## choice is made within whichever families are there.
  have <- sort(unique(stats_tbl$modeln[stats_tbl$modeln %in% 1:6]))
  if (!length(have)) return(7L)
  has_lin  <- any(have %in% 1:3)
  has_cgam <- any(have %in% 4:6)

  ar <- function(m) {
    v <- stats_tbl$adj.r.squared[stats_tbl$modeln == m]
    if (!length(v) || !is.finite(v[1])) NA_real_ else v[1]
  }
  pb <- function(m) {
    v <- stats_tbl$pbeta[stats_tbl$modeln == m]
    if (!length(v) || !is.finite(v[1])) NA_real_ else v[1]
  }
  ok <- function(p) !is.na(p) && p < 0.05
  gt <- function(e) !is.na(e) && e > 0

  ## no-trend tests, over the models actually fitted
  p_trend <- stats_tbl$pbeta[stats_tbl$modeln %in% have]
  p_trend <- p_trend[is.finite(p_trend)]
  ar_all  <- stats_tbl$adj.r.squared[stats_tbl$modeln %in% have]
  ar_all  <- ar_all[is.finite(ar_all)]
  if (!length(ar_all) || max(ar_all) < 0.05) return(7L)
  ## cgam reports pvals.beta for the parametric block, which is not the
  ## smooth's significance, so the p-based no-trend screen is applied only
  ## when a linear fit is available to supply an interpretable slope p.
  if (has_lin) {
    if (!length(p_trend) || min(p_trend) > 0.05) return(7L)
    if (max(ar_all) < 0.15)
      return(if (!is.na(pb(1)) && pb(1) < 0.01) 1L else 7L)
  } else {
    ## cgam-only. cgam does not supply a slope p-value comparable to the linear
    ## one, so the screen rests on explained variance. The first version
    ## returned no-trend whenever max(adj.R2) < 0.15, which is STRICTER than the
    ## linear path (that accepts the 0.05-0.15 band when the slope p is below
    ## 0.01) and left 61.5% of standardised rows unadjusted. The band is now
    ## accepted when the unweighted member of the family is the best-fitting
    ## one, which is the closest available analogue of "a clear simple trend".
    if (max(ar_all) < 0.15) {
      best <- have[have %in% 4:6][which.max(vapply(have[have %in% 4:6], ar, numeric(1)))]
      if (!length(best) || is.na(best) || best != 4L) return(7L)
    }
  }

  ## ---- choose the family, where both are available ----------------------
  prefer_cgam <- has_cgam && (!has_lin ||
                              (ok(paired$p14) && gt(paired$e14)))

  if (prefer_cgam) {
    sel <- 4L
    if (ok(paired$p45) && ok(paired$p46) &&
        is.finite(ar(6)) && is.finite(ar(5)) && ar(6) > ar(5)) sel <- 6L
    else if (ok(paired$p45) && gt(paired$e45)) sel <- 5L
    else if (ok(paired$p46) && gt(paired$e46)) sel <- 6L
    if (!sel %in% have) sel <- have[have %in% 4:6][1]
    return(sel)
  }

  sel <- 1L
  if (ok(paired$p12) && ok(paired$p13) &&
      is.finite(ar(3)) && is.finite(ar(2)) && ar(3) > ar(2)) sel <- 3L
  else if (ok(paired$p12) && gt(paired$e12)) sel <- 2L
  else if (ok(paired$p13) && gt(paired$e13)) sel <- 3L
  if (!sel %in% have) sel <- have[have %in% 1:3][1]
  sel
}


#' Paired-t comparisons of weighted absolute residuals between model pairs.
.std_paired <- function(absresidw) {
  g <- function(a, b) {
    ca <- paste0("m", a); cb <- paste0("m", b)
    if (!all(c(ca, cb) %in% names(absresidw)))
      return(list(p = NA_real_, e = NA_real_))
    x <- absresidw[[ca]]; y <- absresidw[[cb]]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 5) return(list(p = NA_real_, e = NA_real_))
    tt <- tryCatch(stats::t.test(x[ok], y[ok], paired = TRUE,
                                 alternative = "greater"),
                   error = function(e) NULL)
    if (is.null(tt)) return(list(p = NA_real_, e = NA_real_))
    list(p = unname(tt$p.value), e = unname(tt$estimate))
  }
  a <- g(1, 2); b <- g(1, 3); c <- g(1, 4); d <- g(4, 5); e <- g(4, 6)
  list(p12 = a$p, e12 = a$e, p13 = b$p, e13 = b$e, p14 = c$p, e14 = c$e,
       p45 = d$p, e45 = d$e, p46 = e$p, e46 = e$e)
}


## ---- 4. Per-feature pass ----------------------------------------------------

#' Fit all six models for one feature and return the stats table, the preferred
#' model, and the per-observation quantities for every model.
#'
#' `censor_col`, if supplied and present, names a logical column marking
#' non-detects. Those rows are EXCLUDED FROM ESTIMATION and predicted
#' afterwards, so a substituted floor cannot bias the slope. The flag is carried
#' into the output.
std_fit_feature <- function(df, feat, visit_term = TRUE,
                            censor_col = "censored",
                            families = c("linear", "cgam")) {
  need <- c("subject_accession", "visit_name", "feature",
            "log_assay_value", "log_total_IgG_MFI")
  if (!all(need %in% names(df))) stop("df is missing required columns.", call. = FALSE)
  d <- df[df$feature == feat, , drop = FALSE]
  d <- d[is.finite(d$log_assay_value) & is.finite(d$log_total_IgG_MFI), , drop = FALSE]
  if (nrow(d) < 5L || length(unique(d$log_total_IgG_MFI)) < 3L)
    return(list(stats = data.frame(), obs = data.frame(), selmodel = NA_integer_))

  cens <- if (!is.null(censor_col) && censor_col %in% names(d))
    as.logical(d[[censor_col]]) else rep(FALSE, nrow(d))
  cens[is.na(cens)] <- FALSE
  fit_rows <- !cens
  if (sum(fit_rows) < 5L) fit_rows <- rep(TRUE, nrow(d))   # too few to be picky

  ## Weights are estimated only on rows that can actually inform the
  ## adjustment. The pilot fit has no visit term, so NA-visit rows would
  ## otherwise contribute to the weighting while being excluded from the
  ## adjustment itself -- estimation on unusable rows.
  w_rows <- fit_rows & !is.na(d$visit_name)
  if (sum(w_rows) < 5L) w_rows <- fit_rows
  wl <- list(linear = .std_weights(d[w_rows, , drop = FALSE], "linear"),
             cgam   = .std_weights(d[w_rows, , drop = FALSE], "cgam"))
  ## expand weights back to all rows (censored rows get weight 1; they are not
  ## used in estimation, so the value only affects the stored weight column)
  expand <- function(w) { out <- rep(1, nrow(d)); out[w_rows] <- w; out }

  spec <- list(
    list(n = 1L, fam = "linear", wname = "w_const"),
    list(n = 2L, fam = "linear", wname = "w_disc"),
    list(n = 3L, fam = "linear", wname = "w_cont"),
    list(n = 4L, fam = "cgam",   wname = "w_const"),
    list(n = 5L, fam = "cgam",   wname = "w_disc"),
    list(n = 6L, fam = "cgam",   wname = "w_cont"))
  spec <- spec[vapply(spec, function(s) s$fam %in% families, logical(1))]

  stats_rows <- list(); obs <- list(); absw <- list(); fit_fail <- list()
  for (s in spec) {
    w_all <- expand(wl[[s$fam]][[s$wname]])
    fit <- .std_fit_one(d, s$fam, w_all, visit_term = visit_term,
                        fit_rows = fit_rows)
    if (is.null(fit)) {
      ## Close the accounting. A NULL return with no failure record is what
      ## produced "cgam fitted 0 of 74 features, fit_failures empty" -- a
      ## contradiction that cost a run to even locate. Every NULL is now logged
      ## with the family and weighting that produced it.
      fit_fail[[length(fit_fail) + 1]] <- data.frame(
        feature = feat, modeln = s$n, family = s$fam, weighting = s$wname,
        n_fit = sum(fit_rows), n_distinct_x = NA_integer_, n_visits = NA_integer_,
        message = ".std_fit_one returned NULL (no condition raised)",
        stringsAsFactors = FALSE)
      next
    }
    if (isTRUE(fit$failed)) {
      ## record WHY, so the next run reports the cause instead of a silent gap
      fit_fail[[length(fit_fail) + 1]] <- data.frame(
        feature = feat, modeln = s$n, family = s$fam, weighting = s$wname,
        n_fit = fit$n_fit, n_distinct_x = fit$n_distinct_x,
        n_visits = fit$n_visits,
        message = paste(utils::head(fit$cgam_messages, 3), collapse = " | "),
        stringsAsFactors = FALSE)
      next
    }
    adj   <- d$log_assay_value - fit$f_common             # s: level retained
    ## A row with no visit cannot take part in a between-visit comparison, so it
    ## must not carry adj_value either. Previously such rows received an
    ## adj_value but no resid_within -- an asymmetry that would let a delta
    ## calculation silently include rows with no timepoint.
    adj[is.na(d$visit_name)] <- NA_real_
    vm    <- tapply(adj, as.character(d$visit_name), mean, na.rm = TRUE)
    resw  <- adj - unname(vm[as.character(d$visit_name)]) # e: within-visit
    ## legacy-equivalent residual: model with no visit term
    fit_p <- .std_fit_one(d, s$fam, w_all, visit_term = FALSE, fit_rows = fit_rows)
    resid_pooled <- if (is.null(fit_p)) NA_real_ else
      d$log_assay_value - fit_p$f_common

    tmp <- d; tmp$resid <- resw; tmp$wclas <- w_all
    r2 <- .std_r2(tmp)
    stats_rows[[length(stats_rows) + 1]] <- data.frame(
      feature = feat, modeln = s$n, family = s$fam, weighting = s$wname,
      nobs = sum(fit_rows), n_censored = sum(cens),
      slope_value = fit$slope, pbeta = fit$pbeta,
      ncoefficients = fit$k, r.squared = r2,
      adj.r.squared = .std_adj_r2(sum(fit_rows), fit$k, r2),
      r2inlier = .std_r2_inlier(tmp),
      backfit = isTRUE(fit$backfit),
      cgam_rung = if (is.null(fit$cgam_rung)) NA_integer_ else fit$cgam_rung,
      cgam_warned = isTRUE(fit$cgam_warned),
      cgam_message = if (length(fit$cgam_messages))
        paste(utils::head(fit$cgam_messages, 2), collapse = " | ") else NA_character_,
      stringsAsFactors = FALSE)
    obs[[as.character(s$n)]] <- data.frame(
      subject_accession = d$subject_accession, visit_name = d$visit_name,
      feature = feat, modeln = s$n,
      adj_value = adj, resid_within = resw, resid_pooled = resid_pooled,
      weight = w_all, residw = resw * w_all, absresidw = abs(resw * w_all),
      censored = cens, stringsAsFactors = FALSE)
    absw[[paste0("m", s$n)]] <- abs(resw * w_all)
  }
  ## ---- model 7: MEAN-ONLY reference ---------------------------------------
  ## BUGFIX. When the selector reports no significant trend (selmodel 7), the
  ## correct adjustment is NO adjustment: if matched total IgG does not predict
  ## the feature, the per-antibody value IS the raw value and nothing should be
  ## removed. The first version instead fell back to model 4 (cgam unweighted),
  ## applying a monotone smooth to data with no real relationship. The smooth
  ## then chases noise, f_common acquires variance, and
  ##     resid_within = y - f_common - mean(. | visit)
  ## ends up with MORE variance than y -- observed ratios up to 20.7, in 26 of
  ## 29 failing cells, all of them selmodel 7. The original implementation had
  ## exactly this mean-only reference as model 0; restricting the family in
  ## pass 2 dropped it.
  ##
  ## With f_common = 0: adj_value = y, and resid_within = y centred within
  ## visit, so var(resid_within | visit) == var(y | visit) exactly.
  {
    adj  <- d$log_assay_value
    vm   <- tapply(adj, as.character(d$visit_name), mean, na.rm = TRUE)
    resw <- adj - unname(vm[as.character(d$visit_name)])
    obs[["7"]] <- data.frame(
      subject_accession = d$subject_accession, visit_name = d$visit_name,
      feature = feat, modeln = 7L,
      adj_value = adj, resid_within = resw, resid_pooled = resw,
      weight = 1, residw = resw, absresidw = abs(resw),
      censored = cens, stringsAsFactors = FALSE)
    stats_rows[[length(stats_rows) + 1]] <- data.frame(
      feature = feat, modeln = 7L, family = "mean-only", weighting = "w_const",
      nobs = sum(fit_rows), n_censored = sum(cens),
      slope_value = 0, pbeta = NA_real_, ncoefficients = 1L,
      r.squared = 0, adj.r.squared = 0, r2inlier = 0, backfit = FALSE,
      cgam_rung = NA_integer_, cgam_warned = FALSE,
      cgam_message = NA_character_,
      stringsAsFactors = FALSE)
  }

  if (!length(stats_rows))
    return(list(stats = data.frame(), obs = data.frame(), selmodel = NA_integer_))

  ## Align columns before binding. Adding `cgam_rung` to the per-model rows but
  ## not to the mean-only row produced
  ##   "numbers of columns of arguments do not match"
  ## deep inside lapply, with no indication of which column was missing. Filling
  ## by union means a column added to one row type in future degrades to NA
  ## rather than halting the build.
  .bind_rows_align <- function(lst) {
    lst <- lst[!vapply(lst, is.null, logical(1))]
    if (!length(lst)) return(data.frame())
    cols <- unique(unlist(lapply(lst, names)))
    lst <- lapply(lst, function(d) {
      miss <- setdiff(cols, names(d))
      for (m in miss) d[[m]] <- NA
      d[, cols, drop = FALSE]
    })
    do.call(rbind, lst)
  }
  st <- .bind_rows_align(stats_rows)
  ## Which candidates actually fitted. A family that FAILED to fit must be
  ## distinguishable from a family that fitted and lost: with m4 absent,
  ## .std_paired()'s g(1,4) returns NA, ok(paired$p14) is FALSE, and the
  ## selector lands in 1:3 -- so a cgam failure was being recorded as
  ## "prefer_linear". That mislabelling then left ~5 features per antigen with
  ## no adjustment at all in pass 2.
  fitted_models <- sort(unique(st$modeln[st$modeln %in% 1:6]))
  failed_models <- setdiff(if (length(families) == 2L) 1:6 else
                           if (identical(families, "cgam")) 4:6 else 1:3,
                           fitted_models)
  ## model 7 is a reference, not a candidate: exclude it from the selector's
  ## scans (which look at modeln 1:3 and 1:6) so it cannot influence the choice.
  sel <- .std_select(st[st$modeln != 7L, , drop = FALSE],
                     .std_paired(as.data.frame(absw)))
  st$selmodel <- sel
  cgam_ok <- any(fitted_models %in% 4:6)
  lin_ok  <- any(fitted_models %in% 1:3)
  list(stats = st, obs = obs, selmodel = sel,
       fit_failures = if (length(fit_fail)) .bind_rows_align(fit_fail) else data.frame(),
       fitted_models = fitted_models, failed_models = failed_models,
       cgam_ok = cgam_ok, linear_ok = lin_ok,
       ## `preferred_family` is NA when there is no trend. When cgam could not
       ## be fitted at all, the linear choice is not a preference and is
       ## reported as such so the antigen vote is not distorted.
       preferred_family = if (is.na(sel) || sel == 7L) NA_character_
                          else if (sel <= 3L) (if (cgam_ok) "linear" else "linear_only_option")
                          else "cgam")
}


## ---- 5. Antigen-level family promotion --------------------------------------

#' Decide one family per antigen from the per-feature preferences.
#'
#' Rule: an antigen is fitted with cgam if ANY of its features prefers cgam.
#'
#' Rationale. The monotone smooth reproduces a straight line closely when the
#' underlying relationship is linear, so promoting a linear-preferring feature
#' to cgam costs little in fit. Mixing families within an antigen, by contrast,
#' puts its features on different functional scales, and the downstream analyses
#' compare features WITHIN an antigen — subclass rankings for one antigen, and
#' IgG1 against Fc-receptor binding for one antigen. A ranking across features
#' whose residuals come from different functional forms is confounded by form.
#' Consistency within antigen is therefore worth more than per-feature optimality.
#'
#' Features with no significant trend (selmodel 7) do not vote, and are fitted
#' with the antigen's family so their output is still on the common scale.
std_family_by_antigen <- function(pref_tbl) {
  stopifnot(all(c("feature", "preferred_family") %in% names(pref_tbl)))
  pref_tbl$antigen <- sub("_.*$", "", as.character(pref_tbl$feature))
  out <- do.call(rbind, lapply(split(pref_tbl, pref_tbl$antigen), function(d) {
    ## A feature whose cgam fit failed has no opinion about family; counting it
    ## as a linear preference understated how many antigens should be cgam.
    votes <- d$preferred_family[!is.na(d$preferred_family) &
                                d$preferred_family != "linear_only_option"]
    fam <- if (any(votes == "cgam")) "cgam" else if (length(votes)) "linear" else "linear"
    data.frame(antigen = d$antigen[1], family = fam,
               n_features = nrow(d),
               n_voting = length(votes),
               n_prefer_cgam = sum(votes == "cgam"),
               n_prefer_linear = sum(votes == "linear"),
               n_cgam_failed = sum(!is.na(d$preferred_family) &
                                   d$preferred_family == "linear_only_option"),
               n_no_trend = sum(is.na(d$preferred_family)),
               promoted = fam == "cgam" && any(votes == "linear"),
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}


## ---- 6. Orchestrator --------------------------------------------------------

#' Two-pass standardisation.
#'
#' Pass 1 fits every feature with both families and records which it prefers.
#' Pass 2 refits each feature with its ANTIGEN's family, choosing the weighting
#' within that family by the same selection rule, and emits the output.
#'
#' @param df Long data with subject_accession, visit_name, feature,
#'   log_assay_value, log_total_IgG_MFI, and optionally a censoring flag.
#' @param features Features to standardise. Default: all in df.
#' @param visit_term Include factor(visit_name) so the adjustment coefficient is
#'   the common within-visit one. Set FALSE only to reproduce legacy output.
#' @param censor_col Logical column naming non-detects; excluded from estimation.
#' @return list(obs, stats, family_map, pass1)
std_standardise <- function(df, features = NULL, visit_term = TRUE,
                            censor_col = "censored", verbose = TRUE) {
  if (is.null(features)) features <- sort(unique(as.character(df$feature)))

  ## ---- pass 1: family preference per feature ----
  if (verbose) message("[std] pass 1: family preference over ", length(features), " features")
  p1 <- lapply(features, function(f) {
    r <- std_fit_feature(df, f, visit_term = visit_term, censor_col = censor_col)
    data.frame(feature = f, selmodel = r$selmodel,
               preferred_family = if (is.null(r$preferred_family)) NA_character_
                                  else r$preferred_family,
               stringsAsFactors = FALSE)
  })
  pass1 <- do.call(rbind, p1)
  fam_map <- std_family_by_antigen(pass1)
  if (verbose) {
    message("[std] antigen families: ",
            paste(sprintf("%s=%s%s", fam_map$antigen, fam_map$family,
                          ifelse(fam_map$promoted, "*", "")), collapse = " "))
    message("[std] * = promoted to cgam because at least one feature preferred it")
  }

  ## ---- pass 2: refit within the antigen's family ----
  if (verbose) message("[std] pass 2: refitting within antigen family")
  obs_all <- list(); st_all <- list(); fail_all <- list()
  for (f in features) {
    ag <- sub("_.*$", "", f)
    fam <- fam_map$family[fam_map$antigen == ag]
    if (!length(fam)) fam <- "linear"
    ## Fit BOTH families. The trend question -- is there any relationship with
    ## matched total IgG? -- is a question about the data and must be answered
    ## the same way for every feature. Restricting the family before selection
    ## made it family-dependent: the linear path screened on an interpretable
    ## slope p, the cgam path on adj-R2, and the two are not the same bar. The
    ## result was 55-80% of cgam-antigen rows unadjusted against 0-14% for the
    ## linear antigens. Family choice is applied AFTER the trend decision.
    r <- std_fit_feature(df, f, visit_term = visit_term, censor_col = censor_col)
    if (!nrow(r$stats)) next
    sel <- r$selmodel
    ## within a restricted family the selector may return 7 (no trend); keep the
    ## unweighted member of that family so the output scale stays consistent.
    ## No trend -> the mean-only reference (model 7), whatever the family.
    ## Trend -> use the ASSIGNED family: take the weighting the selector
    ## preferred if it lies in that family, otherwise that family's
    ## best-fitting member by adjusted R-squared. Trend and family are now
    ## separate decisions, which is what removes the family-dependent screen.
    fam_models <- if (fam == "cgam") 4:6 else 1:3
    fam_mismatch <- FALSE
    if (is.na(sel) || sel == 7L) {
      use <- 7L
    } else if (sel %in% fam_models) {
      use <- sel
    } else {
      cand <- intersect(fam_models, r$stats$modeln)
      if (!length(cand)) {
        ## The antigen's family could not be fitted for THIS feature. An
        ## adjustment on the other functional form is better than none, so fall
        ## back to it and record the mismatch rather than silently emitting an
        ## unadjusted value -- which is what produced a 60.6% unadjusted share.
        alt <- intersect(if (fam == "cgam") 1:3 else 4:6, r$stats$modeln)
        if (length(alt)) {
          ars2 <- vapply(alt, function(m) {
            v <- r$stats$adj.r.squared[r$stats$modeln == m]
            if (!length(v) || !is.finite(v[1])) -Inf else v[1]
          }, numeric(1))
          use <- if (all(!is.finite(ars2))) alt[1] else alt[which.max(ars2)]
          fam_mismatch <- TRUE
        } else {
          use <- 7L
        }
      } else {
        ars <- vapply(cand, function(m) {
          v <- r$stats$adj.r.squared[r$stats$modeln == m]
          if (!length(v) || !is.finite(v[1])) -Inf else v[1]
        }, numeric(1))
        use <- if (all(!is.finite(ars))) cand[1] else cand[which.max(ars)]
      }
    }
    o <- r$obs[[as.character(use)]]
    if (is.null(o)) next

    ## Safety net. The variance property var(resid_within | visit) <=
    ## var(raw | visit) must hold for any genuine least-squares fit on these
    ## rows. Verify it rather than assume it: three successive bugs produced
    ## f_common values that violated it, and each was only caught downstream by
    ## the dataset gate. Fall back through the assigned family's unweighted
    ## member, then the linear unweighted fit, then mean-only, and RECORD which.
    .ratio_ok <- function(obs) {
      if (is.null(obs)) return(FALSE)
      x <- merge(obs[, c("subject_accession", "visit_name", "resid_within")],
                 df[df$feature == f, c("subject_accession", "visit_name",
                                       "log_assay_value")],
                 by = c("subject_accession", "visit_name"))
      x <- x[is.finite(x$resid_within) & is.finite(x$log_assay_value), ]
      if (!nrow(x)) return(FALSE)
      for (v in unique(as.character(x$visit_name))) {
        w <- x[as.character(x$visit_name) == v, ]
        if (nrow(w) < 20L) next
        vr <- stats::var(w$log_assay_value); vs <- stats::var(w$resid_within)
        if (is.finite(vr) && vr > 0 && vs / vr > 1.05) return(FALSE)
      }
      TRUE
    }
    ## Fallback chain, explicit and ordered. The previous version built the
    ## chain from `unique(c(...))` and 7 of 23 cgam-failure features still ended
    ## at mean-only, because the chain did not reliably reach LINEAR UNWEIGHTED
    ## (model 1) -- the simplest fit there is, and one that essentially cannot
    ## violate the variance property. An imperfectly comparable linear
    ## adjustment is much closer to right than no adjustment at all, so model 1
    ## is always tried before conceding.
    fb <- NA_character_
    if (!.ratio_ok(o)) {
      chain <- if (fam == "cgam") c(4L, 6L, 5L, 1L, 3L, 2L) else c(1L, 3L, 2L, 4L)
      chain <- c(setdiff(chain, use), 7L)
      for (alt in chain) {
        oa <- r$obs[[as.character(alt)]]
        if (is.null(oa)) next
        if (alt == 7L || .ratio_ok(oa)) {
          o <- oa
          fb <- sprintf("model %d -> %d (variance guard%s)", use, alt,
                        if (alt == 7L) ", no fitted model passed" else "")
          use <- alt; break
        }
      }
      if (is.na(fb)) {
        o <- r$obs[["7"]]
        fb <- sprintf("model %d -> 7 (variance guard, no alternative available)", use)
        use <- 7L
      }
    }
    o$antigen <- ag
    ## `family` records the antigen's assigned FUNCTIONAL FAMILY and must stay
    ## constant within an antigen -- the "one family per antigen" gate depends
    ## on it. Whether a particular feature received an adjustment is a separate
    ## fact, carried in `adjusted`. Writing "mean-only" into `family` made IPV3
    ## look like it had two families.
    ## `family` stays the antigen's assignment; `family_used` records what was
    ## actually fitted for this feature, which can differ when the assigned
    ## family would not fit.
    o$family <- fam
    o$family_used <- if (use == 7L) "mean-only" else
                     if (use <= 3L) "linear" else "cgam"
    o$family_mismatch <- fam_mismatch
    o$cgam_failed <- !isTRUE(r$cgam_ok)
    o$adjusted <- use != 7L
    o$fallback <- fb
    o$selmodel <- sel; o$model_used <- use
    o$family_promoted <- isTRUE(fam_map$promoted[fam_map$antigen == ag])
    obs_all[[length(obs_all) + 1]] <- o
    s <- r$stats; s$antigen <- ag; s$family_assigned <- fam; s$model_used <- use
    st_all[[length(st_all) + 1]] <- s
    if (is.data.frame(r$fit_failures) && nrow(r$fit_failures))
      fail_all[[length(fail_all) + 1]] <- r$fit_failures
  }
  .bind2 <- function(lst) {
    lst <- lst[!vapply(lst, is.null, logical(1))]
    if (!length(lst)) return(data.frame())
    cols <- unique(unlist(lapply(lst, names)))
    do.call(rbind, lapply(lst, function(d) {
      for (m in setdiff(cols, names(d))) d[[m]] <- NA
      d[, cols, drop = FALSE]
    }))
  }
  list(obs = .bind2(obs_all),
       stats = .bind2(st_all),
       fit_failures = .bind2(fail_all),
       family_map = fam_map, pass1 = pass1)
}


## ---- 7. Slope-homogeneity test ---------------------------------------------

#' Does one adjustment coefficient serve every visit?
#'
#' The common-slope specification assumes it does. This tests
#' y ~ visit + x against y ~ visit * x per feature. A significant interaction
#' means no single coefficient is valid across visits, in which case the
#' adjusted value is not comparable between visits and the reference-standardised
#' alternative is needed (see the strategy document). Reported, not acted on.
std_homogeneity <- function(df, features = NULL, censor_col = "censored") {
  if (is.null(features)) features <- sort(unique(as.character(df$feature)))
  out <- lapply(features, function(f) {
    d <- df[df$feature == f, , drop = FALSE]
    d <- d[is.finite(d$log_assay_value) & is.finite(d$log_total_IgG_MFI), , drop = FALSE]
    if (!is.null(censor_col) && censor_col %in% names(d)) {
      cc <- as.logical(d[[censor_col]]); cc[is.na(cc)] <- FALSE
      d <- d[!cc, , drop = FALSE]
    }
    if (nrow(d) < 20L || length(unique(as.character(d$visit_name))) < 2L) return(NULL)
    m0 <- tryCatch(stats::lm(log_assay_value ~ factor(visit_name) + log_total_IgG_MFI,
                             data = d), error = function(e) NULL)
    m1 <- tryCatch(stats::lm(log_assay_value ~ factor(visit_name) * log_total_IgG_MFI,
                             data = d), error = function(e) NULL)
    if (is.null(m0) || is.null(m1)) return(NULL)
    an <- tryCatch(stats::anova(m0, m1), error = function(e) NULL)
    data.frame(feature = f, n = nrow(d),
               n_visits = length(unique(as.character(d$visit_name))),
               common_slope = unname(stats::coef(m0)["log_total_IgG_MFI"]),
               p_interaction = if (is.null(an)) NA_real_ else an$`Pr(>F)`[2],
               dR2 = summary(m1)$r.squared - summary(m0)$r.squared,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out[!vapply(out, is.null, logical(1))])
  if (is.null(out)) return(data.frame())
  out$q_interaction <- stats::p.adjust(out$p_interaction, method = "BH")
  out$verdict <- ifelse(is.na(out$q_interaction), "not testable",
                 ifelse(out$q_interaction < 0.05,
                        "slopes differ by visit - common adjustment NOT valid",
                        "common slope adequate"))
  out[order(out$p_interaction), ]
}


## ---- 8. Output schema -------------------------------------------------------
##
## std_standardise()$obs, one row per subject x visit x feature:
##
##   adj_value        s = y - f_common(x). The visit level is RETAINED, so this
##                    is comparable BETWEEN visits. Use for response / delta
##                    calculations: s(t2) - s(t1) is the rise in the feature
##                    beyond the rise attributable to total IgG.
##   resid_within     e = s centred within visit. Mean 0 in every visit, and
##                    var(e|visit) <= var(y|visit). Use for WITHIN-visit
##                    cross-sectional analyses.
##   resid_pooled     legacy quantity: residual from the same family and
##                    weighting with NO visit term. Provided only to reproduce
##                    previously published numbers.
##   weight, residw, absresidw   as before, now computed on resid_within.
##   censored         TRUE where the observation is a non-detect. These rows
##                    were excluded from estimation and their values are
##                    predictions; downstream analyses must treat them as
##                    censored, not observed.
##   family           antigen-level family actually used.
##   family_promoted  TRUE if the antigen was promoted to cgam because another
##                    of its features preferred it.
##   selmodel         model preferred by the selector within the assigned
##                    family; NA or 7 means no significant trend.
##   model_used       the model whose output is in this row.
##
## Downstream rule of thumb:
##   between-visit / response  -> adj_value
##   within-visit / concurrent -> resid_within
##   reproducing v24           -> resid_pooled
## =============================================================================
