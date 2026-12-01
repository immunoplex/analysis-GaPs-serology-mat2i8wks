## =============================================================================
## C0_build_analysis_dataset.R
## -----------------------------------------------------------------------------
## Builds ONE canonical analysis dataset at the C0 stage, carrying raw and
## standardised values side by side, and provides the accessors downstream
## analyses should use instead of touching residual files.
##
## WHY THIS EXISTS
##
## Every defect found while revising A3, A4, A6 and A7 was a join or a
## configuration problem repeated at each point of use:
##
##   * visit labels un-recoded in the residual files  -> silent all-NA columns,
##     hit independently by A4 and A6
##   * standardized_set() called with three positional arguments, leaving the
##     include-lists NULL and emptying the merge -> hit by C1_response_bubbles
##     (and NOT by C1_arm_contrast, which passes them, so the two files behaved
##     differently for no visible reason)
##   * non-detect substitution with no censoring flag -> the floor propagated
##     into residuals and into every model that used them
##   * pooled-visit adjustment used inside within-visit analyses -> wrong
##     coefficient, feature-specific magnitude
##   * per-feature functional form (selmodel) varying within an antigen ->
##     features compared on non-comparable scales
##
## None of these is hard to fix once. All of them were hard to fix because they
## had to be fixed at every consumer, and a consumer that got it wrong produced
## empty or subtly wrong output rather than an error.
##
## The remedy is to do the joining, recoding, censoring and standardising ONCE,
## validate it ONCE, and give downstream code a single dataset plus two
## accessors. Then a new analysis carries no data-assembly logic at all.
##
## DESIGN RULES
##
##  1. Long format, one row per subject x visit x feature. Wide matrices are
##     derived on demand by ad_wide(), never stored.
##  2. Raw and standardised values are COLUMNS, not separate datasets and not a
##     `standstat` factor that doubles the row count. A row is one measurement;
##     the different scales of that measurement sit beside each other.
##  3. Visit labels are canonical on entry and never recoded again.
##  4. The censoring flag is mandatory. A dataset without it does not build.
##  5. Validation gates run at build time and FAIL the build. An invalid dataset
##     must not exist, because the failure mode that caused all of this was
##     invalid data existing quietly.
##  6. A manifest records provenance: source files with sizes and mtimes, the
##     parameters used, row counts, and every validation result.
##
## Requires: C0_standardise_v2.R, config/endpoints.R, C1 serology helpers.
## =============================================================================


## ---- 0b. Failed-build stash -------------------------------------------------
.ad_env <- new.env(parent = emptyenv())

#' Retrieve the object from the most recent failed strict build, for diagnosis.
#' Never save this object: it failed a gate.
ad_last_failed <- function() {
  if (!exists(".ad_last_failed", envir = .ad_env))
    { message("no failed build recorded in this session"); return(invisible(NULL)) }
  get(".ad_last_failed", envir = .ad_env)
}

#' Per-feature, per-visit variance ratio, for diagnosing the variance gate.
#' Returns every cell above the tolerance, worst first.
ad_diagnose_variance <- function(ad, tol = 1.05, min_n = 20L) {
  if (!all(c("resid_within", "log_assay_value") %in% names(ad)))
    return(data.frame())
  rows <- list()
  for (f in unique(as.character(ad$feature))) {
    sdf <- ad[as.character(ad$feature) == f, , drop = FALSE]
    for (v in unique(as.character(sdf$visit_name))) {
      w <- sdf[as.character(sdf$visit_name) == v, , drop = FALSE]
      w <- w[is.finite(w$resid_within) & is.finite(w$log_assay_value), , drop = FALSE]
      if (nrow(w) < min_n) next
      vr <- stats::var(w$log_assay_value); vs <- stats::var(w$resid_within)
      if (!is.finite(vr) || vr <= 0) next
      ## For a WEIGHTED fit the least-squares inequality var(resid) <= var(y)
      ## holds in the weighted norm, not the unweighted one, so a modest
      ## unweighted excess is expected for models 2, 3, 5 and 6. Report the
      ## weighted ratio alongside; that is the one that must not exceed 1.
      wr <- NA_real_
      if ("weight" %in% names(w) && any(is.finite(w$weight)) &&
          stats::sd(w$weight, na.rm = TRUE) > 0) {
        ww <- w$weight; ww[!is.finite(ww) | ww <= 0] <- NA_real_
        ok2 <- is.finite(ww)
        if (sum(ok2) >= min_n) {
          mu_y <- stats::weighted.mean(w$log_assay_value[ok2], ww[ok2])
          mu_r <- stats::weighted.mean(w$resid_within[ok2], ww[ok2])
          vyw <- sum(ww[ok2] * (w$log_assay_value[ok2] - mu_y)^2) / sum(ww[ok2])
          vrw <- sum(ww[ok2] * (w$resid_within[ok2] - mu_r)^2) / sum(ww[ok2])
          if (is.finite(vyw) && vyw > 0) wr <- vrw / vyw
        }
      }
      rows[[length(rows) + 1]] <- data.frame(
        feature = f, visit_name = v, n = nrow(w),
        var_raw = round(vr, 5), var_resid_within = round(vs, 5),
        ratio = round(vs / vr, 3),
        ratio_weighted = round(wr, 3),
        weighted_fit = !is.na(wr),
        family = if ("family" %in% names(w)) as.character(w$family)[1] else NA_character_,
        selmodel = if ("selmodel" %in% names(w)) w$selmodel[1] else NA,
        stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(data.frame())
  out <- do.call(rbind, rows)
  out <- out[out$ratio > tol, , drop = FALSE]
  out[order(-out$ratio), , drop = FALSE]
}


## ---- 1. Censoring -----------------------------------------------------------

#' Censoring, preferring the authoritative flag over inference.
#'
#' The normalisation stage already computes an out-of-range flag, `oor_flag`,
#' with levels "ok", "below_clamped", "above_clamped" and "no_transfer"
#' (see scratch/diagnose_censoring.R). That is the authoritative record of which
#' observations were clamped to the infant standard's calibration limits, and it
#' distinguishes LEFT from RIGHT censoring and both from a failed transfer —
#' none of which can be recovered by inspecting the values afterwards.
#'
#' So: if `oor_flag` is present it is used. The spike-and-gap inference below is
#' a FALLBACK for data where the flag was not propagated.
#'
#' THIS IS THE FIX FOR THE NON-DETECT QUESTION. The information exists; it just
#' does not currently travel from the normalisation output (`mat_baa_norm`) into
#' `d_set.RData`. Propagating it is a data-plumbing change, not an analytical
#' decision, and it removes the need to guess a substitution rule.
ad_censor_from_flag <- function(df, flag_col = "oor_flag") {
  if (!flag_col %in% names(df)) return(NULL)
  f <- as.character(df[[flag_col]])
  df$censored_below <- !is.na(f) & f == "below_clamped"
  df$censored_above <- !is.na(f) & f == "above_clamped"
  df$no_transfer    <- !is.na(f) & f == "no_transfer"
  ## `censored` retains its single-flag meaning (left-censored) for the models
  ## that only handle left censoring; the other two are carried separately so
  ## nothing is silently lumped in with them.
  df$censored <- df$censored_below
  df$lod_log <- NA_real_
  for (ft in unique(as.character(df$feature))) {
    ix <- which(as.character(df$feature) == ft & df$censored_below)
    if (!length(ix)) next
    v <- df$log_assay_value[ix]
    if (any(is.finite(v))) df$lod_log[as.character(df$feature) == ft] <-
      max(v[is.finite(v)])
  }
  attr(df, "censoring_source") <- "oor_flag"
  df
}

#' Detect the per-feature lower detection limit and flag non-detects.
#'
#' A substituted non-detect appears as a spike of identical values at the
#' feature's minimum, with a gap before the next distinct value. This flags
#' rows at the minimum when that pattern is present, and records the evidence so
#' the decision is auditable rather than assumed.
#'
#' `min_spike_frac` is the share at the minimum above which the minimum is
#' treated as a detection limit rather than a real measurement. `min_gap_ratio`
#' requires the gap above the minimum to exceed that multiple of the median gap
#' between the next distinct values — the signature that separates a substituted
#' constant from a genuinely low measurement.
ad_flag_censored <- function(df, value_col = "log_assay_value",
                             min_spike_frac = 0.05, min_gap_ratio = 1.5) {
  stopifnot(all(c("feature", value_col) %in% names(df)))
  df$censored <- FALSE
  df$lod_log  <- NA_real_
  ev <- list()
  for (f in unique(as.character(df$feature))) {
    ix <- which(as.character(df$feature) == f)
    v <- df[[value_col]][ix]
    ok <- is.finite(v)
    if (sum(ok) < 20L) next
    vv <- v[ok]
    m <- min(vv)
    at_min <- abs(vv - m) < 1e-9
    frac <- mean(at_min)
    u <- sort(unique(round(vv, 6)))
    gap_above <- if (length(u) >= 2L) u[2] - u[1] else NA_real_
    med_gap <- if (length(u) >= 4L) stats::median(diff(u[-1])) else NA_real_
    gap_ratio <- if (is.finite(gap_above) && is.finite(med_gap) && med_gap > 0)
      gap_above / med_gap else NA_real_
    is_lod <- frac >= min_spike_frac &&
              (is.na(gap_ratio) || gap_ratio >= min_gap_ratio)
    if (isTRUE(is_lod)) {
      df$censored[ix][ok][at_min] <- TRUE
      df$lod_log[ix] <- m
    }
    ev[[length(ev) + 1]] <- data.frame(
      feature = f, n = sum(ok), min_value = round(m, 4),
      frac_at_min = round(frac, 4), n_distinct = length(u),
      gap_above_min = round(gap_above, 4), median_gap = round(med_gap, 4),
      gap_ratio = round(gap_ratio, 2), treated_as_lod = isTRUE(is_lod),
      stringsAsFactors = FALSE)
  }
  attr(df, "censoring_evidence") <-
    if (length(ev)) do.call(rbind, ev)[order(-do.call(rbind, ev)$frac_at_min), ]
    else data.frame()
  df
}


## ---- 2. Matched total IgG ---------------------------------------------------

#' Attach each row's matched antigen-specific total IgG.
ad_attach_total_igg <- function(df, total_analyte = "IgG") {
  df$antigen <- sub("_.*$", "", as.character(df$feature))
  df$analyte <- sub("^[^_]*_", "", as.character(df$feature))
  tot <- df[df$analyte == total_analyte,
            c("subject_accession", "visit_name", "antigen", "log_assay_value")]
  names(tot)[4] <- "log_total_IgG_MFI"
  tot <- tot[!duplicated(tot[, c("subject_accession", "visit_name", "antigen")]), ]
  merge(df, tot, by = c("subject_accession", "visit_name", "antigen"),
        all.x = TRUE, sort = FALSE)
}


## ---- 3. Build ---------------------------------------------------------------

#' Build the canonical analysis dataset.
#'
#' @param data_raw Long serology data from load_serology_data(), visit labels
#'   already canonical.
#' @param features Features to standardise. Default: all with a matched total.
#' @param visit_term Pass TRUE (default) so the adjustment coefficient is the
#'   common within-visit one and both adj_value and resid_within are emitted.
#' @param strict If TRUE (default) a failed validation gate stops the build.
#' @return data.frame with a "manifest" attribute.
ad_build <- function(data_raw, features = NULL, visit_term = TRUE,
                     strict = TRUE, verbose = TRUE,
                     drop_na_visit = TRUE) {
  t0 <- Sys.time()
  need <- c("subject_accession", "visit_name", "feature", "log_assay_value",
            "arm_name")
  miss <- setdiff(need, names(data_raw))
  if (length(miss)) stop("data_raw missing: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  if (!exists("std_standardise", mode = "function"))
    stop("source R/C0_standardise_v2.R first.", call. = FALSE)

  d <- as.data.frame(data_raw)
  if (verbose) message("[ad] input: ", nrow(d), " rows, ",
                       dplyr::n_distinct(d$feature), " features")

  ## ---- unlabelled visit ---------------------------------------------------
  ## These rows are a real timepoint -- maternal serum roughly 15 months after
  ## delivery -- whose code is absent from VISIT_RECODE. Because VISIT_RECODE is
  ## a named lookup, an unmapped code returns NA rather than passing through, so
  ## the whole visit arrived unlabelled. It is outside the analysis window for
  ## every register (A3 uses the pre-vaccination and delivery draws; A4, A6 and
  ## A7 use the 8-week infant draw), so it is dropped here.
  ##
  ## Dropped LOUDLY, with the count in the manifest, because the underlying
  ## cause is upstream: the code should be added to VISIT_RECODE so the visit is
  ## labelled and excluded deliberately rather than lost to a failed lookup. If
  ## the source is re-exported without that change, the next unmapped code will
  ## disappear the same way and nothing will say so.
  n_na_visit <- sum(is.na(d$visit_name))
  if (drop_na_visit && n_na_visit > 0L) {
    d <- d[!is.na(d$visit_name), , drop = FALSE]
    if (verbose)
      message("[ad] dropped ", n_na_visit,
              " row(s) with no visit label (unmapped maternal 15-month draw); ",
              nrow(d), " rows remain")
  }

  ## --- censoring, before anything else uses the values -------------------
  ## Prefer the authoritative oor_flag; fall back to inference and say so.
  d2 <- ad_censor_from_flag(d)
  if (!is.null(d2)) {
    d <- d2
    cens_ev <- data.frame()
    cens_src <- "oor_flag"
    if (verbose) message("[ad] censoring from oor_flag: ",
                         sum(d$censored_below), " below, ",
                         sum(d$censored_above), " above, ",
                         sum(d$no_transfer), " no-transfer")
  } else {
    d <- ad_flag_censored(d)
    cens_ev <- attr(d, "censoring_evidence")
    d$censored_below <- d$censored
    d$censored_above <- FALSE
    d$no_transfer <- FALSE
    cens_src <- "inferred (spike-and-gap)"
    if (verbose) {
      message("[ad] oor_flag NOT present -- censoring INFERRED from the value ",
              "distribution. Propagating oor_flag from the normalisation stage ",
              "would remove this inference.")
      message("[ad] censoring: ", sum(cens_ev$treated_as_lod, na.rm = TRUE),
              " feature(s) with a detection limit; ", sum(d$censored),
              " observations flagged")
    }
  }

  ## --- matched total IgG --------------------------------------------------
  ## note: censored_above and no_transfer ride along on d and survive the
  ## merges below, so downstream code can distinguish them from left-censoring
  d <- ad_attach_total_igg(d)

  ## --- standardise --------------------------------------------------------
  if (is.null(features))
    features <- sort(unique(as.character(
      d$feature[is.finite(d$log_total_IgG_MFI) & d$analyte != "IgG"])))
  if (verbose) message("[ad] standardising ", length(features), " features")
  std <- std_standardise(
    d[, c("subject_accession", "visit_name", "feature", "log_assay_value",
          "log_total_IgG_MFI", "censored")],
    features = features, visit_term = visit_term,
    censor_col = "censored", verbose = verbose)

  ## --- join the standardised columns onto the raw rows -------------------
  keep <- c("subject_accession", "visit_name", "feature",
            "adj_value", "resid_within", "resid_pooled", "weight",
            "family", "family_used", "family_mismatch", "cgam_failed",
            "family_promoted", "adjusted", "fallback",
            "selmodel", "model_used")
  keep <- intersect(keep, names(std$obs))
  out <- merge(d, if (nrow(std$obs)) std$obs[, keep, drop = FALSE] else
                    d[0, c("subject_accession", "visit_name", "feature"),
                      drop = FALSE],
               by = c("subject_accession", "visit_name", "feature"),
               all.x = TRUE, sort = FALSE)

  ## --- per-feature diagnostics carried alongside -------------------------
  if (exists("std_homogeneity", mode = "function")) {
    hom <- try(std_homogeneity(
      d[, c("subject_accession", "visit_name", "feature", "log_assay_value",
            "log_total_IgG_MFI", "censored")],
      features = features, censor_col = "censored"), silent = TRUE)
    if (!inherits(hom, "try-error") && nrow(hom))
      out <- merge(out, hom[, c("feature", "p_interaction", "q_interaction")],
                   by = "feature", all.x = TRUE, sort = FALSE)
  }

  manifest <- list(
    built_at = Sys.time(),
    elapsed_secs = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
    n_rows = nrow(out), n_subjects = dplyr::n_distinct(out$subject_accession),
    n_features = dplyr::n_distinct(out$feature),
    visits = sort(unique(as.character(out$visit_name))),
    features_standardised = length(features),
    visit_term = visit_term,
    n_rows_dropped_na_visit = n_na_visit,
    drop_na_visit = drop_na_visit,
    censoring_source = cens_src,
    censoring_evidence = cens_ev,
    n_censored_below = sum(d$censored_below, na.rm = TRUE),
    n_censored_above = sum(d$censored_above, na.rm = TRUE),
    n_no_transfer = sum(d$no_transfer, na.rm = TRUE),
    family_map = std$family_map,
    pass1 = std$pass1,
    std_stats = std$stats,
    fit_failures = std$fit_failures,
    session = utils::sessionInfo()$R.version$version.string)
  attr(out, "manifest") <- manifest

  ## --- validation gates ---------------------------------------------------
  val <- ad_validate(out, verbose = verbose)
  attr(out, "manifest")$validation <- val
  if (strict && any(!val$pass)) {
    ## The first version stopped with only the gate NAMES in the message, so the
    ## table that explains WHY was unreachable -- the object had not been
    ## returned. Print the table, stash the object so it can be inspected, then
    ## stop.
    assign(".ad_last_failed", out, envir = .ad_env)
    message("\n[ad] VALIDATION TABLE:")
    print(val)
    if (any(!val$pass & val$check == "var(resid_within|visit) <= var(raw|visit)")) {
      vd <- try(ad_diagnose_variance(out), silent = TRUE)
      if (!inherits(vd, "try-error") && nrow(vd)) {
        message("\n[ad] features whose within-visit residual variance exceeds raw:")
        print(utils::head(vd, 20))
      }
    }
    stop("analysis dataset FAILED validation on: ",
         paste(val$check[!val$pass], collapse = "; "),
         "\nThe table above says why. Retrieve the object with ad_last_failed() ",
         "to inspect it; do not save it.", call. = FALSE)
  }
  out
}


## ---- 4. Validation ----------------------------------------------------------

#' Build-time gates. An invalid dataset must not exist, because quiet invalid
#' data is the failure mode this whole design is answering.
ad_validate <- function(ad, verbose = TRUE) {
  chk <- function(name, pass, detail = "") data.frame(
    check = name, pass = isTRUE(pass), detail = detail, stringsAsFactors = FALSE)
  res <- list()

  ## visit labels canonical.
  ## NOTE: VISIT_ORDER is a DISPLAY subset, not the full label set -- it omits
  ## MatMidPreg and MatBirth+9, which are legitimate VISIT_RECODE targets. The
  ## first version of this gate compared against VISIT_ORDER alone and flagged
  ## them as stray. The canonical set is the union of the display order and
  ## every recode target.
  vs <- unique(as.character(ad$visit_name))
  canon <- unique(c(if (exists("VISIT_ORDER")) VISIT_ORDER else character(),
                    if (exists("VISIT_RECODE")) unname(VISIT_RECODE) else character()))
  if (!length(canon)) canon <- vs
  n_na <- sum(is.na(ad$visit_name))
  stray <- setdiff(vs[!is.na(vs)], canon)
  res[[1]] <- chk("visit labels canonical", length(stray) == 0,
                  if (length(stray)) paste("stray:", paste(stray, collapse = "/")) else "")
  ## Missing visit labels are a different problem from wrong ones, and lumping
  ## them together reported "stray: NA", which named the symptom but not the
  ## cause. A row with no visit cannot be placed in time and cannot be
  ## standardised within visit, so it is unusable rather than mislabelled.
  res[[9]] <- chk("no missing visit labels", n_na == 0,
                  if (n_na) sprintf("%d row(s) with NA visit_name -- these cannot be placed in time; drop them upstream or establish their visit", n_na) else "")

  ## no pre-recode labels survive
  pre <- if (exists("VISIT_RECODE")) intersect(vs, names(VISIT_RECODE)) else character()
  res[[2]] <- chk("no pre-recode visit labels", length(pre) == 0,
                  if (length(pre)) paste(pre, collapse = "/") else "")

  ## censoring flag present and complete
  res[[3]] <- chk("censored flag present, no NA",
                  "censored" %in% names(ad) && !any(is.na(ad$censored)))

  ## right-censoring and failed transfers must be represented separately, not
  ## folded into the left-censoring flag
  res[[8]] <- chk("censoring sub-flags present",
                  all(c("censored_below", "censored_above", "no_transfer")
                      %in% names(ad)))

  ## standardised columns actually populated.
  ## NOTE: the denominator is the STANDARDISABLE subset, not all rows. Total-IgG
  ## rows are the denominators of the adjustment and are never standardised, and
  ## whole-cell readouts (SBA, PTNA, WT IgG) have no matched antigen-specific
  ## total. The first version divided by all rows and failed on a dataset that
  ## was behaving correctly.
  if ("resid_within" %in% names(ad)) {
    able <- rep(TRUE, nrow(ad))
    if ("analyte" %in% names(ad)) able <- able & ad$analyte != "IgG"
    if ("log_total_IgG_MFI" %in% names(ad))
      able <- able & is.finite(ad$log_total_IgG_MFI)
    n_able <- sum(able)
    frac <- if (n_able > 0) mean(is.finite(ad$resid_within[able])) else NA_real_
    res[[4]] <- chk("resid_within populated (>50% of STANDARDISABLE rows)",
                    is.finite(frac) && frac > 0.5,
                    sprintf("%.1f%% of %d standardisable rows (%.1f%% of all %d)",
                            100 * frac, n_able,
                            100 * mean(is.finite(ad$resid_within)), nrow(ad)))
  } else res[[4]] <- chk("resid_within present", FALSE)

  ## the anomaly that started this: within-visit residual variance must not
  ## exceed raw variance on the same rows
  ## Judge weighted fits on the weighted ratio and unweighted fits on the
  ## unweighted one, since that is the norm in which each is minimised.
  vdiag <- ad_diagnose_variance(ad)
  if (nrow(vdiag)) {
    eff <- ifelse(!is.na(vdiag$ratio_weighted), vdiag$ratio_weighted, vdiag$ratio)
    vdiag <- vdiag[eff > 1.05, , drop = FALSE]
  }
  bad <- if (nrow(vdiag))
    sprintf("%s@%s=%.2f", vdiag$feature, vdiag$visit_name,
            ifelse(!is.na(vdiag$ratio_weighted), vdiag$ratio_weighted,
                   vdiag$ratio)) else character()
  res[[5]] <- chk("var(resid_within|visit) <= var(raw|visit)", length(bad) == 0,
                  if (length(bad))
                    sprintf("%d cell(s); worst: %s", length(bad),
                            paste(utils::head(bad, 6), collapse = " ")) else "")

  ## family recorded for every standardised row
  if ("family" %in% names(ad)) {
    n_std <- sum(is.finite(ad$resid_within))
    n_fam <- sum(is.finite(ad$resid_within) & !is.na(ad$family))
    res[[6]] <- chk("family recorded for standardised rows", n_fam == n_std,
                    sprintf("%d of %d", n_fam, n_std))
  } else res[[6]] <- chk("family column present", FALSE)

  ## one family per antigen
  if (all(c("antigen", "family") %in% names(ad))) {
    t <- unique(ad[!is.na(ad$family), c("antigen", "family")])
    dup <- names(which(table(t$antigen) > 1))
    res[[7]] <- chk("one family per antigen", length(dup) == 0,
                    if (length(dup)) paste(dup, collapse = "/") else "")
  } else res[[7]] <- chk("antigen/family present", FALSE)

  ## A high unadjusted fraction is the signature of a selector that is
  ## defaulting to no-trend. With the family-restricted pass this was 100% for
  ## every cgam antigen and went unnoticed because a mean-only adjustment
  ## trivially satisfies the variance gate.
  if ("adjusted" %in% names(ad)) {
    able <- is.finite(ad$resid_within)
    fr <- if (any(able)) mean(!ad$adjusted[able], na.rm = TRUE) else NA_real_
    res[[10]] <- chk("unadjusted (no-trend) share below 50%",
                     is.finite(fr) && fr < 0.5,
                     sprintf("%.1f%% of standardised rows received NO total-IgG adjustment", 100 * fr))
  }

  res <- res[!vapply(res, is.null, logical(1))]
  out <- do.call(rbind, res)
  if (verbose) {
    for (i in seq_len(nrow(out)))
      message(sprintf("[ad] %s %s%s", if (out$pass[i]) "PASS" else "FAIL",
                      out$check[i],
                      if (nzchar(out$detail[i])) paste0(" -- ", out$detail[i]) else ""))
  }
  out
}


#' Why is resid_within not populated for a standardisable row?
#'
#' Answers the "46% of standardisable rows" question concretely rather than
#' leaving it to inference. Reports, per feature, how many rows were
#' standardisable and how many received a value, with the most likely reason.
ad_diagnose_coverage <- function(ad, min_rows = 5L) {
  able <- rep(TRUE, nrow(ad))
  if ("analyte" %in% names(ad)) able <- able & ad$analyte != "IgG"
  if ("log_total_IgG_MFI" %in% names(ad))
    able <- able & is.finite(ad$log_total_IgG_MFI)
  d <- ad[able, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  rows <- lapply(split(d, as.character(d$feature)), function(w) {
    n_able <- nrow(w)
    n_got  <- sum(is.finite(w$resid_within))
    n_uniq_x <- length(unique(round(w$log_total_IgG_MFI, 6)))
    n_uncens <- if ("censored" %in% names(w)) sum(!w$censored, na.rm = TRUE) else n_able
    reason <- if (n_got == n_able) "complete"
      else if (n_able < min_rows) "too few rows to fit"
      else if (n_uniq_x < 3L) "fewer than 3 distinct total-IgG values"
      else if (n_uncens < min_rows) "too few uncensored rows to fit"
      else if (n_got == 0L) "fit returned nothing -- inspect manifest$std_stats"
      else "partial -- some visits or rows missing a matched total"
    data.frame(feature = w$feature[1], n_standardisable = n_able,
               n_with_value = n_got,
               pct = round(100 * n_got / n_able, 1),
               n_distinct_total_igg = n_uniq_x, n_uncensored = n_uncens,
               reason = reason, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out[order(out$pct, -out$n_standardisable), , drop = FALSE]
}


#' What ARE the rows with no visit label?
#'
#' A row that cannot be placed in time cannot enter either the between-visit or
#' the within-visit analysis, so these should not exist. This names them before
#' any decision is taken about them: which features, which antigens, whether
#' they carry values at all, and whether they come from identifiable subjects.
#'
#' The likely candidates, which the breakdown distinguishes:
#'   * a whole assay or plate whose visit was never populated -> one feature
#'     block, all subjects
#'   * a visit label that failed to map -> all features, a subset of subjects
#'   * control or standard wells carried through as if they were samples ->
#'     subject identifiers outside the study series
ad_diagnose_na_visit <- function(ad) {
  ## Works on either the source long frame or the built dataset: the built-only
  ## columns are optional. Called from the driver on the SOURCE data, because
  ## the question is where these rows originate rather than what the build did
  ## with them.
  ad <- as.data.frame(ad)
  need <- c("visit_name", "feature", "subject_accession")
  miss <- setdiff(need, names(ad))
  if (length(miss))
    stop("ad_diagnose_na_visit needs: ", paste(miss, collapse = ", "), call. = FALSE)
  na_rows <- ad[is.na(ad$visit_name) |
                (is.character(ad$visit_name) & !nzchar(trimws(ad$visit_name))), ,
                drop = FALSE]
  if (!nrow(na_rows))
    return(list(n = 0L, by_feature = data.frame(), by_antigen = data.frame(),
                by_subject = data.frame(), shape = "none"))
  by_feature <- as.data.frame(table(feature = as.character(na_rows$feature)),
                              stringsAsFactors = FALSE)
  by_feature <- by_feature[order(-by_feature$Freq), , drop = FALSE]
  by_antigen <- if ("antigen" %in% names(na_rows))
    as.data.frame(table(antigen = as.character(na_rows$antigen)),
                  stringsAsFactors = FALSE) else data.frame()
  by_subject <- as.data.frame(
    table(subject_accession = as.character(na_rows$subject_accession)),
    stringsAsFactors = FALSE)
  n_feat_total <- dplyr::n_distinct(ad$feature)
  n_feat_na    <- nrow(by_feature)
  n_subj_total <- dplyr::n_distinct(ad$subject_accession)
  n_subj_na    <- nrow(by_subject)
  shape <- if (n_feat_na <= 0.2 * n_feat_total)
      "confined to a few features -- suspect one assay or plate"
    else if (n_subj_na <= 0.2 * n_subj_total)
      "confined to a few subjects -- suspect an unmapped visit label or non-study wells"
    else "spread across features AND subjects -- suspect a join or a missing visit column"
  list(n = nrow(na_rows),
       n_features_affected = n_feat_na, n_features_total = n_feat_total,
       n_subjects_affected = n_subj_na, n_subjects_total = n_subj_total,
       n_with_finite_value = if ("log_assay_value" %in% names(na_rows))
         sum(is.finite(na_rows$log_assay_value)) else NA_integer_,
       n_with_finite_total_igg = if ("log_total_IgG_MFI" %in% names(na_rows))
         sum(is.finite(na_rows$log_total_IgG_MFI)) else NA_integer_,
       by_feature = by_feature, by_antigen = by_antigen,
       by_subject = by_subject[order(-by_subject$Freq), , drop = FALSE],
       shape = shape)
}


## ---- 5. Save and load ------------------------------------------------------

#' Save with the manifest intact.
ad_save <- function(ad, path) {
  analysis_dataset <- ad
  save(analysis_dataset, file = path, compress = "xz")
  invisible(path)
}

#' Load the canonical dataset. This is the ONLY data-loading call a downstream
#' analysis should need: no residual files, no standardized_set(), no visit
#' recoding, no include-lists.
load_analysis_dataset <- function(path = NULL) {
  if (is.null(path)) {
    if (!exists("shared_utils", mode = "function"))
      stop("supply path, or source R/shared_utils.R", call. = FALSE)
    path <- shared_utils("data/analysis_serology_v2.RData")
  }
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  if (!exists("analysis_dataset", envir = e))
    stop("no analysis_dataset in ", path, call. = FALSE)
  get("analysis_dataset", envir = e)
}

#' Print the manifest: provenance, validation, family assignment, censoring.
ad_manifest <- function(ad) {
  m <- attr(ad, "manifest")
  if (is.null(m)) { message("no manifest"); return(invisible(NULL)) }
  cat("Analysis dataset built:", format(m$built_at), "\n")
  cat(sprintf("  %d rows | %d subjects | %d features | visits: %s\n",
              m$n_rows, m$n_subjects, m$n_features, paste(m$visits, collapse = "/")))
  cat(sprintf("  standardised features: %d | visit_term: %s\n",
              m$features_standardised, m$visit_term))
  if (!is.null(m$validation)) {
    cat("  validation:\n")
    for (i in seq_len(nrow(m$validation)))
      cat(sprintf("    %s %s%s\n", if (m$validation$pass[i]) "PASS" else "FAIL",
                  m$validation$check[i],
                  if (nzchar(m$validation$detail[i]))
                    paste0(" -- ", m$validation$detail[i]) else ""))
  }
  invisible(m)
}


## ---- 6. The one accessor downstream code needs ------------------------------

#' Wide matrix on demand.
#'
#' @param ad Canonical dataset.
#' @param value Which scale:
#'   "raw"     log_assay_value        — untransformed
#'   "adj"     adj_value              — BETWEEN-visit / response use
#'   "within"  resid_within           — WITHIN-visit / cross-sectional use
#'   "pooled"  resid_pooled           — reproducing v24 only
#' @param visit One or more visits. NULL for all (feature names gain "@visit").
#' @param features Features to include. NULL for all present.
#' @param arms Restrict to maternal arms.
#' @param drop_censored If TRUE, censored observations become NA rather than
#'   carrying their substituted or predicted value. Default TRUE, because a
#'   censored value used as a predictor is manufactured data.
#' @param id_cols Identifier columns to carry through.
ad_wide <- function(ad, value = c("raw", "adj", "within", "pooled"),
                    visit = NULL, features = NULL, arms = NULL,
                    drop_censored = TRUE,
                    id_cols = c("subject_accession", "arm_name", "infant_arm")) {
  value <- match.arg(value)
  col <- switch(value, raw = "log_assay_value", adj = "adj_value",
                within = "resid_within", pooled = "resid_pooled")
  if (!col %in% names(ad)) stop("column not in dataset: ", col, call. = FALSE)
  d <- as.data.frame(ad)
  if (!is.null(visit))    d <- d[as.character(d$visit_name) %in% visit, , drop = FALSE]
  if (!is.null(features)) d <- d[as.character(d$feature) %in% features, , drop = FALSE]
  if (!is.null(arms))     d <- d[as.character(d$arm_name) %in% arms, , drop = FALSE]
  if (drop_censored) {
    ## Blank every value that is not a real in-range measurement: left-clamped,
    ## right-clamped, and failed transfer. A clamped value is the calibration
    ## limit, not the analyte level, and using it as a predictor is manufactured
    ## data in exactly the way that motivated this dataset.
    for (fl in c("censored", "censored_above", "no_transfer"))
      if (fl %in% names(d)) d[[col]][!is.na(d[[fl]]) & d[[fl]]] <- NA_real_
  }
  multi <- is.null(visit) || length(unique(as.character(d$visit_name))) > 1L
  d$feat_key <- if (multi) paste0(d$feature, "@", d$visit_name) else as.character(d$feature)
  ids <- intersect(id_cols, names(d))

  ## De-duplicate on the FULL pivot key.
  ##
  ## The previous version de-duplicated on ids[1] plus .name -- the first id
  ## column only -- while pivoting on all of `ids`. Whenever a subject carried
  ## more than one distinct arm_name/infant_arm combination, the dedup key was
  ## narrower than the pivot key, duplicates survived, and pivot_wider returned
  ## LIST-COLUMNS rather than erroring. The failure then surfaced far away, as
  ##     complete.cases(): invalid 'type' (list)
  ## inside a consumer's model-fitting code, with nothing to connect it back to
  ## the pivot.
  key <- c(ids, "feat_key")
  n_before <- nrow(d)
  d <- d[!duplicated(d[, key, drop = FALSE]), , drop = FALSE]
  n_dropped <- n_before - nrow(d)

  ## Belt and braces: values_fn collapses any duplicate that still gets through
  ## to a single value instead of a list, so a list-column cannot be produced
  ## whatever the input looks like.
  w <- tidyr::pivot_wider(d[, c(ids, "feat_key", col)],
                          id_cols = dplyr::all_of(ids),
                          names_from = "feat_key",
                          values_from = dplyr::all_of(col),
                          values_fn = function(x) x[1])
  w <- as.data.frame(w)

  ## And a guard that fails HERE, naming the columns, rather than letting a
  ## list-column travel downstream.
  is_list_col <- vapply(w, is.list, logical(1))
  if (any(is_list_col))
    stop("ad_wide(): pivot produced list-column(s): ",
         paste(names(w)[is_list_col], collapse = ", "),
         ". This means duplicate (", paste(ids, collapse = ", "),
         ", feature) rows survived de-duplication. Inspect the dataset for ",
         "subjects carrying more than one arm or infant-arm value.",
         call. = FALSE)
  if (n_dropped > 0L)
    message("[ad_wide] collapsed ", n_dropped,
            " duplicate subject-feature row(s) before pivoting")
  w
}

#' Long slice, for analyses that prefer long form.
ad_long <- function(ad, value = c("raw", "adj", "within", "pooled"),
                    visit = NULL, features = NULL, arms = NULL,
                    drop_censored = TRUE) {
  value <- match.arg(value)
  col <- switch(value, raw = "log_assay_value", adj = "adj_value",
                within = "resid_within", pooled = "resid_pooled")
  d <- as.data.frame(ad)
  if (!is.null(visit))    d <- d[as.character(d$visit_name) %in% visit, , drop = FALSE]
  if (!is.null(features)) d <- d[as.character(d$feature) %in% features, , drop = FALSE]
  if (!is.null(arms))     d <- d[as.character(d$arm_name) %in% arms, , drop = FALSE]
  if (drop_censored)
    for (fl in c("censored", "censored_above", "no_transfer"))
      if (fl %in% names(d)) d <- d[!(!is.na(d[[fl]]) & d[[fl]]), , drop = FALSE]
  d$value <- d[[col]]
  d$scale <- value
  d[, intersect(c("subject_accession", "visit_name", "arm_name", "infant_arm",
                  "antigen", "analyte", "feature", "value", "scale", "censored",
                  "lod_log", "family", "selmodel"), names(d)), drop = FALSE]
}
