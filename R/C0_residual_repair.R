## =============================================================================
## C0_residual_repair.R — repair layer for the stored IgG-standardised residuals
## -----------------------------------------------------------------------------
## Two defects were found while revising A4 and A6. This file fixes one of them
## centrally, diagnoses the other, and supplies a fallback if the diagnosis
## confirms it cannot be fixed at source.
##
## DEFECT 1 — visit labels predate VISIT_RECODE.  RESOLVED HERE.
##   The stored residual files carry visit_name values M02/M05/M09, while
##   load_serology_data() has already recoded the analysis data to
##   InfMon2/InfMon5/InfMon9. standardized_set() merges on
##   c(subject_accession, visit_name, upper_feature), so the visit key never
##   matched and every residual joined as NA. Because that produces empty
##   columns rather than an error, any analysis joining these files has been
##   silently getting nothing. residual_env() applies the recode on load,
##   idempotently, so callers stop carrying their own workaround.
##
## CORRECTION (2026-09-24): the framing of "defect 2" below was wrong. The
## pooled (visit = "all_visits") fit is a deliberate design choice and the
## correct one, because within-visit residualisation zeroes the residual mean in
## every visit and so destroys between-visit comparison -- which the response
## calculations depend on. The variance anomaly is an arithmetic consequence of
## applying a pooled adjustment inside a within-visit analysis, not an error.
## See STANDARDISATION_pooled_vs_within.md for the resolution (a common
## WITHIN-visit slope with the level retained, giving both quantities from one
## fit). refit_within_visit() below is retained as a DIAGNOSTIC ONLY and must
## not be used to generate analysis inputs: it reproduces none of the model
## machinery in C0_standardise.Rmd (six candidate specifications, Huber and
## outlier weights, cgam monotone smooths, paired-t shrinkage selection).
##
## DEFECT 2 — residual variance exceeding raw variance.  DIAGNOSED HERE.
##   Four standardised subclasses showed var(residual)/var(raw) above 1
##   (PT_IgG3 2.82, PRN_IgG3 1.65, PT_IgG4 1.21, PT_IgG2 1.13). For ordinary
##   least-squares residuals on the SAME rows that is impossible, so there are
##   only two possibilities, and they have different remedies:
##     (a) the comparison was made on mismatched row sets — an error in the
##         screen, not the data.  -> screen_residual_validity() fixes this by
##         comparing on matched subject-visit rows only.
##     (b) the residual model was fitted across VISITS pooled rather than within
##         visit, so the residual carries between-visit variation and can exceed
##         the within-visit raw variance.  -> diagnose_residual_model() tests
##         this, and refit_within_visit() provides the repair.
##   Run diagnose_residual_model() before deciding. Do not exclude features on
##   the strength of the unmatched screen alone.
## =============================================================================

## ---- 1. Load a residual file with visit labels harmonised -------------------

#' Load a residual .RData and return an environment with `data_residv_total`,
#' visit labels recoded to the analysis convention. Idempotent: a file already
#' carrying recoded labels is returned unchanged.
#'
#' @param path Path to the residual file (e.g. pf(BUBBLE_RESIDUAL_AP)).
#' @param recode Named vector mapping stored labels to analysis labels.
#'   Defaults to VISIT_RECODE from config/endpoints.R.
#' @return environment, or NULL if unreadable.
residual_env <- function(path, recode = NULL) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  if (is.null(recode)) {
    if (!exists("VISIT_RECODE"))
      stop("VISIT_RECODE not found; source config/endpoints.R first.", call. = FALSE)
    recode <- VISIT_RECODE
  }
  e <- new.env(parent = emptyenv())
  ok <- tryCatch({ load(path, envir = e); TRUE }, error = function(err) FALSE)
  if (!ok || !exists("data_residv_total", envir = e)) return(NULL)
  R <- get("data_residv_total", envir = e)
  v <- as.character(R$visit_name)
  hit <- v %in% names(recode)
  if (any(hit)) {
    v[hit] <- unname(recode[v[hit]])
    R$visit_name <- v
    assign("data_residv_total", R, envir = e)
  }
  attr(e, "n_recoded") <- sum(hit)
  attr(e, "source") <- path
  e
}

#' Write a recoded copy to a temp file, for callers that must pass a PATH to
#' standardized_set() rather than an object. Returns the original path
#' unchanged if no recoding was needed.
residual_file_recoded <- function(path, recode = NULL) {
  e <- residual_env(path, recode)
  if (is.null(e)) return(path)
  if (isTRUE(attr(e, "n_recoded") == 0L)) return(path)
  out <- tempfile(pattern = "residual_recoded_", fileext = ".RData")
  save(list = "data_residv_total", file = out, envir = e)
  out
}

## ---- 2. Matched-row validity screen ----------------------------------------

#' Compare residual variance with raw variance ON MATCHED ROWS.
#'
#' The earlier screen compared the variance of the standardised column (over
#' whichever subjects survived the residual merge) with the variance of the raw
#' feature over all subjects at that visit. Those are different row sets, and a
#' ratio above 1 can arise from the mismatch alone. This version restricts both
#' variances to the subject-visit rows present in both, which is the only
#' comparison for which "residual variance cannot exceed raw variance" holds.
#'
#' @param data_raw Long analysis data (visit labels already recoded).
#' @param resid_envs List of environments from residual_env().
#' @param visit Visit to screen.
#' @param features Features to screen; default all in the residual tables.
#' @param require_selmodel Apply the selmodel == modeln filter as
#'   standardized_set() does.
#' @return data.frame, one row per feature.
screen_residual_validity <- function(data_raw, resid_envs, visit,
                                     features = NULL,
                                     require_selmodel = TRUE) {
  R <- do.call(rbind, lapply(resid_envs, function(e) {
    if (is.null(e)) return(NULL)
    x <- get("data_residv_total", envir = e)
    if (require_selmodel && all(c("selmodel", "modeln") %in% names(x)))
      x <- x[!is.na(x$selmodel) & !is.na(x$modeln) & x$selmodel == x$modeln, , drop = FALSE]
    x[, intersect(c("subject_accession", "visit_name", "feature", "resid"),
                  names(x)), drop = FALSE]
  }))
  if (is.null(R) || !nrow(R)) return(data.frame())
  R <- R[as.character(R$visit_name) == visit, , drop = FALSE]
  R$feature <- as.character(R$feature)
  if (!is.null(features)) R <- R[R$feature %in% features, , drop = FALSE]
  if (!nrow(R)) return(data.frame())

  raw <- data_raw[as.character(data_raw$visit_name) == visit,
                  c("subject_accession", "feature", "log_assay_value"), drop = FALSE]
  raw$feature <- as.character(raw$feature)

  out <- lapply(sort(unique(R$feature)), function(f) {
    a <- R[R$feature == f, c("subject_accession", "resid")]
    b <- raw[raw$feature == f, c("subject_accession", "log_assay_value")]
    m <- merge(a, b, by = "subject_accession")
    m <- m[is.finite(m$resid) & is.finite(m$log_assay_value), , drop = FALSE]
    if (nrow(m) < 10L) return(NULL)
    vr <- stats::var(m$log_assay_value); vs <- stats::var(m$resid)
    if (!is.finite(vr) || vr <= 0) return(NULL)
    data.frame(feature = f, n_matched = nrow(m),
               n_resid_rows = nrow(a), n_raw_rows = nrow(b),
               var_raw_matched = round(vr, 5), var_resid_matched = round(vs, 5),
               var_retained = round(vs / vr, 3),
               impossible = (vs / vr) > 1.0,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out[!vapply(out, is.null, logical(1))])
  if (is.null(out)) return(data.frame())
  out[order(-out$var_retained), , drop = FALSE]
}

## ---- 3. Root-cause diagnostic for defect 2 ---------------------------------

#' Was the residual model fitted within visit or across visits pooled?
#'
#' If pooled, a residual at one visit carries between-visit variation and its
#' within-visit variance can exceed the within-visit raw variance — which is
#' precisely the observed anomaly, and is a real defect rather than a screening
#' artefact. Three signatures are reported:
#'
#'  * `n_visits_per_feature` — how many visits each feature's residuals span.
#'  * `r_resid_vs_raw_within` — correlation of residual with raw value within
#'    visit. A within-visit OLS residual is orthogonal to the fitted values but
#'    correlates with the raw value at roughly sqrt(1 - R2); a pooled residual
#'    will typically show a much stronger correlation with the raw value.
#'  * `mean_resid_by_visit` — a within-visit OLS residual has mean 0 in every
#'    visit it was fitted in. Visit means that depart from 0 indicate the model
#'    was not fitted within that visit.
#'
#' The last is the cleanest test: non-zero per-visit residual means are
#' near-conclusive evidence of pooled fitting.
diagnose_residual_model <- function(data_raw, resid_envs,
                                    features = NULL, require_selmodel = TRUE) {
  R <- do.call(rbind, lapply(resid_envs, function(e) {
    if (is.null(e)) return(NULL)
    x <- get("data_residv_total", envir = e)
    if (require_selmodel && all(c("selmodel", "modeln") %in% names(x)))
      x <- x[!is.na(x$selmodel) & !is.na(x$modeln) & x$selmodel == x$modeln, , drop = FALSE]
    x[, intersect(c("subject_accession", "visit_name", "feature", "resid"),
                  names(x)), drop = FALSE]
  }))
  if (is.null(R) || !nrow(R)) return(list(per_feature = data.frame(),
                                          per_visit = data.frame()))
  R$feature <- as.character(R$feature); R$visit_name <- as.character(R$visit_name)
  if (!is.null(features)) R <- R[R$feature %in% features, , drop = FALSE]

  raw <- data_raw[, c("subject_accession", "visit_name", "feature",
                      "log_assay_value"), drop = FALSE]
  raw$feature <- as.character(raw$feature); raw$visit_name <- as.character(raw$visit_name)
  m <- merge(R, raw, by = c("subject_accession", "visit_name", "feature"))
  m <- m[is.finite(m$resid) & is.finite(m$log_assay_value), , drop = FALSE]
  if (!nrow(m)) return(list(per_feature = data.frame(), per_visit = data.frame()))

  per_visit <- do.call(rbind, lapply(split(m, list(m$feature, m$visit_name), drop = TRUE),
    function(d) data.frame(
      feature = d$feature[1], visit_name = d$visit_name[1], n = nrow(d),
      mean_resid = round(mean(d$resid), 4),
      sd_resid = round(stats::sd(d$resid), 4),
      r_resid_vs_raw_within = round(suppressWarnings(
        stats::cor(d$resid, d$log_assay_value)), 3),
      stringsAsFactors = FALSE)))
  rownames(per_visit) <- NULL

  per_feature <- do.call(rbind, lapply(split(per_visit, per_visit$feature),
    function(d) data.frame(
      feature = d$feature[1],
      n_visits_per_feature = nrow(d),
      max_abs_mean_resid = round(max(abs(d$mean_resid)), 4),
      visits = paste(d$visit_name, collapse = "/"),
      verdict = if (max(abs(d$mean_resid)) > 0.05)
        "per-visit means depart from 0 -> model NOT fitted within visit"
        else "per-visit means ~0 -> consistent with within-visit fitting",
      stringsAsFactors = FALSE)))
  rownames(per_feature) <- NULL
  list(per_feature = per_feature[order(-per_feature$max_abs_mean_resid), ],
       per_visit = per_visit)
}

## ---- 4. Fallback repair: re-residualise within visit ------------------------

#' DIAGNOSTIC ONLY -- DO NOT USE FOR ANALYSIS INPUTS.
#'
#' Recompute per-antibody features from the analysis data directly, within
#' visit and within a grouping variable, so the result is guaranteed to be a
#' residual of the feature on matched total IgG on the rows used.
#'
#' Use this ONLY to quantify how far a pooled adjustment departs from a
#' within-visit one for a given feature — i.e. as a magnitude check on the
#' anomaly. Regenerating analysis inputs must go through C0_standardise.Rmd,
#' modified per STANDARDISATION_pooled_vs_within.md, because this function
#' reproduces none of that file's model selection or weighting.
#'
#' @param data_raw Long analysis data.
#' @param visit Visit to compute within.
#' @param group_col Additional stratifier, e.g. "infant_arm" to mirror the
#'   stored files, or NULL for none.
#' @param total_suffix Suffix identifying the matched total for each antigen.
#' @return long data.frame: subject_accession, visit_name, feature, resid,
#'   plus the model R2 and n per feature as attributes.
refit_within_visit <- function(data_raw, visit, group_col = "infant_arm",
                               total_suffix = "_IgG") {
  d <- data_raw[as.character(data_raw$visit_name) == visit, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  d$feature <- as.character(d$feature)
  d$antigen_ <- sub("_.*$", "", d$feature)
  d$analyte_ <- sub("^[^_]*_", "", d$feature)
  groups <- if (!is.null(group_col) && group_col %in% names(d))
    unique(as.character(d[[group_col]])) else NA_character_

  out <- list(); meta <- list()
  for (g in groups) {
    dg <- if (is.na(g)) d else d[as.character(d[[group_col]]) == g, , drop = FALSE]
    tot <- dg[dg$analyte_ == sub("^_", "", total_suffix),
              c("subject_accession", "antigen_", "log_assay_value")]
    names(tot)[3] <- "total_igg"
    targets <- unique(dg$feature[dg$analyte_ != sub("^_", "", total_suffix)])
    for (f in targets) {
      a <- sub("_.*$", "", f)
      x <- dg[dg$feature == f, c("subject_accession", "log_assay_value")]
      t2 <- tot[tot$antigen_ == a, c("subject_accession", "total_igg")]
      m <- merge(x, t2, by = "subject_accession")
      m <- m[is.finite(m$log_assay_value) & is.finite(m$total_igg), , drop = FALSE]
      if (nrow(m) < 10L) next
      fit <- tryCatch(stats::lm(log_assay_value ~ total_igg, data = m),
                      error = function(e) NULL)
      if (is.null(fit)) next
      out[[length(out) + 1]] <- data.frame(
        subject_accession = m$subject_accession, visit_name = visit,
        feature = f, resid = as.numeric(stats::residuals(fit)),
        group = g, stringsAsFactors = FALSE)
      meta[[length(meta) + 1]] <- data.frame(
        feature = f, group = g, n = nrow(m),
        R2_on_total_IgG = round(summary(fit)$r.squared, 3),
        var_retained = round(1 - summary(fit)$r.squared, 3),
        stringsAsFactors = FALSE)
    }
  }
  res <- if (length(out)) do.call(rbind, out) else data.frame()
  attr(res, "model_summary") <- if (length(meta)) do.call(rbind, meta) else data.frame()
  res
}

## ---- 5. One-call health report ---------------------------------------------

#' Run the whole repair check and return the three tables, for dropping into a
#' diagnostic chunk.
residual_health_report <- function(data_raw, paths, visit, features = NULL) {
  envs <- lapply(paths, residual_env)
  names(envs) <- names(paths)
  list(
    recoded = data.frame(
      file = names(envs),
      n_visit_labels_recoded = vapply(envs, function(e)
        if (is.null(e)) NA_integer_ else as.integer(attr(e, "n_recoded")), integer(1)),
      stringsAsFactors = FALSE),
    validity = screen_residual_validity(data_raw, envs, visit, features),
    model = diagnose_residual_model(data_raw, envs, features)$per_feature)
}
