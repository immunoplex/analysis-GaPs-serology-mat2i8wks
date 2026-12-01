# =============================================================================
# C3_responder_helpers.R   (Phase 08 branch)
#
# Engine for: who are the LOW vs HIGH maternal responders, and is there a
# clinical covariate or maternal-serology signature that predicts the class?
#
# The maternal Low/High classification is the SAME construct as Phase 07 Stage A
# (Blom within-(feature,visit) z of the maternal binding features across the two
# maternal visits -> mean responder score -> PAM k=2). This file reuses the
# Phase 07 engine in R/C4_within_visit_helpers.R when it is on the search path, and
# otherwise reconstructs the identical score with a self-contained fallback.
#
# All functions take inputs as explicit arguments. Stratification is on the
# MATERNAL arm (TdaP vs TT) only; there is deliberately no infant-arm logic here.
# =============================================================================


# ---- 0. maternal responder classification ----------------------------------

.blom <- function(x) {
  r <- rank(x, na.last = "keep"); n <- sum(!is.na(x))
  stats::qnorm((r - 3/8) / (n + 1/4))
}

#' Self-contained reconstruction of the maternal responder score + Low/High,
#' used only if the Phase 07 engine functions are not on the search path.
.fallback_responder <- function(data_raw, mat_vis, feats,
                                has_cluster = requireNamespace("cluster", quietly = TRUE)) {
  d <- data_raw[data_raw$visit_name %in% mat_vis &
                  as.character(data_raw$feature) %in% feats,
                c("subject_accession", "feature", "visit_name", "log_assay_value")]
  if (!nrow(d))
    return(data.frame(subject_accession = character(), responder = character(),
                      score = numeric(), method = character(),
                      stringsAsFactors = FALSE))
  d$key <- paste(as.character(d$feature), as.character(d$visit_name), sep = "@")
  agg <- stats::aggregate(log_assay_value ~ subject_accession + key, d,
                          FUN = function(z) mean(z, na.rm = TRUE))
  agg$z <- stats::ave(agg$log_assay_value, agg$key, FUN = .blom)
  sc <- stats::aggregate(z ~ subject_accession, agg,
                         FUN = function(z) mean(z, na.rm = TRUE))
  names(sc)[2] <- "score"
  lab <- rep(NA_character_, nrow(sc))
  if (has_cluster && nrow(sc) >= 20) {
    km <- tryCatch(cluster::pam(matrix(sc$score, ncol = 1), k = 2),
                   error = function(e) NULL)
    if (!is.null(km)) {
      hi <- which.max(tapply(sc$score, km$clustering, mean))
      lab <- ifelse(km$clustering == hi, "High", "Low")
    }
  }
  if (all(is.na(lab)))
    lab <- ifelse(sc$score >= stats::median(sc$score, na.rm = TRUE), "High", "Low")
  data.frame(subject_accession = sc$subject_accession, responder = lab,
             score = sc$score, method = "fallback", stringsAsFactors = FALSE)
}

#' Build the maternal Low/High responder table (one row per mother):
#' subject_accession, responder (factor Low<High), score (responder z), method.
build_maternal_responder_class <- function(data_raw, mat_vis, resp_feats,
                                            breadth_thresh = 0.6,
                                            has_cluster = requireNamespace("cluster", quietly = TRUE)) {
  avail <- sort(unique(as.character(data_raw$feature)))
  rf <- if (exists("resolve_feats", mode = "function"))
    resolve_feats(resp_feats, avail) else intersect(resp_feats, avail)

  engine <- all(vapply(c("build_responder_panel", "summarise_responder_subjects",
                         "add_tertile_bands", "build_resp_wide", "detect_subgroups",
                         "collapse_resp_level"),
                       exists, logical(1), mode = "function"))
  if (engine) {
    wmap <- if (exists("WHOLE_ASSAY_VISITS_DEFAULT")) WHOLE_ASSAY_VISITS_DEFAULT else list()
    long <- build_responder_panel(data_raw, mat_vis, rf, character(0), avail, wmap)
    subj <- add_tertile_bands(summarise_responder_subjects(long), breadth_thresh)
    sg   <- detect_subgroups(build_resp_wide(long), subj, has_cluster = has_cluster)
    if (isTRUE(sg$ok)) {
      cls <- data.frame(subject_accession = sg$subgroup_tbl$subject_accession,
                        responder = collapse_resp_level(sg$subgroup_tbl$subgroup),
                        score = sg$subgroup_tbl$universal_z, method = "PAM",
                        stringsAsFactors = FALSE)
    } else {
      cls <- data.frame(subject_accession = subj$subject_accession,
                        responder = collapse_resp_level(subj$score_band),
                        score = subj$universal_z, method = "tertile",
                        stringsAsFactors = FALSE)
    }
  } else {
    cls <- .fallback_responder(data_raw, mat_vis, rf, has_cluster)
  }
  cls <- cls[cls$responder %in% c("Low", "High"), , drop = FALSE]
  cls$responder <- factor(cls$responder, levels = c("Low", "High"))
  cls
}

#' Maternal arm (TdaP / TT) per subject from the antibody long frame.
subject_maternal_arm <- function(data_raw, arm_col = "arm_name") {
  d <- unique(data_raw[!is.na(data_raw[[arm_col]]),
                       c("subject_accession", arm_col)])
  d <- d[!duplicated(d$subject_accession), , drop = FALSE]
  names(d)[2] <- "arm_name"
  d
}


# ---- 1. small stats utilities ----------------------------------------------

# pvalue_to_label lives in R/C1_serology_helpers.R (the shared utility). It is
# defined here ONLY as a fallback for the rare case this engine is sourced
# without the shared helpers; when C1_serology_helpers.R is present (the normal
# pipeline), its definition is used and this one does not clobber it.
if (!exists("pvalue_to_label", mode = "function"))
  pvalue_to_label <- function(p)
    ifelse(is.na(p), "\u2014",
    ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns"))))

make_tertile <- function(x) {
  qs <- stats::quantile(x, c(1/3, 2/3), na.rm = TRUE)
  cut(x, c(-Inf, qs[1], qs[2], Inf),
      labels = c("T1 (low)", "T2 (mid)", "T3 (high)"), include.lowest = TRUE)
}

#' AUC that a numeric score ranks the second factor level above the first
#' (Mann-Whitney; no pROC dependency). y is a 2-level factor.
auc_binary <- function(score, y) {
  ok <- is.finite(score) & !is.na(y); s <- score[ok]; yy <- droplevels(factor(y[ok]))
  if (nlevels(yy) != 2) return(NA_real_)
  g1 <- s[yy == levels(yy)[2]]; g0 <- s[yy == levels(yy)[1]]
  if (!length(g1) || !length(g0)) return(NA_real_)
  r <- rank(c(g1, g0)); n1 <- length(g1)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * length(g0))
}

#' ROC points for a numeric score against a 2-level factor y (positive = level 2).
roc_points <- function(score, y) {
  ok <- is.finite(score) & !is.na(y); s <- score[ok]; yy <- factor(y[ok])
  pos <- yy == levels(yy)[2]
  thr <- sort(unique(s), decreasing = TRUE)
  tpr <- fpr <- numeric(length(thr) + 1)
  P <- sum(pos); N <- sum(!pos)
  for (i in seq_along(thr)) {
    pred <- s >= thr[i]
    tpr[i + 1] <- if (P) sum(pred & pos) / P else NA
    fpr[i + 1] <- if (N) sum(pred & !pos) / N else NA
  }
  data.frame(fpr = fpr, tpr = tpr)
}

.tidy_fit <- function(m, logit = FALSE) {
  co <- summary(m)$coefficients
  d <- data.frame(Predictor = rownames(co),
                  est = co[, 1], SE = co[, 2], stat = co[, 3], p = co[, 4],
                  stringsAsFactors = FALSE, row.names = NULL)
  if (logit) { d$OR <- exp(d$est); d$OR_lo <- exp(d$est - 1.96 * d$SE)
               d$OR_hi <- exp(d$est + 1.96 * d$SE) }
  d$sig <- pvalue_to_label(d$p)
  d
}

# =============================================================================
# VERSION STAMP
# -----------------------------------------------------------------------------
# Bumped whenever functions are added or a bug is fixed, so a stale copy of this
# file on the search path is detected at the TOP of a calling Rmd rather than
# part-way through a long run. Calling Rmds should check this value.
#   2026-09-22a  repaired logistic null-model refit (fit_one, run_multi);
#                BH q-values in run_clinical_screen; delta responder class;
#                antigen-class taxonomy and predictor-pool construction.
#   2026-09-22b  include_ipv default returned to TRUE.
#   2026-09-22c  baseline-adjusted (coupling-free) responder class;
#                general-factor collapse test.
#   2026-09-22d  ceiling decomposition: is the constraint on FOLD-RISE also a
#                constraint on ABSOLUTE delivery titre?
#   2026-09-22e  Figure 4 panel builders and assembly (no figure-assembly
#                script previously existed in the project).
C3_HELPERS_VERSION <- "2026-09-22e"

#' Every public function a calling Rmd may rely on. Used by the version check.
C3_HELPERS_PROVIDES <- c(
  "build_maternal_responder_class", "build_maternal_delta_responder_class",
  "build_maternal_adjusted_responder_class", "maternal_delta_matrix",
  "maternal_adjusted_matrix", "maternal_delta_long",
  "build_predictor_exclusions", "classify_antigen_group", "split_feature",
  "describe_predictor_pool", "general_factor_test", "ceiling_decomposition",
  "fig_response_panel", "fig_ceiling_panel", "compose_figure4",
  "run_clinical_screen", "run_multi", "fit_one",
  "build_maternal_serology_matrix", "serology_univariate_auc",
  "elastic_net_signature", ".null_glm_same_rows")

#' Stop with an actionable message if the loaded helpers are older than the
#' caller needs. `min_version` is compared as a plain string date-stamp.
require_c3_helpers <- function(min_version = "2026-09-22e", needed = NULL) {
  have <- if (exists("C3_HELPERS_VERSION")) C3_HELPERS_VERSION else "(unstamped, pre-2026-09-22)"
  missing <- character()
  if (!is.null(needed))
    missing <- needed[!vapply(needed, exists, logical(1), mode = "function")]
  if (have < min_version || length(missing)) {
    stop("Stale R/C3_responder_helpers.R on the search path.\n",
         "  loaded version : ", have, "\n",
         "  required       : ", min_version, "\n",
         if (length(missing))
           paste0("  missing        : ", paste(missing, collapse = ", "), "\n") else "",
         "Replace the copy in your project's R/ directory with the current file ",
         "and restart the R session (a stale copy already sourced in this session ",
         "will keep shadowing the new one).",
         call. = FALSE)
  }
  invisible(have)
}


.null_fit <- function(label, predictor) list(
  label = label, predictor = predictor, fit = NA, R2 = NA, adj_R2 = NA,
  auc = NA_real_, n_obs = NA, p_model = NA, tidy = NULL, model = NULL)


# ---- 1b. null-model refit on the FITTED model's own rows --------------------
#
# BUGFIX (2026-09-22). The logistic branches of fit_one() and run_multi()
# previously built their null model with `stats::update(m, . ~ 1)`. Because the
# covariate is dropped from the formula, na.action = na.omit no longer removes
# rows that are missing that covariate, so the refitted null was fitted to MORE
# observations than m whenever the predictor had any missingness. Two things
# then went wrong, silently:
#
#   * stats::anova(m0, m, test = "LRT") errors with "models were not all fitted
#     to the same size of dataset", so p_model came back NA for every covariate
#     -- and run_clinical_screen() selects on `!is.na(p_model) && p_model <
#     alpha`, meaning NOTHING could ever be selected. "No covariate reached
#     p < alpha" was an artefact, not a result.
#   * 1 - logLik(m)/logLik(m0) still returned a number, but logLik(m0) was
#     computed over a larger sample, inflating the McFadden pseudo-R^2. This
#     produced impossible combinations such as pseudo-R^2 = 0.26 alongside
#     AUC = 0.500.
#
# Both symptoms are diagnostic of the same cause. This helper refits the
# intercept-only model on model.frame(m) -- exactly the rows m used -- and
# refuses to return a null model whose nobs disagree with m, so the failure
# mode cannot recur silently.
.null_glm_same_rows <- function(m) {
  mf <- tryCatch(stats::model.frame(m), error = function(e) NULL)
  if (is.null(mf) || !ncol(mf)) return(NULL)
  m0 <- tryCatch(stats::glm(stats::reformulate("1", response = names(mf)[1]),
                            data = mf, family = stats::binomial()),
                 error = function(e) NULL)
  if (is.null(m0)) return(NULL)
  n_m  <- tryCatch(stats::nobs(m),  error = function(e) NA_integer_)
  n_m0 <- tryCatch(stats::nobs(m0), error = function(e) NA_integer_)
  if (is.na(n_m) || is.na(n_m0) || n_m != n_m0) return(NULL)
  m0
}


# ---- 2. univariate fitter (lm for the score, logistic for the class) --------

#' Fit one predictor. mode = "lm" (continuous responder score) or
#' "logit" (binary Low/High class). Returns a common result structure where
#' R2 is adj-R^2 (lm) or McFadden pseudo-R^2 (logit), and auc is filled for logit.
fit_one <- function(data, outcome_col, predictor_col, mode, label = "") {
  f <- stats::reformulate(predictor_col, response = outcome_col)
  if (mode == "lm") {
    m <- tryCatch(stats::lm(f, data = data, na.action = stats::na.omit),
                  error = function(e) NULL)
    if (is.null(m)) return(.null_fit(label, predictor_col))
    s <- summary(m)
    pmod <- tryCatch(stats::pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3],
                               lower.tail = FALSE), error = function(e) NA)
    list(label = label, predictor = predictor_col, fit = "lm",
         R2 = unname(s$r.squared), adj_R2 = unname(s$adj.r.squared),
         auc = NA_real_, n_obs = stats::nobs(m), p_model = unname(pmod),
         tidy = .tidy_fit(m), model = m)
  } else {
    m <- tryCatch(stats::glm(f, data = data, family = stats::binomial(),
                             na.action = stats::na.omit), error = function(e) NULL)
    if (is.null(m)) return(.null_fit(label, predictor_col))
    m0 <- .null_glm_same_rows(m)
    pmod <- tryCatch(stats::anova(m0, m, test = "LRT")[["Pr(>Chi)"]][2],
                     error = function(e) NA)
    mcf <- tryCatch(1 - as.numeric(stats::logLik(m)) / as.numeric(stats::logLik(m0)),
                    error = function(e) NA)
    au <- tryCatch(auc_binary(stats::predict(m, type = "response"),
                              stats::model.frame(m)[[1]]), error = function(e) NA)
    list(label = label, predictor = predictor_col, fit = "logit",
         R2 = mcf, adj_R2 = mcf, auc = au, n_obs = stats::nobs(m),
         p_model = pmod, tidy = .tidy_fit(m, logit = TRUE), model = m)
  }
}

run_multi <- function(data, outcome_col, predictors, mode, label = "Multivariate") {
  if (length(predictors) < 2) return(NULL)
  f <- stats::reformulate(predictors, response = outcome_col)
  if (mode == "lm") {
    m <- tryCatch(stats::lm(f, data = data, na.action = stats::na.omit),
                  error = function(e) NULL)
    if (is.null(m)) return(NULL)
    s <- summary(m)
    pmod <- tryCatch(stats::pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3],
                               lower.tail = FALSE), error = function(e) NA)
    list(label = label, R2 = unname(s$r.squared), adj_R2 = unname(s$adj.r.squared),
         auc = NA_real_, n_obs = stats::nobs(m), p_model = unname(pmod),
         tidy = .tidy_fit(m), model = m)
  } else {
    m <- tryCatch(stats::glm(f, data = data, family = stats::binomial(),
                             na.action = stats::na.omit), error = function(e) NULL)
    if (is.null(m)) return(NULL)
    m0 <- .null_glm_same_rows(m)
    pmod <- tryCatch(stats::anova(m0, m, test = "LRT")[["Pr(>Chi)"]][2],
                     error = function(e) NA)
    mcf <- tryCatch(1 - as.numeric(stats::logLik(m)) / as.numeric(stats::logLik(m0)),
                    error = function(e) NA)
    au <- tryCatch(auc_binary(stats::predict(m, type = "response"),
                              stats::model.frame(m)[[1]]), error = function(e) NA)
    list(label = label, R2 = mcf, adj_R2 = mcf, auc = au, n_obs = stats::nobs(m),
         p_model = pmod, tidy = .tidy_fit(m, logit = TRUE), model = m)
  }
}

#' Univariate screen over a named covariate list, with continuous + tertile
#' forms for continuous variables and form selection by the fit's R2 field.
#'
#' `p_adjust_method` adds a BH-adjusted q column across all rows of the screen
#' (one screen = one covariate family = one correction set), and `select_on`
#' chooses whether form selection uses the raw p or the adjusted q. Selecting on
#' "q" is the behaviour consistent with analysis A1 (harmonised multiplicity
#' correction); "p" reproduces the historical behaviour.
run_clinical_screen <- function(d, outcome_col, cov_list, cat_vars,
                                mode, alpha = 0.05,
                                p_adjust_method = "BH",
                                select_on = c("p", "q")) {
  select_on <- match.arg(select_on)
  cont_v <- setdiff(unname(unlist(cov_list)), cat_vars)
  rows <- list(); res <- list()
  for (lbl in names(cov_list)) {
    v <- cov_list[[lbl]]
    if (v %in% cat_vars) {
      r <- fit_one(d, outcome_col, v, mode, label = lbl)
      rows[[paste0(v, "_cat")]] <- data.frame(
        Label = lbl, Variable = v, Form = "categorical",
        n = ifelse(is.na(r$n_obs), NA_integer_, r$n_obs),
        R2 = r$R2, adj_R2 = r$adj_R2, auc = r$auc, p_model = r$p_model,
        sig = pvalue_to_label(r$p_model), stringsAsFactors = FALSE)
      res[[paste0(v, "_cat")]] <- r
    } else {
      vT <- paste0(v, "_T")
      rc <- fit_one(d, outcome_col, v,  mode, label = paste0(lbl, " (continuous)"))
      rt <- fit_one(d, outcome_col, vT, mode, label = paste0(lbl, " (tertile)"))
      for (tag in c("cont", "tert")) {
        r <- if (tag == "cont") rc else rt
        rows[[paste0(v, "_", tag)]] <- data.frame(
          Label = lbl, Variable = if (tag == "cont") v else vT,
          Form = if (tag == "cont") "continuous" else "tertile",
          n = ifelse(is.na(r$n_obs), NA_integer_, r$n_obs),
          R2 = r$R2, adj_R2 = r$adj_R2, auc = r$auc, p_model = r$p_model,
          sig = pvalue_to_label(r$p_model), stringsAsFactors = FALSE)
      }
      res[[paste0(v, "_cont")]] <- rc; res[[paste0(v, "_tert")]] <- rt
    }
  }
  univ_table <- do.call(rbind, rows); rownames(univ_table) <- NULL

  # ---- multiplicity correction across the whole covariate family ----------
  # One screen = one correction set. Each continuous covariate contributes two
  # rows (continuous + tertile); these are two forms of ONE hypothesis, so the
  # correction is applied over unique covariates' best form rather than over
  # every row, which would over-correct.
  univ_table$q_model <- NA_real_
  best_row <- tapply(seq_len(nrow(univ_table)), univ_table$Label, function(ix) {
    pp <- univ_table$p_model[ix]
    if (all(is.na(pp))) return(ix[1])
    ix[which.min(pp)]
  })
  best_row <- unlist(best_row, use.names = FALSE)
  univ_table$q_model[best_row] <-
    stats::p.adjust(univ_table$p_model[best_row], method = p_adjust_method)
  univ_table$sig_q <- pvalue_to_label(univ_table$q_model)
  attr(univ_table, "p_adjust_method") <- p_adjust_method
  attr(univ_table, "n_hypotheses")    <- length(best_row)

  # map the per-covariate q back onto the fit objects used for selection
  q_by_label <- stats::setNames(univ_table$q_model[best_row],
                                univ_table$Label[best_row])
  crit <- function(r, lbl) {
    if (select_on == "p") r$p_model else unname(q_by_label[lbl])
  }

  selected <- list(); notes <- list()
  for (lbl in names(cov_list)) {
    v <- cov_list[[lbl]]
    if (v %in% cat_vars) {
      r <- res[[paste0(v, "_cat")]]
      cv <- crit(r, lbl)
      if (!is.na(cv) && cv < alpha) {
        selected[[lbl]] <- v; notes[[lbl]] <- "categorical \u2014 significant" }
    } else {
      rc <- res[[paste0(v, "_cont")]]; rt <- res[[paste0(v, "_tert")]]
      # significance is judged on the covariate (via crit); which FORM to carry
      # forward is still decided by raw p and then by R2, as before.
      cv <- crit(rc, lbl)
      any_sig <- !is.na(cv) && cv < alpha
      sc <- !is.na(rc$p_model) && rc$p_model < alpha
      st <- !is.na(rt$p_model) && rt$p_model < alpha
      if (any_sig && sc && st) {
        if (!is.na(rc$adj_R2) && !is.na(rt$adj_R2) && rc$adj_R2 >= rt$adj_R2) {
          selected[[lbl]] <- v
          notes[[lbl]] <- sprintf("continuous (R2=%.3f) over tertile (R2=%.3f) \u2014 both sig",
                                  rc$adj_R2, rt$adj_R2)
        } else {
          selected[[lbl]] <- paste0(v, "_T")
          notes[[lbl]] <- sprintf("tertile (R2=%.3f) over continuous (R2=%.3f) \u2014 both sig",
                                  rt$adj_R2, rc$adj_R2)
        }
      } else if (any_sig && sc) { selected[[lbl]] <- v;              notes[[lbl]] <- "continuous \u2014 only form significant"
      } else if (any_sig && st) { selected[[lbl]] <- paste0(v, "_T"); notes[[lbl]] <- "tertile \u2014 only form significant" }
    }
  }
  sel <- unname(unlist(selected))
  multi <- if (length(sel) > 1) run_multi(d, outcome_col, sel, mode,
                                          "Multivariate (all significant predictors)") else NULL
  list(univ_table = univ_table, selected = selected, form_notes = notes,
       multi_result = multi, univ_res = res, mode = mode,
       select_on = select_on, alpha = alpha,
       p_adjust_method = p_adjust_method)
}


# ---- 3. maternal serology signature -----------------------------------------

#' Tag a feature name (antigen_analyte) into coarse classes for grouping.
classify_feature <- function(feat) {
  f <- toupper(feat)
  analyte <- dplyr::case_when(
    grepl("IGG[1-4]", f) ~ "IgG subclass",
    grepl("IGG", f)      ~ "IgG total",
    grepl("IGA|IGM", f)  ~ "other Ig",
    grepl("FCG|FCR|FCGR|FCR?N", f) ~ "Fc receptor",
    grepl("ADCD|ADCP|ADNP|ADNKA|NK", f) ~ "effector function",
    grepl("PTNA|SBA", f) ~ "functional",
    TRUE ~ "other")
  antigen <- sub("_.*$", "", feat)
  data.frame(feature = feat, antigen = antigen, analyte_class = analyte,
             stringsAsFactors = FALSE)
}

#' Wide maternal serology matrix (subject x feature@visit), Blom-standardised
#' within each feature@visit, excluding the responder-defining features so the
#' signature is not circular with the score it predicts.
build_maternal_serology_matrix <- function(data_raw, visits, exclude_feats = character(0),
                                            min_coverage = 0.6, standardize = TRUE) {
  d <- data_raw[data_raw$visit_name %in% visits,
                c("subject_accession", "feature", "visit_name", "log_assay_value")]
  d$feature <- as.character(d$feature)
  d <- d[!(d$feature %in% exclude_feats), , drop = FALSE]
  if (!nrow(d)) return(data.frame(subject_accession = character()))
  d$key <- paste(d$feature, as.character(d$visit_name), sep = "@")
  agg <- stats::aggregate(log_assay_value ~ subject_accession + key, d,
                          FUN = function(z) mean(z, na.rm = TRUE))
  W <- as.data.frame(tidyr::pivot_wider(agg, id_cols = subject_accession,
                                        names_from = key, values_from = log_assay_value))
  feat_cols <- setdiff(names(W), "subject_accession")
  cov <- vapply(feat_cols, function(c_) mean(!is.na(W[[c_]])), numeric(1))
  keep <- feat_cols[cov >= min_coverage]
  W <- W[, c("subject_accession", keep), drop = FALSE]
  if (standardize) for (c_ in keep) W[[c_]] <- .blom(W[[c_]])
  W
}

#' Median-impute a numeric matrix column-wise (for complete-case-free modelling).
impute_median <- function(X) {
  X <- as.matrix(X)
  for (j in seq_len(ncol(X))) {
    v <- X[, j]; m <- stats::median(v[is.finite(v)], na.rm = TRUE)
    v[!is.finite(v)] <- if (is.finite(m)) m else 0; X[, j] <- v
  }
  X
}

#' Univariate AUC ranking of every serology feature for the Low/High class.
serology_univariate_auc <- function(W, class_tbl, id = "subject_accession") {
  m <- merge(W, class_tbl[, c(id, "responder")], by = id)
  feats <- setdiff(names(W), id)
  rows <- lapply(feats, function(f) {
    a <- auc_binary(m[[f]], m$responder)
    p <- tryCatch(stats::wilcox.test(m[[f]] ~ m$responder)$p.value,
                  error = function(e) NA_real_)
    data.frame(feature = f, auc = a, auc_dist = abs(a - 0.5),
               p = p, n = sum(is.finite(m[[f]]) & !is.na(m$responder)),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$p_BH <- stats::p.adjust(out$p, method = "BH")
  out[order(-out$auc_dist), , drop = FALSE]
}

#' Elastic-net logistic with CV-AUC over a serology matrix (optionally forcing
#' the maternal arm in unpenalised). Returns selected coefficients and CV-AUC.
#' Requires glmnet; degrades gracefully if absent.
elastic_net_signature <- function(W, class_tbl, id = "subject_accession",
                                   arm_tbl = NULL, alpha = 0.5, nfolds = 10,
                                   seed = 1) {
  if (!requireNamespace("glmnet", quietly = TRUE))
    return(list(ok = FALSE, reason = "glmnet not installed"))
  m <- merge(W, class_tbl[, c(id, "responder")], by = id)
  force_arm <- !is.null(arm_tbl)
  if (force_arm) {
    m <- merge(m, arm_tbl, by = id)
    m$arm_bin <- as.numeric(factor(m$arm_name)) - 1
  }
  feats <- setdiff(names(W), id)
  X <- impute_median(m[, feats, drop = FALSE]); colnames(X) <- feats
  if (force_arm) X <- cbind(arm_TdaP = m$arm_bin, X)
  y <- m$responder
  pf <- rep(1, ncol(X)); if (force_arm) pf[colnames(X) == "arm_TdaP"] <- 0
  set.seed(seed)
  cv <- tryCatch(glmnet::cv.glmnet(X, y, family = "binomial", alpha = alpha,
                                   nfolds = nfolds, type.measure = "auc",
                                   penalty.factor = pf), error = function(e) NULL)
  if (is.null(cv)) return(list(ok = FALSE, reason = "cv.glmnet failed"))
  auc <- cv$cvm[which(cv$lambda == cv$lambda.min)]
  co <- as.matrix(stats::coef(cv, s = "lambda.min"))
  co <- co[co[, 1] != 0, , drop = FALSE]
  list(ok = TRUE, cv = cv, cv_auc = auc, lambda = cv$lambda.min,
       n = nrow(X), n_feat = ncol(X),
       coefs = data.frame(term = rownames(co), coef = co[, 1],
                          stringsAsFactors = FALSE),
       X = X, y = y)
}


# =============================================================================
# 4. DELTA (RISE) RESPONDER CLASSIFICATION  -- added 2026-09-22 for A3 rev2
# -----------------------------------------------------------------------------
# Addresses the self-prediction problem in the original construct. The original
# responder score is the mean Blom-z of the defining features averaged ACROSS
# the two maternal draws (PregEarly + MatBirth), so the pre-vaccination draw
# contributes to roughly half of the outcome that pre-vaccination serology is
# then used to predict. These functions instead score the RISE between the two
# draws, so the outcome is a vaccine-response quantity and the pre-vaccination
# draw is a genuinely antecedent predictor.
#
# Because log_assay_value is on a log10 scale, (MatBirth - PregEarly) is the
# log10 fold-rise; this also aligns the effect-size unit with the fold-change
# convention the reviewer asked for in analysis A1 (comment C15).
#
# IMPORTANT STATISTICAL CAVEAT, carried in the documentation deliberately:
# regressing a change score on its own baseline induces a negative association
# through mathematical coupling and regression to the mean, even under the null.
# The direction of that artefact is "high baseline -> smaller rise". So a
# POSITIVE baseline->High-rise association is conservative (it runs against the
# artefact), whereas a NEGATIVE one must not be interpreted without a
# coupling-aware sensitivity analysis. Predictors that are the same antigen and
# analyte as a defining feature are the most exposed to this; see
# build_predictor_exclusions() for removing them.
# =============================================================================

#' Subject x feature matrix of Blom-standardised log10 fold-rises between two
#' visits, for a set of defining features. Standardisation is within feature,
#' so when this is called on an arm-filtered frame the ranks are within-arm.
#' Returns a data.frame: subject_accession + one column per feature (z of delta),
#' plus attributes carrying the raw (unstandardised) deltas for reporting.
maternal_delta_matrix <- function(data_raw, visit_from, visit_to, feats) {
  avail <- sort(unique(as.character(data_raw$feature)))
  rf <- if (exists("resolve_feats", mode = "function"))
    resolve_feats(feats, avail) else intersect(feats, avail)
  d <- data_raw[data_raw$visit_name %in% c(visit_from, visit_to) &
                  as.character(data_raw$feature) %in% rf,
                c("subject_accession", "feature", "visit_name", "log_assay_value")]
  if (!nrow(d)) return(data.frame(subject_accession = character()))
  d$feature    <- as.character(d$feature)
  d$visit_name <- as.character(d$visit_name)
  agg <- stats::aggregate(log_assay_value ~ subject_accession + feature + visit_name,
                          d, FUN = function(z) mean(z, na.rm = TRUE))
  w <- as.data.frame(tidyr::pivot_wider(
    agg, id_cols = c("subject_accession", "feature"),
    names_from = "visit_name", values_from = "log_assay_value"))
  if (!all(c(visit_from, visit_to) %in% names(w)))
    return(data.frame(subject_accession = character()))
  w$delta <- w[[visit_to]] - w[[visit_from]]          # log10 fold-rise
  w <- w[is.finite(w$delta), , drop = FALSE]
  if (!nrow(w)) return(data.frame(subject_accession = character()))
  w$z <- stats::ave(w$delta, w$feature, FUN = .blom)

  Z <- as.data.frame(tidyr::pivot_wider(
    w, id_cols = "subject_accession", names_from = "feature", values_from = "z"))
  D <- as.data.frame(tidyr::pivot_wider(
    w, id_cols = "subject_accession", names_from = "feature", values_from = "delta"))
  attr(Z, "raw_delta") <- D
  attr(Z, "visit_from") <- visit_from
  attr(Z, "visit_to")   <- visit_to
  Z
}

#' Build the within-arm Low/High RISE-responder table from the delta matrix.
#' Same return contract as build_maternal_responder_class(): one row per mother
#' with subject_accession, responder (factor Low<High), score, method.
#' `min_features` is the number of defining features with a complete draw pair
#' that a mother must have to be classified at all.
build_maternal_delta_responder_class <- function(data_raw, visit_from, visit_to,
                                                  resp_feats, min_features = 2L,
                                                  has_cluster = requireNamespace("cluster", quietly = TRUE),
                                                  min_pam_n = 20L) {
  empty <- data.frame(subject_accession = character(), responder = character(),
                      score = numeric(), method = character(), n_feat = integer(),
                      stringsAsFactors = FALSE)
  Z <- maternal_delta_matrix(data_raw, visit_from, visit_to, resp_feats)
  if (!nrow(Z)) return(empty)
  fcols <- setdiff(names(Z), "subject_accession")
  if (!length(fcols)) return(empty)

  M <- as.matrix(Z[, fcols, drop = FALSE])
  n_feat <- rowSums(is.finite(M))
  keep <- n_feat >= min_features
  Z <- Z[keep, , drop = FALSE]; M <- M[keep, , drop = FALSE]
  n_feat <- n_feat[keep]
  if (!nrow(Z)) return(empty)

  score <- rowMeans(M, na.rm = TRUE)

  lab <- rep(NA_character_, length(score)); method <- NA_character_
  if (has_cluster && nrow(M) >= min_pam_n) {
    X <- M; X[!is.finite(X)] <- 0   # feature-wise Blom median is 0 by construction
    pamfit <- tryCatch(cluster::pam(X, k = 2), error = function(e) NULL)
    if (!is.null(pamfit)) {
      hi <- which.max(tapply(score, pamfit$clustering, mean))
      lab <- ifelse(pamfit$clustering == hi, "High", "Low")
      method <- "PAM-delta"
    }
  }
  if (all(is.na(lab))) {
    lab <- ifelse(score >= stats::median(score, na.rm = TRUE), "High", "Low")
    method <- "median-delta"
  }

  out <- data.frame(subject_accession = Z$subject_accession,
                    responder = factor(lab, levels = c("Low", "High")),
                    score = as.numeric(score), method = method,
                    n_feat = as.integer(n_feat), stringsAsFactors = FALSE)
  attr(out, "delta_matrix") <- Z
  out
}

#' Per-subject raw log10 fold-rise summary, for reporting the construct itself
#' (e.g. "Tdap-IPV mothers rose, TT mothers did not"). Returns one row per
#' subject x feature with the raw delta, so it can be summarised by arm.
maternal_delta_long <- function(data_raw, visit_from, visit_to, feats) {
  Z <- maternal_delta_matrix(data_raw, visit_from, visit_to, feats)
  D <- attr(Z, "raw_delta")
  if (is.null(D) || !nrow(D)) return(data.frame())
  fcols <- setdiff(names(D), "subject_accession")
  out <- stats::reshape(D, direction = "long", varying = list(fcols),
                        v.names = "delta_log10", timevar = "feature",
                        times = fcols, idvar = "subject_accession")
  rownames(out) <- NULL
  out[is.finite(out$delta_log10), , drop = FALSE]
}


# =============================================================================
# 5. ANTIGEN CLASSES AND PREDICTOR-SET CONSTRUCTION  -- added 2026-09-22
# -----------------------------------------------------------------------------
# Addresses the residual same-antigen circularity. Excluding only the three
# defining TOTAL IgG measures leaves their own IgG1/IgG3 in the predictor pool,
# and those are the subclasses that carry most of the total-IgG signal, so the
# "independent signature" was largely same-antigen information.
#
# The taxonomy below is the one agreed for A3 rev2:
#   pertussis_vaccine      PT, FHA, PRN  -- defining antigens, in Tdap-IPV
#   pertussis_nonvaccine   FIM           -- pertussis antigen NOT in the vaccine
#   nonpertussis_shared    TT            -- tetanus toxoid: in BOTH arms' vaccines
#   nonpertussis_tdap      DT, IPV1-3    -- in Tdap-IPV only
# =============================================================================

ANTIGEN_CLASS_MAP <- list(
  pertussis_vaccine    = c("PT", "FHA", "PRN"),
  pertussis_nonvaccine = c("FIM"),
  nonpertussis_shared  = c("TT"),
  nonpertussis_tdap    = c("DT", "IPV", "IPV1", "IPV2", "IPV3"))

#' Split a feature name "ANTIGEN_ANALYTE" into its parts.
split_feature <- function(feat) {
  f <- as.character(feat)
  data.frame(feature = f,
             antigen = sub("_.*$", "", f),
             analyte = sub("^[^_]*_", "", f),
             stringsAsFactors = FALSE)
}

#' Tag each feature with its antigen class per ANTIGEN_CLASS_MAP.
classify_antigen_group <- function(feat, class_map = ANTIGEN_CLASS_MAP) {
  sp <- split_feature(feat)
  ag <- toupper(sp$antigen)
  sp$antigen_class <- NA_character_
  for (cl in names(class_map))
    sp$antigen_class[ag %in% toupper(class_map[[cl]])] <- cl
  sp$antigen_class[is.na(sp$antigen_class)] <- "other"
  sp$pertussis_related <- sp$antigen_class %in%
    c("pertussis_vaccine", "pertussis_nonvaccine")
  sp
}

#' Build the exclusion vector for build_maternal_serology_matrix().
#'
#' Default (A3 rev2 primary specification): drop the total IgG, IgG1 and IgG3 of
#' the three DEFINING antigens (PT/FHA/PRN) -- i.e. the analytes that carry the
#' score's own signal -- while retaining their remaining analytes (IgG2, IgG4,
#' FcgR binding, ADCD/ADCP/ADNP), and retain FIM, DT and TT in full.
#'
#' `include_ipv` defaults to TRUE. IPV is a Tdap-IPV component and is not
#' pertussis-related, so it is kept in its own antigen class rather than being
#' dropped: in the observed results the non-pertussis antigens (DT and IPV)
#' carry the largest share of the pre-vaccination signature, which is itself the
#' informative finding -- excluding IPV would hide the evidence that the signal
#' is a general baseline-antibody effect rather than pertussis-specific memory.
#' Set include_ipv = FALSE for a pool in which tetanus toxoid is the only
#' vaccine-component antigen.
#'
#' `drop_defining_antigens_entirely = TRUE` gives the strictest specification:
#' no PT/FHA/PRN feature of any analyte survives. Useful as a bound on how much
#' of the signal is same-antigen information.
build_predictor_exclusions <- function(data_raw,
                                       strip_antigens = c("PT", "FHA", "PRN"),
                                       strip_analytes = c("IgG", "IgG1", "IgG3"),
                                       never_antigens = c("ACT", "PENTAMER"),
                                       include_ipv = TRUE,
                                       drop_defining_antigens_entirely = FALSE) {
  av <- unique(as.character(data_raw$feature))
  sp <- split_feature(av)
  ag <- toupper(sp$antigen); an <- toupper(sp$analyte)

  excl <- rep(FALSE, length(av))
  excl <- excl | ag %in% toupper(never_antigens)
  if (drop_defining_antigens_entirely) {
    excl <- excl | ag %in% toupper(strip_antigens)
  } else {
    excl <- excl | (ag %in% toupper(strip_antigens) & an %in% toupper(strip_analytes))
  }
  if (!include_ipv) excl <- excl | grepl("^IPV", ag)
  sort(av[excl])
}

#' Summarise a predictor matrix by antigen class and analyte, so the composition
#' of the retained feature pool is reportable rather than implicit.
describe_predictor_pool <- function(W, id = "subject_accession") {
  feats <- setdiff(names(W), id)
  if (!length(feats)) return(data.frame())
  base <- sub("@.*$", "", feats)
  cg <- classify_antigen_group(unique(base))
  sp <- data.frame(feature = feats, base = base, stringsAsFactors = FALSE)
  sp <- merge(sp, cg, by.x = "base", by.y = "feature", all.x = TRUE)
  tb <- as.data.frame(table(antigen_class = sp$antigen_class,
                            antigen = sp$antigen), stringsAsFactors = FALSE)
  tb <- tb[tb$Freq > 0, , drop = FALSE]
  tb[order(tb$antigen_class, -tb$Freq), , drop = FALSE]
}


# =============================================================================
# 6. BASELINE-ADJUSTED (COUPLING-FREE) RESPONSE CLASSIFICATION
# -----------------------------------------------------------------------------
# Added 2026-09-22 after the rev2 results showed that essentially the whole
# pre-vaccination signature runs in the direction "higher baseline antibody ->
# smaller rise" (18 of the top 20 univariate AUCs below 0.5; ~80% of the
# coefficient mass negative). That is the same direction as the mathematical
# coupling between a change score and its own baseline, so a raw-delta outcome
# cannot separate a genuine biological ceiling from the artefact.
#
# The standard remedy is to model the follow-up value conditional on baseline
# (ANCOVA) rather than the raw change. Here that means: per defining feature,
# regress the delivery value on the pre-vaccination value, take the residual,
# and score mothers on the mean Blom-standardised residual. The residual is
# "response relative to what this mother's own baseline predicts", so
# same-antigen coupling is removed by construction and the remaining question --
# do OTHER pre-vaccination features still predict the response? -- is asked
# cleanly.
#
# Interpreting the comparison with build_maternal_delta_responder_class():
#   * signature survives on residuals  -> the signal is not merely same-antigen
#     ceiling; other baseline features carry independent information
#   * signature collapses toward 0.5   -> the raw-delta result was the coupling
#     plus a same-antigen ceiling, and should be reported as such
# =============================================================================

#' Subject x feature matrix of Blom-standardised baseline-adjusted responses:
#' the residual of visit_to regressed on visit_from, per feature.
maternal_adjusted_matrix <- function(data_raw, visit_from, visit_to, feats) {
  avail <- sort(unique(as.character(data_raw$feature)))
  rf <- if (exists("resolve_feats", mode = "function"))
    resolve_feats(feats, avail) else intersect(feats, avail)
  d <- data_raw[data_raw$visit_name %in% c(visit_from, visit_to) &
                  as.character(data_raw$feature) %in% rf,
                c("subject_accession", "feature", "visit_name", "log_assay_value")]
  if (!nrow(d)) return(data.frame(subject_accession = character()))
  d$feature <- as.character(d$feature); d$visit_name <- as.character(d$visit_name)
  agg <- stats::aggregate(log_assay_value ~ subject_accession + feature + visit_name,
                          d, FUN = function(z) mean(z, na.rm = TRUE))
  w <- as.data.frame(tidyr::pivot_wider(
    agg, id_cols = c("subject_accession", "feature"),
    names_from = "visit_name", values_from = "log_assay_value"))
  if (!all(c(visit_from, visit_to) %in% names(w)))
    return(data.frame(subject_accession = character()))
  w <- w[is.finite(w[[visit_from]]) & is.finite(w[[visit_to]]), , drop = FALSE]
  if (!nrow(w)) return(data.frame(subject_accession = character()))

  w$resid <- NA_real_
  for (f in unique(w$feature)) {
    ix <- which(w$feature == f)
    if (length(ix) < 5L) next
    fit <- tryCatch(stats::lm(w[[visit_to]][ix] ~ w[[visit_from]][ix]),
                    error = function(e) NULL)
    if (is.null(fit)) next
    w$resid[ix] <- as.numeric(stats::residuals(fit))
  }
  w <- w[is.finite(w$resid), , drop = FALSE]
  if (!nrow(w)) return(data.frame(subject_accession = character()))
  w$z <- stats::ave(w$resid, w$feature, FUN = .blom)
  Z <- as.data.frame(tidyr::pivot_wider(
    w, id_cols = "subject_accession", names_from = "feature", values_from = "z"))
  attr(Z, "adjusted_for") <- visit_from
  Z
}

#' Within-arm Low/High class from the baseline-adjusted response. Same return
#' contract as build_maternal_delta_responder_class().
build_maternal_adjusted_responder_class <- function(data_raw, visit_from, visit_to,
                                                     resp_feats, min_features = 2L,
                                                     has_cluster = requireNamespace("cluster", quietly = TRUE),
                                                     min_pam_n = 20L) {
  empty <- data.frame(subject_accession = character(), responder = character(),
                      score = numeric(), method = character(), n_feat = integer(),
                      stringsAsFactors = FALSE)
  Z <- maternal_adjusted_matrix(data_raw, visit_from, visit_to, resp_feats)
  if (!nrow(Z)) return(empty)
  fcols <- setdiff(names(Z), "subject_accession")
  if (!length(fcols)) return(empty)
  M <- as.matrix(Z[, fcols, drop = FALSE])
  n_feat <- rowSums(is.finite(M))
  keep <- n_feat >= min_features
  Z <- Z[keep, , drop = FALSE]; M <- M[keep, , drop = FALSE]; n_feat <- n_feat[keep]
  if (!nrow(Z)) return(empty)
  score <- rowMeans(M, na.rm = TRUE)

  lab <- rep(NA_character_, length(score)); method <- NA_character_
  if (has_cluster && nrow(M) >= min_pam_n) {
    X <- M; X[!is.finite(X)] <- 0
    pamfit <- tryCatch(cluster::pam(X, k = 2), error = function(e) NULL)
    if (!is.null(pamfit)) {
      hi <- which.max(tapply(score, pamfit$clustering, mean))
      lab <- ifelse(pamfit$clustering == hi, "High", "Low"); method <- "PAM-adjusted"
    }
  }
  if (all(is.na(lab))) {
    lab <- ifelse(score >= stats::median(score, na.rm = TRUE), "High", "Low")
    method <- "median-adjusted"
  }
  out <- data.frame(subject_accession = Z$subject_accession,
                    responder = factor(lab, levels = c("Low", "High")),
                    score = as.numeric(score), method = method,
                    n_feat = as.integer(n_feat), stringsAsFactors = FALSE)
  attr(out, "adjusted_matrix") <- Z
  out
}


# =============================================================================
# 7. GENERAL-FACTOR COLLAPSE TEST
# -----------------------------------------------------------------------------
# The rev2 signature put ~45% of its coefficient mass on non-pertussis antigens
# (DT, IPV) and ran almost entirely in one direction. That pattern is what a
# single general "how much antibody does this mother have at baseline" factor
# would produce. This test collapses the whole predictor pool to ONE composite
# -- the mother's mean Blom-z across every retained baseline feature -- and asks
# how much of the penalised model's discrimination it reproduces on its own.
#
# If the composite alone approaches the full model's CV-AUC, the "panel-wide
# signature" is one general factor wearing many coefficients, and should be
# reported that way rather than as a multi-analyte signature.
# =============================================================================

general_factor_test <- function(W, class_tbl, id = "subject_accession") {
  feats <- setdiff(names(W), id)
  if (!length(feats)) return(NULL)
  m <- merge(W, class_tbl[, c(id, "responder")], by = id)
  M <- as.matrix(m[, feats, drop = FALSE])
  composite <- rowMeans(M, na.rm = TRUE)
  auc <- auc_binary(composite, m$responder)
  pc1_auc <- NA_real_; pc1_var <- NA_real_
  X <- M; for (j in seq_len(ncol(X))) {
    v <- X[, j]; mu <- mean(v[is.finite(v)], na.rm = TRUE)
    v[!is.finite(v)] <- if (is.finite(mu)) mu else 0; X[, j] <- v
  }
  pc <- tryCatch(stats::prcomp(X, center = TRUE, scale. = FALSE), error = function(e) NULL)
  if (!is.null(pc)) {
    pc1_auc <- auc_binary(pc$x[, 1], m$responder)
    pc1_var <- summary(pc)$importance[2, 1]
  }
  list(n = nrow(m), n_feat = length(feats),
       composite_auc = auc,
       pc1_auc = pc1_auc, pc1_var_explained = pc1_var,
       composite = composite, responder = m$responder)
}


# =============================================================================
# 8. CEILING DECOMPOSITION  -- added 2026-09-22
# -----------------------------------------------------------------------------
# The rev2 results established that a mother's pre-vaccination level strongly
# predicts a SMALLER fold-rise (Spearman -0.74 PT, -0.73 FHA within Tdap-IPV,
# against only -0.15 in TT), and that nothing predicts the response once it is
# taken relative to her own baseline (S5 CV-AUC 0.476).
#
# That leaves the question the manuscript actually needs answered, which no
# fold-change analysis can address: a constraint on FOLD-RISE is not the same as
# a constraint on the ABSOLUTE titre reached at delivery, and it is the absolute
# delivery titre -- not the fold-change -- that is transferred to the infant and
# determines protection.
#
# On a log scale, delivery = baseline + delta. Regressing delivery on baseline
# gives a slope b that decomposes the ceiling directly:
#
#   b ~ 1   no convergence: the head start carries through in full; mothers who
#           start highest still finish highest, and the negative baseline-delta
#           correlation is merely the arithmetic of a change score.
#   0<b<1   partial convergence: starting higher still helps at delivery, but
#           less than proportionally. Report b as the degree of catch-up.
#   b ~ 0   complete convergence: delivery titre is independent of where the
#           mother started -- vaccination equalises. Clinically the strongest
#           possible version of the result, and it would mean the "low
#           responder" phenotype has no consequence for the infant.
#   b < 0   overshoot: mothers who started lowest finish highest.
#
# Note b is itself attenuated by measurement error in the baseline
# (regression dilution), which biases b toward 0 and so toward the convergence
# reading. The returned `slope_ci` should be read with that in mind, and a
# strong convergence claim wants a reliability estimate for the baseline assay.
# =============================================================================

#' Per-feature regression of the delivery value on the pre-vaccination value,
#' with the fold-rise correlation alongside, for one arm's data.
#' Returns one row per defining feature.
ceiling_decomposition <- function(data_raw, visit_from, visit_to, feats) {
  avail <- sort(unique(as.character(data_raw$feature)))
  rf <- if (exists("resolve_feats", mode = "function"))
    resolve_feats(feats, avail) else intersect(feats, avail)
  d <- data_raw[data_raw$visit_name %in% c(visit_from, visit_to) &
                  as.character(data_raw$feature) %in% rf,
                c("subject_accession", "feature", "visit_name", "log_assay_value")]
  if (!nrow(d)) return(data.frame())
  d$feature <- as.character(d$feature); d$visit_name <- as.character(d$visit_name)
  agg <- stats::aggregate(log_assay_value ~ subject_accession + feature + visit_name,
                          d, FUN = function(z) mean(z, na.rm = TRUE))
  w <- as.data.frame(tidyr::pivot_wider(
    agg, id_cols = c("subject_accession", "feature"),
    names_from = "visit_name", values_from = "log_assay_value"))
  if (!all(c(visit_from, visit_to) %in% names(w))) return(data.frame())
  w <- w[is.finite(w[[visit_from]]) & is.finite(w[[visit_to]]), , drop = FALSE]
  if (!nrow(w)) return(data.frame())

  out <- lapply(sort(unique(w$feature)), function(f) {
    x <- w[[visit_from]][w$feature == f]
    y <- w[[visit_to]][w$feature == f]
    if (length(x) < 10L) return(NULL)
    fit <- tryCatch(stats::lm(y ~ x), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    ci <- tryCatch(stats::confint(fit)[2, ], error = function(e) c(NA_real_, NA_real_))
    # test of b = 1 (no convergence)
    b  <- unname(stats::coef(fit)[2])
    se <- summary(fit)$coefficients[2, 2]
    p1 <- tryCatch(2 * stats::pt(abs((b - 1) / se), df = stats::df.residual(fit),
                                 lower.tail = FALSE), error = function(e) NA_real_)
    data.frame(
      feature        = f,
      n              = length(x),
      slope          = round(b, 3),
      slope_lo       = round(ci[1], 3),
      slope_hi       = round(ci[2], 3),
      p_slope_vs_1   = signif(p1, 3),
      r2             = round(summary(fit)$r.squared, 3),
      r_base_delivery= round(stats::cor(x, y, method = "spearman"), 3),
      r_base_rise    = round(stats::cor(x, y - x, method = "spearman"), 3),
      median_base    = round(stats::median(x), 3),
      median_delivery= round(stats::median(y), 3),
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out[!vapply(out, is.null, logical(1))])
  if (is.null(out)) return(data.frame())
  rownames(out) <- NULL
  out
}


# =============================================================================
# 9. FIGURE 4 PANELS AND ASSEMBLY  -- added 2026-09-22
# -----------------------------------------------------------------------------
# The v24 Figure 4 was composed by hand from knitted panels; there is no
# figure-assembly script in the project. These functions build the two
# publication panels and compose them, so the figure is reproducible from code
# and can be regenerated when numbers change.
#
# Panel A  the maternal response and its negative control (was Figure R1)
# Panel B  the ceiling: delivery against pre-vaccination titre (was Figure R2)
#
# DESIGN NOTE on panel B. The in-document diagnostic (chunk `ceiling-fig`) uses
# facet_grid(arm ~ antigen), which puts the two arms in separate rows. For
# publication the arms are OVERLAID in the same axes with the fitted line
# coloured by arm, because the finding IS the difference in slope: seeing a flat
# Tdap-IPV line against a steep tetanus-toxoid line in one panel makes the
# convergence legible at a glance, whereas separate rows require the reader to
# compare gradients across panels. It also collapses a 2x3 grid to 1x3, which
# lets both panels stack inside a single-column figure.
# =============================================================================

ARM_COLOURS <- c(TdaP = "#1b5aa0", TT = "#c0297a")
ARM_LABELS  <- c(TdaP = "Tdap-IPV", TT = "Tetanus toxoid")

#' Tidy antigen label: "PT_IgG" -> "PT", ordered PT, FHA, PRN.
.antigen_factor <- function(x) {
  a <- sub("_.*$", "", as.character(x))
  factor(a, levels = intersect(c("PT", "FHA", "PRN"), unique(a)))
}

#' Panel A -- log10 fold-rise by arm and antigen, with the no-vaccine arm as a
#' visible negative control. `dl` is the output of maternal_delta_long() with an
#' `arm_name` column added.
fig_response_panel <- function(dl, base_size = 9) {
  d <- dl
  d$antigen <- .antigen_factor(d$feature)
  d$arm <- factor(ARM_LABELS[as.character(d$arm_name)],
                  levels = unname(ARM_LABELS[c("TdaP", "TT")]))
  cols <- stats::setNames(unname(ARM_COLOURS[c("TdaP", "TT")]),
                          unname(ARM_LABELS[c("TdaP", "TT")]))
  # median fold-change annotation, per facet
  ann <- stats::aggregate(delta_log10 ~ antigen + arm, d,
                          FUN = function(z) stats::median(z, na.rm = TRUE))
  ann$lab <- sprintf("%.1f\u00d7", 10^ann$delta_log10)

  ggplot2::ggplot(d, ggplot2::aes(arm, delta_log10, fill = arm)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "grey45", linewidth = .3) +
    ggplot2::geom_violin(alpha = .45, colour = NA, width = .85) +
    ggplot2::geom_boxplot(width = .15, outlier.size = .3, linewidth = .3) +
    ggplot2::geom_text(data = ann,
                       ggplot2::aes(x = arm, y = delta_log10, label = lab),
                       inherit.aes = FALSE, vjust = -0.9, hjust = -0.35,
                       size = base_size / 3.4, colour = "grey20") +
    ggplot2::facet_wrap(~ antigen, nrow = 1) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::labs(x = NULL,
                  y = expression(atop("response", log[10]~fold-rise))) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "grey93",
                                                            colour = "grey70"),
                   strip.text = ggplot2::element_text(face = "bold"),
                   axis.text.x = ggplot2::element_text(size = base_size * .95))
}

#' Panel B -- delivery against pre-vaccination value, arms overlaid, with the
#' fitted slope annotated per arm. `cf` needs columns subject_accession,
#' feature, base, deliv, arm_name; `cd` is ceiling_decomposition() output with
#' an `arm_name` column (used for the slope labels).
#'
#' SCALES. Both axes are forced to a COMMON range and the aspect ratio is fixed
#' at 1, so the dashed identity line really is at 45 degrees and vertical
#' distance above it reads directly as the fold-rise. Free or unequal scales
#' would let the identity line appear at an arbitrary angle, which in a figure
#' whose whole point is the gradient relative to that line would be actively
#' misleading.
fig_ceiling_panel <- function(cf, cd, base_size = 9) {
  d <- cf
  d$antigen <- .antigen_factor(d$feature)
  d$arm <- factor(ARM_LABELS[as.character(d$arm_name)],
                  levels = unname(ARM_LABELS[c("TdaP", "TT")]))
  cols <- stats::setNames(unname(ARM_COLOURS[c("TdaP", "TT")]),
                          unname(ARM_LABELS[c("TdaP", "TT")]))

  rng <- range(c(d$base, d$deliv), na.rm = TRUE, finite = TRUE)
  pad <- diff(rng) * 0.04
  lims <- c(rng[1] - pad, rng[2] + pad)

  p <- ggplot2::ggplot(d, ggplot2::aes(base, deliv, colour = arm, fill = arm)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                         colour = "grey55", linewidth = .3) +
    ggplot2::geom_point(alpha = .35, size = .55, stroke = 0) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                         linewidth = .7, alpha = .18) +
    ggplot2::facet_wrap(~ antigen, nrow = 1) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::coord_fixed(ratio = 1, xlim = lims, ylim = lims, expand = FALSE) +
    ggplot2::labs(x = expression(pre-vaccination~(log[10])),
                  y = expression(delivery~(log[10]))) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "grey93",
                                                            colour = "grey70"),
                   strip.text = ggplot2::element_text(face = "bold"),
                   legend.position = "bottom",
                   legend.key.size = grid::unit(.35, "cm"),
                   legend.margin = ggplot2::margin(t = -4))

  if (!is.null(cd) && nrow(cd)) {
    lab <- cd
    lab$antigen <- .antigen_factor(lab$feature)
    lab$arm <- factor(ARM_LABELS[as.character(lab$arm_name)],
                      levels = unname(ARM_LABELS[c("TdaP", "TT")]))
    lab$txt <- sprintf("b = %.2f", lab$slope)
    # place labels in data coordinates, stacked in the upper-left of each facet
    lab$x <- lims[1] + diff(lims) * 0.04
    lab$y <- lims[2] - diff(lims) *
      ifelse(lab$arm == unname(ARM_LABELS["TdaP"]), 0.06, 0.15)
    p <- p + ggplot2::geom_text(
      data = lab, ggplot2::aes(x = x, y = y, label = txt, colour = arm),
      inherit.aes = FALSE, hjust = 0, size = base_size / 3.4,
      show.legend = FALSE)
  }
  p
}

#' Compose the two panels into one figure, tagged A and B, and optionally write
#' it out. Uses patchwork, falling back to cowplot then gridExtra, so it works
#' whichever of those is installed.
#' `heights` is the relative height of panel A to panel B.
compose_figure4 <- function(pA, pB, file_stem = NULL, dir = "figures",
                            width = 6.5, height = 5.2, dpi = 400,
                            heights = c(1, 1.35), formats = c("png", "pdf")) {
  combined <- NULL; engine <- NA_character_
  if (requireNamespace("patchwork", quietly = TRUE)) {
    combined <- patchwork::wrap_plots(pA, pB, ncol = 1, heights = heights) +
      patchwork::plot_annotation(tag_levels = "A")
    engine <- "patchwork"
  } else if (requireNamespace("cowplot", quietly = TRUE)) {
    combined <- cowplot::plot_grid(pA, pB, ncol = 1, rel_heights = heights,
                                   labels = c("A", "B"), label_size = 11)
    engine <- "cowplot"
  } else if (requireNamespace("gridExtra", quietly = TRUE)) {
    combined <- gridExtra::arrangeGrob(pA, pB, ncol = 1, heights = heights)
    engine <- "gridExtra (no panel tags -- install patchwork for A/B labels)"
  } else {
    stop("Need one of patchwork, cowplot or gridExtra to compose the figure.",
         call. = FALSE)
  }
  written <- character()
  if (!is.null(file_stem)) {
    if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
    for (fmt in formats) {
      f <- file.path(dir, paste0(file_stem, ".", fmt))
      ok <- tryCatch({
        ggplot2::ggsave(f, combined, width = width, height = height,
                        dpi = dpi, units = "in")
        TRUE }, error = function(e) { warning("ggsave failed for ", f, ": ",
                                              conditionMessage(e)); FALSE })
      if (ok) written <- c(written, f)
    }
  }
  list(plot = combined, engine = engine, files = written)
}
