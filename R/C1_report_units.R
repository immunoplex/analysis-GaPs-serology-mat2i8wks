## =============================================================================
## C1_report_units.R — one definition of how effects and p-values are reported
## -----------------------------------------------------------------------------
## Register A1, reviewer comments C9 and C15.
##
## THE PROBLEM THIS SOLVES
##
## v24 reported the same quantities two ways in different places:
##
##   MULTIPLICITY  Benjamini-Hochberg in the Figure 1 forest legend (families of
##                 3, 6, 4 and 4 tests) but Bonferroni in the bubble legend and
##                 in Methods for the 8-week feature-wide comparison. That is
##                 backwards: Bonferroni was applied to the LARGEST and most
##                 correlated family (~59 features) and BH to the small
##                 pre-specified ones, which is where the conservatism costs
##                 least.
##   UNITS         Methods states effects are summarised "as the median log10
##                 difference and fold-difference in both representations", and
##                 the text then alternates between them -- 32 log10 mentions
##                 interleaved with scattered fold-changes.
##
## Reporting both in Methods is what licensed the drift. These helpers make the
## convention executable so text, tables and figures cannot disagree again.
##
## THE CONVENTION
##
##  1. MULTIPLICITY: Benjamini-Hochberg throughout, with the family declared
##     wherever an adjusted p appears. Never Bonferroni.
##  2. UNITS: fold-change is the reported effect size for anything measured on
##     a concentration or titre scale. log10 is retained ONLY where the
##     quantity is inherently a log-scale coefficient (a regression slope) or a
##     per-antibody residual -- see the warning in fold_from_log10().
##  3. A fold-change below 1 is expressed as "n-fold lower", not as "0.4-fold".
## =============================================================================


## ---- units ------------------------------------------------------------------

#' Convert a difference on the log10 scale to a fold-change.
#'
#' A difference of d in log10 units is a 10^d ratio of geometric means, so this
#' is exact for concentrations and titres.
#'
#' DO NOT USE ON PER-ANTIBODY (STANDARDISED) EFFECTS. A standardised value is a
#' residual on matched total IgG, so 10^(difference in residuals) is a ratio of
#' ratios -- the fold-change of a quantity that is not itself measured. Calling
#' it a "fold-change" would imply a concentration ratio that does not exist.
#' Per-antibody effects stay on the log10 scale, or are expressed in SD units,
#' and the text says which. `allow_residual = TRUE` overrides the guard only if
#' you have decided to report it as "fold-change relative to matched total IgG"
#' and have said so explicitly in the legend.
fold_from_log10 <- function(d, residual_scale = FALSE, allow_residual = FALSE) {
  if (isTRUE(residual_scale) && !isTRUE(allow_residual))
    stop("fold_from_log10(): refusing to convert a per-antibody (residual) ",
         "effect to a fold-change. 10^(difference in residuals) is a ratio of ",
         "ratios, not a concentration ratio. Report it on the log10 scale, or ",
         "pass allow_residual = TRUE and state in the legend that it is a ",
         "fold-change relative to matched total IgG.", call. = FALSE)
  10^d
}

#' Format a fold-change for text, tables and legends.
#'
#' Values below 1 are inverted and labelled "lower", because "0.41-fold higher"
#' is read wrongly more often than it is read right.
#'
#' @param fold fold-change (ratio), or pass `log10_diff` instead
#' @param digits significant digits
#' @param direction append "higher"/"lower"
#' @param ref name of the comparator, e.g. "than tetanus toxoid"
fmt_fold <- function(fold = NULL, log10_diff = NULL, digits = 2,
                     direction = TRUE, ref = NULL) {
  if (is.null(fold)) {
    if (is.null(log10_diff)) stop("supply fold or log10_diff", call. = FALSE)
    fold <- 10^log10_diff
  }
  out <- vapply(seq_along(fold), function(i) {
    f <- fold[i]
    if (!is.finite(f) || f <= 0) return(NA_character_)
    up <- f >= 1
    val <- if (up) f else 1 / f
    txt <- sprintf("%.*g-fold", digits, val)
    if (direction) txt <- paste(txt, if (up) "higher" else "lower")
    if (!is.null(ref) && nzchar(ref)) txt <- paste(txt, ref)
    txt
  }, character(1))
  out
}

#' The paired text a Results sentence usually wants: fold-change with the log10
#' difference in parentheses, for readers who need the model scale.
#'
#' Use this ONCE per Results section, not on every value -- the point of A1 is
#' to stop the text alternating between units. Default is fold-change only.
fmt_effect <- function(log10_diff, show_log10 = FALSE, digits = 2, ref = NULL) {
  f <- fmt_fold(log10_diff = log10_diff, digits = digits, ref = ref)
  if (!show_log10) return(f)
  sprintf("%s (%+.*f log10)", f, max(2, digits), log10_diff)
}


## ---- multiplicity -----------------------------------------------------------

#' Benjamini-Hochberg within a declared family.
#'
#' `family` names the set the correction is taken over, and is REQUIRED. An
#' adjusted p-value without its family is uninterpretable, and the absence of
#' that label is how the two conventions coexisted in v24 unnoticed.
#'
#' @param p raw p-values
#' @param family a single string naming the family, or a vector the same length
#'   as p giving each test's family (correction is then applied within each)
#' @return data frame with p, family, p_adj, n_in_family
bh_adjust <- function(p, family) {
  if (missing(family) || is.null(family) || !length(family))
    stop("bh_adjust(): `family` is required. An adjusted p-value without its ",
         "family is uninterpretable.", call. = FALSE)
  fam <- if (length(family) == 1L) rep(as.character(family), length(p))
         else as.character(family)
  if (length(fam) != length(p))
    stop("bh_adjust(): family must be length 1 or length(p).", call. = FALSE)
  out <- data.frame(p = p, family = fam, p_adj = NA_real_,
                    n_in_family = NA_integer_, stringsAsFactors = FALSE)
  for (f in unique(fam)) {
    ix <- which(fam == f)
    out$p_adj[ix] <- stats::p.adjust(p[ix], method = "BH")
    out$n_in_family[ix] <- length(ix)
  }
  out
}

#' Format an adjusted p-value, with the convention stated once.
fmt_p_adj <- function(p_adj) {
  ifelse(is.na(p_adj), "..",
  ifelse(p_adj < 0.0001, "<0.0001",
  ifelse(p_adj < 0.001, formatC(p_adj, format = "f", digits = 4),
         formatC(p_adj, format = "f", digits = 3))))
}

#' The sentence that must appear wherever adjusted p-values are reported.
#' Generated rather than typed, so every legend says the same thing.
bh_legend_text <- function(family_desc, n_tests = NULL) {
  sprintf(paste0("p-values are Benjamini-Hochberg adjusted within %s%s; ",
                 "adjusted p<0.05 is treated as significant."),
          family_desc,
          if (is.null(n_tests)) "" else sprintf(" (%d tests)", n_tests))
}


## ---- what changes when Bonferroni becomes BH --------------------------------

#' Report which cells change significance status on switching Bonferroni to BH.
#'
#' Harmonising onto BH is a LIBERALISATION: more results pass. That has to be
#' disclosed rather than quietly adopted, and the disclosure is much stronger if
#' it comes with the list. Run this on every table whose method changes, and
#' state in the response letter whether any CONCLUSION rests on a cell that
#' moved -- ideally none does.
#'
#' @param p raw p-values
#' @param family family label(s), as for bh_adjust()
#' @param labels optional row labels, e.g. paste(antigen, analyte)
bonferroni_to_bh_delta <- function(p, family, labels = NULL) {
  bh <- bh_adjust(p, family)
  bonf <- rep(NA_real_, length(p))
  for (f in unique(bh$family)) {
    ix <- which(bh$family == f)
    bonf[ix] <- pmin(1, p[ix] * length(ix))
  }
  d <- data.frame(
    label = if (is.null(labels)) seq_along(p) else labels,
    family = bh$family, n_in_family = bh$n_in_family,
    p_raw = signif(p, 3),
    p_bonferroni = signif(bonf, 3), p_bh = signif(bh$p_adj, 3),
    sig_bonferroni = !is.na(bonf) & bonf < 0.05,
    sig_bh = !is.na(bh$p_adj) & bh$p_adj < 0.05,
    stringsAsFactors = FALSE)
  d$status <- ifelse(d$sig_bh & !d$sig_bonferroni, "NEWLY significant under BH",
              ifelse(!d$sig_bh & d$sig_bonferroni, "lost under BH (should not occur)",
                     "unchanged"))
  attr(d, "summary") <- c(
    n = nrow(d),
    sig_bonferroni = sum(d$sig_bonferroni),
    sig_bh = sum(d$sig_bh),
    newly_significant = sum(d$status == "NEWLY significant under BH"))
  d[order(d$status != "NEWLY significant under BH", d$p_raw), , drop = FALSE]
}
