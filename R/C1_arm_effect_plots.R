## =============================================================================
## C1_arm_effect_plots.R — arm-effect panel plotting, rebuilt
## -----------------------------------------------------------------------------
## Replaces plot_arm_effect() as it stood inside C1_arm_contrast.Rmd.
##
## WHY REBUILD RATHER THAN PATCH
##
## The forensic run showed the old function was, in the end, working: ggplot
## built 53 of 53 rows with 10 analyte and 6 antigen labels. But getting to that
## answer took several rounds, and the reason is that the function made it hard
## to see what it was doing:
##
##   * SIZE CARRIED THE EFFECT. Bubble area encoded |effect|, so a panel whose
##     effects are all small rendered as uniformly tiny dots. When total IgG was
##     carried onto the per-antibody panel as RAW values, its large effects set
##     the top of the size scale and every residual column collapsed onto the
##     bottom of it -- visually indistinguishable from missing data. Diagnosing
##     "small" versus "absent" needed ggplot_build().
##   * `stroke` WAS MAPPED INSIDE aes(). Significance was encoded as a
##     continuous border width, which trains a scale and produces a meaningless
##     legend entry.
##   * DIRECTION WAS THREE CATEGORIES. Collapsing a signed effect into
##     Higher/Lower/None discards magnitude, which is then reintroduced through
##     size -- two aesthetics for one quantity.
##   * THE CAPTION WAS HARD-CODED to "log10 MFI", which is wrong on the
##     per-antibody scale.
##   * THE FUNCTION LIVED INSIDE AN Rmd, so it could not be sourced, tested, or
##     reused -- which is also why the forensics file could not run standalone.
##
## WHAT THIS DOES INSTEAD
##
## A tile panel is the primary form: signed effect as a diverging fill,
## significance as an explicit marker. Fill has no minimum-size problem, so a
## small effect is visibly small rather than invisible, and an absent cell is
## visibly absent. The bubble form is kept for continuity, rebuilt.
##
## Both are scale-aware: labels, legend titles and captions differ between the
## untransformed and per-antibody scales instead of asserting log10 MFI.
##
## CONTRACT. Both take the stats frame from compute_arm_effect(), needing:
##   antigen, analyte, effect_size, p_adj  and optionally significant, direction
## =============================================================================


## ---- shared helpers ---------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Scale-aware wording, so a per-antibody panel does not claim log10 MFI.
.ae_labels <- function(standstat = NULL) {
  per_ab <- identical(standstat, "standardized")
  list(
    unit = if (per_ab) "per-antibody (log10 MFI net of matched total IgG)"
           else "log10 MFI",
    fill = if (per_ab) "Effect (per-antibody)" else "Effect (log10 MFI)",
    size = if (per_ab) "|effect|, per-antibody" else "|effect|, log10 MFI",
    note = if (per_ab)
      paste("Per-antibody values remove antigen-specific total IgG, so effects",
            "are expected to be substantially smaller than on the untransformed",
            "scale. Total IgG and whole-bacterium readouts are absent by",
            "construction: neither can be expressed net of itself.")
      else "Untransformed log10 MFI.")
}

#' Significance stars from adjusted p, or NA where not testable.
.ae_stars <- function(p) {
  ifelse(is.na(p), "",
  ifelse(p < 0.001, "***",
  ifelse(p < 0.01,  "**",
  ifelse(p < 0.05,  "*", ""))))
}

#' Validate and normalise the stats frame. Fails with a specific message rather
#' than producing an empty panel, which is the failure mode this file exists to
#' make impossible.
.ae_prep <- function(stats_df, analyte_order = NULL, antigen_order = NULL) {
  need <- c("antigen", "analyte", "effect_size")
  miss <- setdiff(need, names(stats_df))
  if (length(miss))
    stop("arm-effect plot: stats frame is missing ", paste(miss, collapse = ", "),
         call. = FALSE)
  d <- as.data.frame(stats_df)
  if (!nrow(d)) stop("arm-effect plot: stats frame has no rows.", call. = FALSE)

  if (!"p_adj" %in% names(d)) d$p_adj <- NA_real_
  if (!"significant" %in% names(d))
    d$significant <- !is.na(d$p_adj) & d$p_adj < 0.05
  d$significant[is.na(d$significant)] <- FALSE

  ## Order axes by the supplied vectors where they overlap, then append anything
  ## else present -- so a feature new to the panel appears instead of vanishing.
  ord <- function(x, want) {
    lv <- unique(as.character(x))
    lv <- c(intersect(want, lv), setdiff(lv, want))
    factor(as.character(x), levels = lv)
  }
  d$analyte <- ord(d$analyte, if (is.null(analyte_order)) character() else analyte_order)
  d$antigen <- ord(d$antigen, if (is.null(antigen_order)) character() else antigen_order)

  d$abs_effect <- abs(d$effect_size)
  d$stars <- .ae_stars(d$p_adj)
  d
}

#' Symmetric fill limits about zero, so the diverging scale is honest, with a
#' floor so an all-tiny-effect panel is not scaled to noise.
.ae_fill_limits <- function(x, floor = 0.05) {
  m <- suppressWarnings(max(abs(x), na.rm = TRUE))
  if (!is.finite(m) || m <= 0) m <- floor
  c(-max(m, floor), max(m, floor))
}


## ---- primary form: tiles ----------------------------------------------------

#' Arm-effect tile panel.
#'
#' Signed effect as a diverging fill; adjusted significance as stars and a bold
#' outline. No size aesthetic, so a small effect renders as a pale tile rather
#' than an invisible dot, and a missing cell renders as an explicit gap.
#'
#' @param stats_df output of compute_arm_effect()
#' @param standstat "untransformed" or "standardized"; controls wording only
#' @param show_values print the effect value in each tile
arm_effect_tile <- function(stats_df, standstat = NULL,
                            analyte_order = NULL, antigen_order = NULL,
                            low = "#B2182B", mid = "grey95", high = "#2166AC",
                            show_values = FALSE, title = NULL,
                            family_label = "the antigen-by-analyte panel") {
  d <- .ae_prep(stats_df, analyte_order, antigen_order)
  lab <- .ae_labels(standstat)
  lim <- .ae_fill_limits(d$effect_size)

  ## effect_size in the existing code is median(TT) - median(TdaP), so a
  ## NEGATIVE value means higher with Tdap-IPV. Plot the sign the reader
  ## expects: higher with Tdap-IPV to the positive/blue end.
  d$plot_effect <- -d$effect_size

  p <- ggplot2::ggplot(d, ggplot2::aes(x = analyte, y = antigen)) +
    ggplot2::geom_tile(ggplot2::aes(fill = plot_effect),
                       colour = "white", linewidth = 0.4) +
    ggplot2::geom_tile(data = d[d$significant, , drop = FALSE],
                       fill = NA, colour = "black", linewidth = 0.9) +
    ggplot2::geom_text(ggplot2::aes(label = stars), vjust = 0.72, size = 4.2) +
    ggplot2::scale_fill_gradient2(name = lab$fill, low = low, mid = mid,
                                  high = high, midpoint = 0, limits = lim,
                                  oob = scales::squish) +
    ggplot2::scale_x_discrete(name = "Analyte", drop = FALSE) +
    ggplot2::scale_y_discrete(name = "Antigen", limits = rev(levels(d$antigen)),
                              drop = FALSE) +
    ggplot2::labs(
      title = title %||% "Maternal vaccination effect on infant serology",
      subtitle = sprintf("Blue = higher with Tdap-IPV. %s", lab$unit),
      ## A1 / C9: Benjamini-Hochberg throughout, and the family is named.
      ## These captions said "Bonferroni-adjusted", which would contradict the
      ## revised Methods. The family is passed in rather than assumed, because
      ## an adjusted p-value without its family is uninterpretable -- the
      ## omission that let two conventions coexist in v24.
      caption = paste0("Wilcoxon rank-sum; p-values Benjamini-Hochberg adjusted ",
                       "within ", family_label, ": * p<0.05, ** p<0.01, ",
                       "*** p<0.001; bold outline = adjusted p<0.05. ",
                       lab$note)) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 60, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold"),
      plot.caption = ggplot2::element_text(hjust = 0, size = 8,
                                           colour = "grey30"),
      legend.position = "right")
  if (show_values)
    p <- p + ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", plot_effect)),
                                vjust = -0.7, size = 2.6, colour = "grey20")
  p
}

## ---- secondary form: bubbles, rebuilt ---------------------------------------

#' Arm-effect bubble panel.
#'
#' Kept for continuity with the published figure, rebuilt so that:
#'   * size limits come from THIS panel only, never another's range;
#'   * a degenerate range (all effects equal) falls back to a fixed size rather
#'     than producing an empty or arbitrary scale;
#'   * significance is a discrete outline, not a mapped `stroke` aesthetic;
#'   * fill is the signed effect, so magnitude is not encoded twice.
arm_effect_bubble <- function(stats_df, standstat = NULL,
                              analyte_order = NULL, antigen_order = NULL,
                              low = "#B2182B", mid = "grey90", high = "#2166AC",
                              size_range = c(3, 11), title = NULL,
                              family_label = "the antigen-by-analyte panel") {
  d <- .ae_prep(stats_df, analyte_order, antigen_order)
  lab <- .ae_labels(standstat)
  lim <- .ae_fill_limits(d$effect_size)
  d$plot_effect <- -d$effect_size

  rng <- suppressWarnings(range(d$abs_effect, na.rm = TRUE))
  degenerate <- !all(is.finite(rng)) || diff(rng) <= .Machine$double.eps

  p <- ggplot2::ggplot(d, ggplot2::aes(x = analyte, y = antigen))
  if (degenerate) {
    ## every effect the same magnitude: size carries no information, so do not
    ## pretend otherwise
    p <- p + ggplot2::geom_point(ggplot2::aes(fill = plot_effect),
                                 size = mean(size_range), shape = 21,
                                 colour = "grey40", stroke = 0.4)
  } else {
    p <- p + ggplot2::geom_point(ggplot2::aes(fill = plot_effect,
                                              size = abs_effect),
                                 shape = 21, colour = "grey40", stroke = 0.4) +
      ggplot2::scale_size_continuous(name = lab$size, range = size_range,
                                     limits = rng)
  }
  ## Significance as a separate discrete layer -- an outline, not a scale.
  ## The two branches are written out rather than combined: passing both
  ## aes(size = NULL) and a fixed size= in one call is exactly the kind of
  ## conditional aesthetic that made the old function hard to reason about.
  if (any(d$significant)) {
    dsig <- d[d$significant, , drop = FALSE]
    p <- if (degenerate)
      p + ggplot2::geom_point(data = dsig, size = mean(size_range),
                              shape = 21, fill = NA, colour = "black",
                              stroke = 1.3, show.legend = FALSE)
    else
      p + ggplot2::geom_point(data = dsig, ggplot2::aes(size = abs_effect),
                              shape = 21, fill = NA, colour = "black",
                              stroke = 1.3, show.legend = FALSE)
  }

  p +
    ggplot2::scale_fill_gradient2(name = lab$fill, low = low, mid = mid,
                                  high = high, midpoint = 0, limits = lim,
                                  oob = scales::squish) +
    ggplot2::scale_x_discrete(name = "Analyte", drop = FALSE) +
    ggplot2::scale_y_discrete(name = "Antigen", limits = rev(levels(d$antigen)),
                              drop = FALSE) +
    ggplot2::labs(
      title = title %||% "Maternal vaccination effect on infant serology",
      subtitle = sprintf("Blue = higher with Tdap-IPV. %s", lab$unit),
      caption = paste0("Wilcoxon rank-sum; p-values Benjamini-Hochberg adjusted ",
                       "within ", family_label, "; black outline = ",
                       "adjusted p<0.05. ",
                       if (degenerate) "All effects equal in magnitude, so bubble size is uninformative and fixed. " else "",
                       lab$note)) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1),
                   plot.title = ggplot2::element_text(face = "bold"),
                   plot.caption = ggplot2::element_text(hjust = 0, size = 8,
                                                        colour = "grey30"),
                   legend.position = "right")
}


## ---- a self-check, so an empty panel can never render silently --------------

#' Report what a panel will draw. Call before or instead of plotting when a
#' panel looks wrong: it answers "is the data there" without ggplot_build().
arm_effect_check <- function(stats_df, standstat = NULL) {
  d <- tryCatch(.ae_prep(stats_df), error = function(e) NULL)
  if (is.null(d))
    return(data.frame(ok = FALSE, note = "stats frame unusable", stringsAsFactors = FALSE))
  data.frame(
    scale = standstat %||% NA_character_,
    n_cells = nrow(d),
    n_analytes = nlevels(d$analyte), n_antigens = nlevels(d$antigen),
    n_effect_finite = sum(is.finite(d$effect_size)),
    effect_min = round(min(d$effect_size, na.rm = TRUE), 4),
    effect_max = round(max(d$effect_size, na.rm = TRUE), 4),
    n_significant = sum(d$significant),
    ok = nrow(d) > 0 && any(is.finite(d$effect_size)),
    stringsAsFactors = FALSE)
}


## ---- backward-compatible wrapper -------------------------------------------

#' Drop-in replacement for the old plot_arm_effect(), so existing loops in
#' C1_arm_contrast.Rmd keep working unchanged. It computes the stats itself, as
#' the old one did, then delegates.
#'
#' @param form "tile" (default) or "bubble"
plot_arm_effect <- function(data = NULL,
                            effect_color = NULL,     # accepted, unused
                            analyte_order = if (exists("ANALYTE_ORDER_BUBBLE")) ANALYTE_ORDER_BUBBLE else NULL,
                            antigen_order = if (exists("ANTIGEN_ORDER_BUBBLE")) ANTIGEN_ORDER_BUBBLE else NULL,
                            standstat = NULL,
                            form = getOption("arm_effect_form", "tile")) {
  if (!exists("compute_arm_effect", mode = "function"))
    stop("plot_arm_effect(): compute_arm_effect() not found.", call. = FALSE)
  st <- compute_arm_effect(data = data, analyte_order = analyte_order,
                           antigen_order = antigen_order, standstat = standstat)
  f <- match.arg(form, c("tile", "bubble"))
  if (f == "bubble")
    arm_effect_bubble(st, standstat = standstat,
                      analyte_order = analyte_order, antigen_order = antigen_order)
  else
    arm_effect_tile(st, standstat = standstat,
                    analyte_order = analyte_order, antigen_order = antigen_order)
}
