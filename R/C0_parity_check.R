## =============================================================================
## C0_parity_check.R — verify a migrated consumer against its previous output
## -----------------------------------------------------------------------------
## Migration replaces bespoke data assembly in each consumer with
## load_analysis_dataset() + ad_wide(). The risk is that a migration changes
## numbers silently, and "the figure still looks right" is not a check.
##
## This harness makes the check numerical and ordered:
##
##   1. BEFORE migrating, run par_snapshot() on the consumer's key outputs and
##      save it. This is the baseline and must be taken while the old code path
##      still exists.
##   2. Migrate the consumer.
##   3. Run par_snapshot() again and par_compare() the two.
##   4. par_report() prints what moved, by how much, and whether the movement is
##      expected or a regression.
##
## WHAT COUNTS AS EXPECTED MOVEMENT
##
## Some numbers SHOULD change, and a parity check that flags them as failures is
## worse than no check because it trains you to ignore it. The expected changes,
## from the v2 design:
##
##  * Anything computed on standardised features changes, because the adjustment
##    coefficient is now the common within-visit slope rather than the pooled
##    one. Direction and rough magnitude should persist; exact values should not.
##  * Anything that previously used a censored value as data changes, because
##    ad_wide() blanks clamped observations by default.
##  * Features whose antigen was promoted to cgam change functional form.
##  * Anything on RAW values should NOT change at all. That is the strongest
##    single check, and par_compare() separates raw-scale from standardised-scale
##    quantities so the two are judged on different standards.
##
## Usage sketch:
##
##   source(shared_utils("R/C0_parity_check.R"))
##   ## --- before migration ---
##   base <- par_snapshot(list(
##     n_rows        = nrow(data_all),
##     mean_raw      = mean(data_all$log_assay_value, na.rm = TRUE),
##     coef_arm      = coef(fit)[["arm_nameTdaP"]],
##     bubble_counts = table(plot_df$antigen)
##   ), label = "C1_response_bubbles", scale = c(n_rows = "raw",
##       mean_raw = "raw", coef_arm = "raw", bubble_counts = "raw"))
##   par_save(base, "parity/C1_response_bubbles_before.rds")
##
##   ## --- after migration ---
##   post <- par_snapshot(list(...same names...), label = "C1_response_bubbles")
##   par_report(par_compare(par_load("parity/C1_response_bubbles_before.rds"), post))
## =============================================================================


#' Capture a named set of scalar or small-vector outputs.
#'
#' @param values Named list. Scalars, short numeric vectors, or tables. Keep it
#'   to the handful of numbers that carry the consumer's conclusions — a
#'   snapshot of everything is a snapshot of nothing.
#' @param label Consumer name, used in the report.
#' @param scale Named character vector marking each value "raw" or "std".
#'   Unmarked values default to "std", which is the conservative choice: a
#'   standardised quantity is allowed to move, so mislabelling a raw quantity as
#'   std would hide a regression, while the reverse only produces a query.
#' @param notes Free text recorded with the snapshot.
par_snapshot <- function(values, label, scale = character(), notes = "") {
  stopifnot(is.list(values), !is.null(names(values)), all(nzchar(names(values))))
  flat <- lapply(values, function(v) {
    if (is.table(v)) v <- as.numeric(v)
    if (is.factor(v)) v <- as.character(v)
    if (is.character(v) || is.logical(v)) return(v)
    as.numeric(v)
  })
  sc <- rep("std", length(flat)); names(sc) <- names(flat)
  common <- intersect(names(scale), names(sc))
  sc[common] <- scale[common]
  structure(list(label = label, taken_at = Sys.time(), values = flat,
                 scale = sc, notes = notes,
                 lengths = vapply(flat, length, integer(1))),
            class = "par_snapshot")
}

#' @export
print.par_snapshot <- function(x, ...) {
  cat(sprintf("parity snapshot: %s (%s)\n", x$label, format(x$taken_at)))
  cat(sprintf("  %d quantities: %s\n", length(x$values),
              paste(names(x$values), collapse = ", ")))
  if (nzchar(x$notes)) cat("  notes:", x$notes, "\n")
  invisible(x)
}

par_save <- function(snap, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  saveRDS(snap, path); invisible(path)
}
par_load <- function(path) readRDS(path)


#' Compare two snapshots.
#'
#' Tolerances differ by scale, deliberately. A raw-scale quantity should be
#' identical to floating-point noise; a standardised quantity is expected to
#' move and is judged on relative change instead.
#'
#' @param before,after par_snapshot objects.
#' @param raw_tol Absolute relative tolerance for raw-scale quantities.
#' @param std_tol Relative change above which a standardised quantity is worth
#'   looking at. Not a failure — a flag.
par_compare <- function(before, after, raw_tol = 1e-8, std_tol = 0.25) {
  stopifnot(inherits(before, "par_snapshot"), inherits(after, "par_snapshot"))
  nm <- union(names(before$values), names(after$values))
  rows <- lapply(nm, function(k) {
    b <- before$values[[k]]; a <- after$values[[k]]
    sc <- if (!is.null(before$scale[[k]])) before$scale[[k]] else "std"
    if (is.null(b)) return(data.frame(
      quantity = k, scale = sc, status = "ADDED", n_before = NA_integer_,
      n_after = length(a), max_rel_change = NA_real_, detail = "",
      stringsAsFactors = FALSE))
    if (is.null(a)) return(data.frame(
      quantity = k, scale = sc, status = "REMOVED", n_before = length(b),
      n_after = NA_integer_, max_rel_change = NA_real_, detail = "",
      stringsAsFactors = FALSE))
    if (length(b) != length(a)) return(data.frame(
      quantity = k, scale = sc, status = "LENGTH CHANGED",
      n_before = length(b), n_after = length(a), max_rel_change = NA_real_,
      detail = sprintf("%d -> %d", length(b), length(a)),
      stringsAsFactors = FALSE))
    if (is.character(b) || is.character(a)) {
      same <- identical(as.character(b), as.character(a))
      return(data.frame(quantity = k, scale = sc,
        status = if (same) "IDENTICAL" else "CHANGED",
        n_before = length(b), n_after = length(a), max_rel_change = NA_real_,
        detail = if (same) "" else "character values differ",
        stringsAsFactors = FALSE))
    }
    den <- pmax(abs(b), .Machine$double.eps)
    rel <- abs(a - b) / den
    rel[!is.finite(rel)] <- NA_real_
    mx <- suppressWarnings(max(rel, na.rm = TRUE))
    if (!is.finite(mx)) mx <- NA_real_
    tol <- if (sc == "raw") raw_tol else std_tol
    status <- if (is.na(mx)) "NOT COMPARABLE"
              else if (mx <= tol) "OK"
              else if (sc == "raw") "REGRESSION"
              else "MOVED (expected scale)"
    data.frame(quantity = k, scale = sc, status = status,
               n_before = length(b), n_after = length(a),
               max_rel_change = if (is.na(mx)) NA_real_ else round(mx, 6),
               detail = if (is.na(mx)) "non-finite values" else "",
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  structure(list(label = after$label, before_at = before$taken_at,
                 after_at = after$taken_at, table = out,
                 raw_tol = raw_tol, std_tol = std_tol),
            class = "par_comparison")
}


#' @export
print.par_comparison <- function(x, ...) par_report(x)

#' Print the comparison with a verdict.
par_report <- function(cmp) {
  stopifnot(inherits(cmp, "par_comparison"))
  t <- cmp$table
  cat(sprintf("\n=== parity: %s ===\n", cmp$label))
  cat(sprintf("before %s | after %s\n", format(cmp$before_at), format(cmp$after_at)))
  cat(sprintf("raw tolerance %.1e | std flag threshold %.0f%%\n\n",
              cmp$raw_tol, 100 * cmp$std_tol))
  print(t[order(t$scale, t$status), ], row.names = FALSE)

  reg  <- t$status == "REGRESSION"
  moved <- t$status == "MOVED (expected scale)"
  struc <- t$status %in% c("ADDED", "REMOVED", "LENGTH CHANGED", "CHANGED",
                           "NOT COMPARABLE")
  cat("\n")
  if (any(reg)) {
    cat("FAIL: raw-scale quantities changed. These should be identical after a\n",
        "      migration that only changes how data is assembled.\n",
        "      -> ", paste(t$quantity[reg], collapse = ", "), "\n", sep = "")
    cat("      Most likely causes, in order: ad_wide() dropped censored rows\n",
        "      that the old path kept; a different visit or arm filter; a\n",
        "      feature set that differs because the old path filtered earlier.\n", sep = "")
  }
  if (any(struc))
    cat("CHECK: structural differences -> ",
        paste(t$quantity[struc], collapse = ", "),
        "\n       Row or feature counts changing is usually the censored-row\n",
        "       default. Confirm it is, rather than assuming.\n", sep = "")
  if (any(moved) && !any(reg))
    cat("OK with movement: standardised quantities moved, which the v2 design\n",
        "      predicts. Confirm direction and rough magnitude persist.\n",
        "      -> ", paste(t$quantity[moved], collapse = ", "), "\n", sep = "")
  if (!any(reg) && !any(struc) && !any(moved))
    cat("PASS: everything within tolerance.\n")
  invisible(t)
}


#' Convenience: parity on a whole wide matrix, for consumers whose output is a
#' matrix rather than a few scalars. Compares column sets and per-column means
#' and SDs rather than every cell, which is enough to catch a changed filter or
#' a changed scale without producing an unreadable diff.
par_matrix_snapshot <- function(W, label, id_cols = c("subject_accession",
                                                      "arm_name", "infant_arm"),
                                scale = "std") {
  num <- setdiff(names(W), id_cols)
  num <- num[vapply(W[num], is.numeric, logical(1))]
  vals <- list(n_rows = nrow(W), n_cols = length(num),
               col_names = sort(num),
               col_means = vapply(W[sort(num)], function(v)
                 mean(v, na.rm = TRUE), numeric(1)),
               col_sds = vapply(W[sort(num)], function(v)
                 stats::sd(v, na.rm = TRUE), numeric(1)),
               n_complete = sum(stats::complete.cases(W[num])))
  sc <- c(n_rows = "raw", n_cols = "raw", col_names = "raw",
          col_means = scale, col_sds = scale, n_complete = "raw")
  par_snapshot(vals, label, scale = sc,
               notes = paste("matrix snapshot, scale =", scale))
}
