## =====================================================================
## diagnose_standardized_bubbles.R
## ---------------------------------------------------------------------
## Locates WHY the "standardized" bubble panel in C1_arm_contrast.Rmd
## renders only the total-IgG column (no standardized analytes).
##
## What we already know from reading the code:
##   * total IgG shows up  => `igglist` (BUBBLE_IGGLIST) is correct and the
##     `total_igg` re-add path works.
##   * The standardized section renders at all => have_std == TRUE, i.e. the
##     residual files were found and load.
##   => Therefore the fault is isolated to `std_not`, the object returned by
##      standardized_set(). Either it comes back with 0 rows, or every
##      log_assay_value in it is NA. Both produce the SAME symptom: only the
##      IgG column survives, because NA effect_size -> size = NaN -> ggplot
##      silently drops those points.
##
## This script reruns the exact arm_contrast chain up to std_not with a
## ledger at every stage so you can see the first stage that loses the rows
## or turns the residuals to NA.
##
## HOW TO RUN
##   From the analysis directory (where C1_arm_contrast.Rmd lives), or the
##   project root:
##       source("diagnose_standardized_bubbles.R")
##   Optionally set the arm first:
##       DIAG_ARM <- "wP"   # or "aP"
##       source("diagnose_standardized_bubbles.R")
## =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
DIAG_ARM <- if (exists("DIAG_ARM")) DIAG_ARM else "wP"

hr   <- function(t = "") cat("\n", strrep("=", 70), "\n", t, "\n", strrep("=", 70), "\n", sep = "")
sub  <- function(t)      cat("\n-- ", t, " ", strrep("-", max(0, 60 - nchar(t))), "\n", sep = "")
ok   <- function(...)    cat("  [ OK ]  ", ..., "\n", sep = "")
bad  <- function(...)    cat("  [FAIL]  ", ..., "\n", sep = "")
info <- function(...)    cat("  [info]  ", ..., "\n", sep = "")
VERDICT <- character(0)
flag <- function(msg) VERDICT[[length(VERDICT) + 1]] <<- msg

hr("STANDARDIZED-BUBBLE DIAGNOSTIC")
info("working dir: ", getwd())
info("arm under test: ", DIAG_ARM)

## ---------------------------------------------------------------------
## 0. Locate + source the project (shared_utils, config, helpers, transform)
## ---------------------------------------------------------------------
sub("0. project resolver + sources")
if (!exists("shared_utils", mode = "function")) {
  cand <- c("R/shared_utils.R", "../R/shared_utils.R", "analysis/R/shared_utils.R")
  if (requireNamespace("here", quietly = TRUE))
    cand <- c(here::here("R/shared_utils.R"), here::here("analysis/R/shared_utils.R"), cand)
  hit <- cand[file.exists(cand)]
  if (!length(hit)) stop("Cannot find R/shared_utils.R; run from the analysis dir or project root.")
  source(hit[1]); ok("sourced ", hit[1])
} else ok("shared_utils() already present")

for (f in c("config/endpoints.R", "R/C1_serology_helpers.R", "R/C0_connection_transform.R")) {
  p <- tryCatch(shared_utils(f), error = function(e) NA_character_)
  if (is.na(p)) { bad("could not resolve ", f); flag(paste("missing source file:", f)) }
  else { source(p, local = FALSE, encoding = "UTF-8"); ok("sourced ", f) }
}

## ---------------------------------------------------------------------
## 1. Config globals the chain depends on
## ---------------------------------------------------------------------
sub("1. config globals")
show_global <- function(nm) {
  if (exists(nm)) { v <- get(nm)
    info(nm, " = ", paste(utils::head(as.character(v), 20), collapse = ", "),
         if (length(v) > 20) " ..." else "")
  } else { bad(nm, " is NOT defined in config/endpoints.R"); flag(paste("undefined config global:", nm)) }
}
for (nm in c("BUBBLE_VISITS", "BUBBLE_IGGLIST", "VISIT_ORDER")) show_global(nm)
if (exists("VISIT_RECODE")) {
  info("VISIT_RECODE (raw -> friendly):")
  vr <- VISIT_RECODE
  for (i in seq_along(vr)) cat("           ", names(vr)[i], " -> ", vr[[i]], "\n", sep = "")
} else { bad("VISIT_RECODE not defined"); flag("VISIT_RECODE undefined") }
# BUBBLE_INCLUDE_FEATURE is what the *working* child (response_bubbles) relied on
if (exists("BUBBLE_INCLUDE_FEATURE"))
  info("BUBBLE_INCLUDE_FEATURE has ", length(BUBBLE_INCLUDE_FEATURE), " features")

## ---------------------------------------------------------------------
## 2. Rebuild the arm_contrast feature vocabulary EXACTLY as the Rmd does
## ---------------------------------------------------------------------
sub("2. include_feature / include_feature_wo (arm_contrast copy)")
t0 <- "InfMon2"; t1 <- "InfMon5"; t2 <- "InfMon9"
visit_list <- BUBBLE_VISITS
igglist    <- BUBBLE_IGGLIST
arms <- c("TdaP", "TT")

functional_remap <- tibble::tribble(
  ~source_feature, ~display_antigen, ~display_analyte,
  "WHOLE_PTNA",    "PT",             "PTNA")

include_feature <- c(
  "DT_IgG","DT_IgG1","DT_IgG2","DT_IgG3","DT_IgG4","DT_ADCD","DT_ADNP","DT_ADCP","DT_FcgR2a","DT_FcgR3b",
  "TT_IgG","TT_IgG1","TT_IgG2","TT_IgG3","TT_IgG4","TT_ADCD","TT_ADNP","TT_ADCP","TT_FcgR2a","TT_FcgR3b",
  "PT_IgG","PT_IgG1","PT_IgG2","PT_IgG3","PT_IgG4","PT_ADCD","PT_ADNP","PT_ADCP","PT_FcgR2a","PT_FcgR3b",
  "FHA_IgG","FHA_IgG1","FHA_IgG2","FHA_IgG3","FHA_IgG4","FHA_ADCD","FHA_ADNP","FHA_ADCP","FHA_FcgR2a","FHA_FcgR3b",
  "PRN_IgG","PRN_IgG1","PRN_IgG2","PRN_IgG3","PRN_IgG4","PRN_ADCD","PRN_ADNP","PRN_ADCP","PRN_FcgR2a","PRN_FcgR3b",
  "FIM_IgG","FIM_IgG1","FIM_IgG2","FIM_IgG3","FIM_IgG4","FIM_ADCD","FIM_ADNP","FIM_ADCP","FIM_FcgR2a","FIM_FcgR3b",
  "PT_PTNA")
include_feature_wo <- setdiff(include_feature, igglist)

info("include_feature: ", length(include_feature), " features")
info("igglist: ", paste(igglist, collapse = ", "))
info("include_feature_wo: ", length(include_feature_wo),
     " features (should be include_feature minus the total-IgG features)")
dropped <- setdiff(include_feature, include_feature_wo)
if (identical(sort(dropped), sort(intersect(igglist, include_feature)))) {
  ok("setdiff() dropped exactly the total-IgG features: ", paste(dropped, collapse = ", "))
} else {
  bad("setdiff() did NOT drop the total-IgG features cleanly.")
  info("  dropped by setdiff: ", paste(dropped, collapse = ", ") %||% "(none)")
  info("  igglist entries    : ", paste(igglist, collapse = ", "))
  flag("BUBBLE_IGGLIST does not match the total-IgG feature names in include_feature; setdiff is a no-op or partial. Check for a naming change (e.g. 'IgG' analyte vs 'PT_IgG' feature).")
}

## Compare against the config vocabulary the working child used, if present.
if (exists("BUBBLE_INCLUDE_FEATURE")) {
  only_here   <- setdiff(include_feature, BUBBLE_INCLUDE_FEATURE)
  only_config <- setdiff(BUBBLE_INCLUDE_FEATURE, include_feature)
  if (length(only_here) || length(only_config)) {
    info("include_feature vs BUBBLE_INCLUDE_FEATURE differ:")
    info("  only in arm_contrast: ", paste(only_here, collapse = ", ")   %||% "(none)")
    info("  only in config      : ", paste(only_config, collapse = ", ") %||% "(none)")
  } else ok("include_feature matches BUBBLE_INCLUDE_FEATURE exactly")
}

## ---------------------------------------------------------------------
## 3. Residual files: existence, object name, columns, key domains
## ---------------------------------------------------------------------
sub("3. residual files")
res_paths <- list(
  arm_contrast_ap = tryCatch(shared_utils("data/igg_standard_residuals_ap_matpm_prevacvacc_k.RData", optional = TRUE), error = function(e) NULL),
  arm_contrast_wp = tryCatch(shared_utils("data/igg_standard_residuals_wp_matpm_prevacvacc_k.RData", optional = TRUE), error = function(e) NULL)
)
if (exists("BUBBLE_RESIDUAL_AP")) res_paths$config_ap <-
  tryCatch(shared_utils(BUBBLE_RESIDUAL_AP, optional = TRUE), error = function(e) NULL)
if (exists("BUBBLE_RESIDUAL_WP")) res_paths$config_wp <-
  tryCatch(shared_utils(BUBBLE_RESIDUAL_WP, optional = TRUE), error = function(e) NULL)

for (nm in names(res_paths)) {
  p <- res_paths[[nm]]
  if (is.null(p)) { bad(nm, ": NOT FOUND at expected path"); flag(paste("residual file not found:", nm)) }
  else            info(nm, ": ", p)
}
# If config points somewhere different from the arm_contrast hardcoded path, that
# is a classic "renamed file" break.
if (!is.null(res_paths$config_wp) && !is.null(res_paths$arm_contrast_wp) &&
    normalizePath(res_paths$config_wp, mustWork = FALSE) !=
    normalizePath(res_paths$arm_contrast_wp, mustWork = FALSE)) {
  bad("config BUBBLE_RESIDUAL_WP and the arm_contrast hardcoded path point to DIFFERENT files.")
  flag("Residual file path drift: arm_contrast hardcodes data/igg_standard_residuals_wp_matpm_prevacvacc_k.RData but config points elsewhere. One may be stale.")
}

## Pick the residual file for the arm under test and open it in a clean env.
res_file <- if (DIAG_ARM == "wP") {
  (res_paths$arm_contrast_wp %||% res_paths$config_wp)
  } else {
          (res_paths$arm_contrast_ap %||% res_paths$config_ap)
         }

resid_df <- NULL

if (is.null(res_file)) {
  bad("No residual file resolved for arm ", DIAG_ARM, " -- cannot continue past here.")
  flag(paste("no residual file for arm", DIAG_ARM))
} else {
  e <- new.env()
  loaded <- tryCatch(load(res_file, envir = e), error = function(err) { bad("load() error: ", conditionMessage(err)); character(0) })
  info("objects inside ", basename(res_file), ": ", paste(loaded, collapse = ", "))
  if (!"data_residv_total" %in% loaded) {
    bad("The residual file does NOT contain an object named 'data_residv_total'.")
    bad("standardized_set() does `load(residual_file)` then references data_residv_total,")
    bad("so a renamed object here makes std_not empty (or errors).")
    flag(paste0("residual object renamed: file has {", paste(loaded, collapse = ", "),
                "} but standardized_set expects 'data_residv_total'."))
  } else {
    resid_df <- get("data_residv_total", envir = e)
    ok("found data_residv_total: ", nrow(resid_df), " rows, ", ncol(resid_df), " cols")
    need_cols <- c("subject_accession", "feature", "visit_name", "modeln", "models", "resid", "selmodel")
    miss <- setdiff(need_cols, names(resid_df))
    if (length(miss)) { bad("missing required columns: ", paste(miss, collapse = ", "))
      flag(paste("residual file missing columns:", paste(miss, collapse = ", "))) }
    else ok("all required columns present: ", paste(need_cols, collapse = ", "))
  }
}

## ---------------------------------------------------------------------
## 4. Build unstandardized_data exactly like the arm_contrast loaddata chunk
## ---------------------------------------------------------------------
sub("4. build unstandardized_data (connection side)")
data <- tryCatch(load_serology_data(here::here("./data/d_set.RData")),
                 error = function(e) { bad("load_serology_data failed: ", conditionMessage(e)); NULL })
if (is.null(data)) stop("Cannot load serology data; fix the above before continuing.")
for (cc in c("antigen","analyte","feature","arm_name")) data[[cc]] <- as.character(data[[cc]])

func_src <- data[data$feature %in% functional_remap$source_feature, , drop = FALSE]
if (nrow(func_src) == 0)
  {
  info("functional_remap: no WHOLE_PTNA rows (PTNA will be absent; not the cause of missing subclasses).")
} else {
  func_src <- merge(func_src, functional_remap, by.x = "feature", by.y = "source_feature", all.x = TRUE)
  func_src$antigen <- func_src$display_antigen; func_src$analyte <- func_src$display_analyte
  func_src$feature <- paste(func_src$antigen, func_src$analyte, sep = "_")
  func_src$display_antigen <- NULL; func_src$display_analyte <- NULL
  data <- dplyr::bind_rows(data, func_src[, names(data)])
  ok("functional_remap: added ", nrow(func_src), " PT_PTNA rows")
}
data <- data[data$feature %in% include_feature & data$arm_name %in% arms &
             as.character(data$visit_name) %in% visit_list,
             c("visit_name","subject_accession","antigen","analyte",
               "arm_name","infant_arm","feature","value_reported","log_assay_value")]
data <- dplyr::distinct(data, subject_accession, visit_name, feature, .keep_all = TRUE)
unstandardized_data <- as.data.frame(data)
unstandardized_data$standstat <- "untransformed"
ok("unstandardized_data: ", nrow(unstandardized_data), " rows")
info("visit_name values (connection side): ", paste(sort(unique(as.character(unstandardized_data$visit_name))), collapse = ", "))
info("infant_arm values: ", paste(sort(unique(unstandardized_data$infant_arm)), collapse = ", "))
conn <- unstandardized_data[unstandardized_data$infant_arm == DIAG_ARM, ]
if (nrow(conn) == 0) {
  bad("no connection rows for arm ", DIAG_ARM); flag(paste("no connection rows for arm", DIAG_ARM))
  } else ok("connection rows for arm ", DIAG_ARM, ": ", nrow(conn))

## ---------------------------------------------------------------------
## 5. STAGE-BY-STAGE reimplementation of standardized_set() for this arm
##    (mirrors R/C0_connection_transform.R so we can see where rows vanish)
## ---------------------------------------------------------------------
sub("5. standardized_set() internals, stage by stage")
if (is.null(resid_df) || nrow(conn) == 0) {
  bad("Skipping stage trace (need both a residual df and connection rows).")
} else {
  standardized_analyte <- "IgG"

  ## 5a. selmodel == modeln filter
  s_sel <- resid_df[resid_df$selmodel == resid_df$modeln, , drop = FALSE]
  cat("  5a selmodel==modeln  : ", nrow(s_sel), " / ", nrow(resid_df), " residual rows kept\n", sep = "")
  if (nrow(s_sel) == 0) flag("selmodel==modeln keeps 0 rows: selected-model flag never set in the residual file (regenerate residuals or fix the selection step).")

  ## 5b. feature %in% include_feature (case-insensitive)
  in_feat <- toupper(s_sel$feature) %in% toupper(include_feature)
  s_feat  <- s_sel[in_feat, , drop = FALSE]
  cat("  5b feature filter    : ", nrow(s_feat), " rows match include_feature\n", sep = "")
  if (nrow(s_feat) == 0) {
    bad("NO residual features match include_feature (even case-insensitively).")
    info("  residual features : ", paste(utils::head(sort(unique(toupper(s_sel$feature))), 25), collapse = ", "))
    info("  include_feature   : ", paste(utils::head(sort(toupper(include_feature)), 25), collapse = ", "))
    flag("Residual feature names do not intersect include_feature -> feature naming drift (e.g. whole-assay/out_feature naming, antigen prefixes, or SBA/PTNA relabel).")
  } else {
    matched   <- sort(unique(toupper(s_feat$feature)))
    unmatched <- setdiff(toupper(include_feature_wo), matched)  # standardizable features with NO residual
    ok(length(matched), " residual feature names matched")
    if (length(unmatched))
      info("standardizable features with NO residual match: ", paste(unmatched, collapse = ", "))
  }
  feature_residuals <- s_feat[, c("subject_accession","feature","visit_name","modeln","models","resid","selmodel")]

  ## 5c. connection filtered to include_feature_wo
  conn_wo <- conn[toupper(conn$feature) %in% toupper(include_feature_wo), ]
  cat("  5c connection wo-IgG : ", nrow(conn_wo), " rows (total-IgG dropped for standardization)\n", sep = "")

  ## 5d. KEY-DOMAIN OVERLAP between the two merge sides  <-- the usual culprit
  cat("\n  5d MERGE-KEY OVERLAP (connection  vs  residuals)\n")
  cv <- sort(unique(as.character(conn_wo$visit_name)))
  rv <- sort(unique(as.character(feature_residuals$visit_name)))
  cat("     visit_name  connection: ", paste(cv, collapse = ", "), "\n", sep = "")
  cat("     visit_name  residuals : ", paste(rv, collapse = ", "), "\n", sep = "")
  if (length(intersect(cv, rv)) == 0) {
    bad("visit_name domains DO NOT OVERLAP -> every merged resid will be NA -> std_not all-NA -> only IgG column shows.")
    flag(paste0("VISIT NAME MISMATCH: connection uses {", paste(cv, collapse = ","),
                "} (recoded by load_serology_data) but residuals use {", paste(rv, collapse = ","),
                "}. The residual file was built on the RAW visit codes (standardise_arm_visit does not call recode_visits). Recode the residual visit_name before merge, or regenerate residuals with recoded visits."))
  } else ok("visit_name overlap: ", paste(intersect(cv, rv), collapse = ", "))

  cf <- sort(unique(toupper(conn_wo$feature)))
  rf <- sort(unique(toupper(feature_residuals$feature)))
  cat("     upper_feature overlap: ", length(intersect(cf, rf)), " of ", length(cf), " connection features\n", sep = "")
  if (length(intersect(cf, rf)) == 0) {
    bad("upper_feature domains DO NOT OVERLAP -> all-NA resid.")
    flag("FEATURE NAME MISMATCH between connection and residual features.")
  }
  cs <- unique(conn_wo$subject_accession); rs <- unique(feature_residuals$subject_accession)
  cat("     subject overlap     : ", length(intersect(cs, rs)), " of ", length(cs), " connection subjects\n", sep = "")
  if (length(intersect(cs, rs)) == 0) flag("subject_accession domains do not overlap between connection and residuals.")

  ## 5e. de-dup residuals + merge, then measure the NA rate on resid
  keys <- colnames(feature_residuals)[!grepl("resid", colnames(feature_residuals))]
  X <- as.data.table(feature_residuals)
  feature_residuals <- as.data.frame(X[, list(resid = mean(resid)), keys]); rm(X)
  conn_wo$upper_feature <- toupper(conn_wo$feature)
  feature_residuals$upper_feature <- toupper(feature_residuals$feature)
  feature_residuals$feature <- NULL
  merged <- merge(conn_wo, feature_residuals,
                  by = c("subject_accession","visit_name","upper_feature"), all.x = TRUE)
  na_rate <- mean(is.na(merged$resid))
  cat("\n  5e after merge       : ", nrow(merged), " rows; resid NA rate = ",
      sprintf("%.1f%%", 100 * na_rate), "\n", sep = "")
  if (na_rate > 0.99) {
    bad("Essentially ALL residuals are NA after the merge -> standardized analytes will be blank.")
    flag("Merge produced ~100% NA residuals -> a merge-key mismatch (see 5d). This is the direct cause of 'only IgG shows'.")
  } else if (na_rate > 0.5) {
    info("More than half the residuals are NA; partial key mismatch.")
  } else ok("residuals merged with an acceptable NA rate.")

  ## 5f. remove IgG$ features, move resid -> log_assay_value
  drop_igg <- grepl(paste0(standardized_analyte, "$"), merged$feature)
  std_arm  <- merged[!drop_igg, ]
  cat("  5f after IgG$ removal: ", nrow(std_arm), " rows (removed ", sum(drop_igg), " total-IgG-named rows)\n", sep = "")
  std_arm$log_assay_value <- std_arm$resid
  nonNA <- sum(!is.na(std_arm$log_assay_value))
  cat("  5g non-NA log_assay_value in std_", DIAG_ARM, ": ", nonNA, " of ", nrow(std_arm), "\n", sep = "")
  if (nonNA == 0) {
    bad("std_", DIAG_ARM, " has NO usable standardized values -> the standardized panel drops every non-IgG bubble.")
  } else {
    ok("std_", DIAG_ARM, " carries usable standardized values.")
    an <- stringr::str_split_i(as.character(std_arm$feature[!is.na(std_arm$log_assay_value)]), "_", 2)
    info("standardized analytes that WOULD plot: ", paste(sort(unique(an)), collapse = ", "))
  }
}

## ---------------------------------------------------------------------
## 6. Cross-check against the REAL standardized_set() (in case the live
##    function differs from the reimplementation above)
## ---------------------------------------------------------------------
sub("6. call the real standardized_set() and inspect its output")
if (exists("standardized_set", mode = "function") && !is.null(res_file) && nrow(conn) > 0) {
  real <- tryCatch(
    standardized_set("IgG", conn, res_file, include_feature, include_feature_wo),
    error = function(e) { bad("standardized_set() errored: ", conditionMessage(e)); NULL })
  if (!is.null(real)) {
    cat("  returned ", nrow(real), " rows; non-NA log_assay_value = ",
        sum(!is.na(real$log_assay_value)), "\n", sep = "")
    if (nrow(real) == 0 || sum(!is.na(real$log_assay_value)) == 0)
      flag("The REAL standardized_set() returns empty/all-NA for this arm (confirms the break).")
    else {
      an <- stringr::str_split_i(as.character(real$feature), "_", 2)
      info("analytes returned by real standardized_set(): ", paste(sort(unique(an)), collapse = ", "))
    }
  }
} else info("skipped (function or inputs unavailable)")

## ---------------------------------------------------------------------
## 7. VERDICT
## ---------------------------------------------------------------------
hr("VERDICT")
if (!length(VERDICT)) {
  cat("No broken link detected in this run. If the panel is still wrong, the\n",
      "issue is downstream of std_not (recompute of antigen/analyte, factor\n",
      "levels, or the plot's NaN-size drop). Run diagnose_plot_layer.R next.\n", sep = "")
} else {
  cat("Most-likely broken link(s), in order found:\n\n")
  for (i in seq_along(VERDICT)) cat("  ", i, ". ", VERDICT[[i]], "\n\n", sep = "")
}
hr("END")
