## =====================================================================
## diagnose_plot_layer.R
## ---------------------------------------------------------------------
## Run AFTER diagnose_standardized_bubbles.R if that script reports no
## broken link (i.e. std_not looks fine but the standardized panel still
## shows only the IgG column). This reproduces the whole arm_contrast
## standardized + trend_loops chain and tabulates, for each scale, which
## analytes actually reach the plot with a usable (non-NA) effect size.
##
## The plot drops a bubble whenever size = abs(effect_size) is NA/NaN,
## which happens when median(log_assay_value) is NA for a cell -- so a
## column silently disappears with no error. This script surfaces that.
##
##   source("diagnose_plot_layer.R")
## =====================================================================

suppressPackageStartupMessages({ library(data.table); library(tidyverse) })
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
hr <- function(t = "") cat("\n", strrep("=", 70), "\n", t, "\n", strrep("=", 70), "\n", sep = "")

## Reuse everything the first script built, if it is still in the session.
need <- c("unstandardized_data","include_feature","include_feature_wo","igglist","visit_list")
if (!all(vapply(need, exists, logical(1)))) {
  stop("Run diagnose_standardized_bubbles.R first (in the same session) so the ",
       "data objects exist, then source this script.")
}

## Resolve residual files again (independent of the first script's locals).
res_ap <- tryCatch(shared_utils("data/igg_standard_residuals_ap_matpm_prevacvacc_k.RData", optional = TRUE), error = function(e) NULL)
res_wp <- tryCatch(shared_utils("data/igg_standard_residuals_wp_matpm_prevacvacc_k.RData", optional = TRUE), error = function(e) NULL)
have_std <- requireNamespace("data.table", quietly = TRUE) && !is.null(res_ap) && !is.null(res_wp)

hr("REPRODUCE THE STANDARDIZED CHUNK")
if (!have_std) {
  cat("have_std == FALSE: residual files not found, so the standardized section\n",
      "would be SKIPPED entirely (you would see the fallback note, not an\n",
      "IgG-only panel). If your report shows a standardized panel, this branch\n",
      "should be TRUE -- re-check the residual file paths.\n", sep = "")
  stop("have_std is FALSE in this environment.")
}

std_wp <- standardized_set("IgG", unstandardized_data[unstandardized_data$infant_arm == "wP", ],
                           res_wp, include_feature, include_feature_wo)
std_ap <- standardized_set("IgG", unstandardized_data[unstandardized_data$infant_arm == "aP", ],
                           res_ap, include_feature, include_feature_wo)
std_not   <- dplyr::bind_rows(std_wp, std_ap)
total_igg <- unstandardized_data[unstandardized_data$feature %in% igglist, names(std_not)]
standardized_data <- dplyr::bind_rows(std_not[, names(total_igg)], total_igg)
standardized_data$standstat <- "standardized"
data_all <- dplyr::bind_rows(unstandardized_data, standardized_data)
data_all$antigen <- stringr::str_split_i(as.character(data_all$feature), "_", 1)
data_all$analyte <- stringr::str_split_i(as.character(data_all$feature), "_", 2)
dxdata <- dplyr::distinct(data_all, standstat, subject_accession, visit_name, feature, .keep_all = TRUE)

cat("std_not rows           : ", nrow(std_not), "\n", sep = "")
cat("std_not non-NA values  : ", sum(!is.na(std_not$log_assay_value)), "\n", sep = "")
cat("total_igg rows         : ", nrow(total_igg), "\n", sep = "")

## ---- Per-scale analyte coverage that actually reaches the bubble grid ----
hr("ANALYTES WITH A USABLE EFFECT SIZE, PER SCALE / VISIT")
scales <- c("untransformed", "standardized")
for (ss in scales) {
  for (visit in visit_list) {
    tx <- dxdata[dxdata$visit_name == visit & dxdata$standstat == ss,
                 c("antigen","analyte","arm_name","log_assay_value")]
    if (nrow(tx) == 0) next
    grid <- tx %>%
      dplyr::group_by(analyte) %>%
      dplyr::summarize(
        n_nonNA = sum(!is.na(log_assay_value)),
        med_TT   = stats::median(log_assay_value[arm_name == "TT"],   na.rm = TRUE),
        med_TdaP = stats::median(log_assay_value[arm_name == "TdaP"], na.rm = TRUE),
        .groups = "drop") %>%
      dplyr::mutate(effect = med_TT - med_TdaP,
                    plots = !is.na(effect) & is.finite(effect))
    plot_an <- grid$analyte[grid$plots]
    drop_an <- grid$analyte[!grid$plots]
    cat("\n[", ss, " / ", visit, "]\n", sep = "")
    cat("   will PLOT : ", paste(sort(plot_an), collapse = ", ") %||% "(none)", "\n", sep = "")
    if (length(drop_an))
      cat("   DROPPED   : ", paste(sort(drop_an), collapse = ", "),
          "  (effect size NA/NaN -> ggplot removes the bubble)\n", sep = "")
  }
}

hr("READING THE OUTPUT")
cat(
"If, on the standardized scale, only 'IgG' appears under 'will PLOT' and every\n",
"other analyte is 'DROPPED', the standardized values never made it into\n",
"std_not (go back to diagnose_standardized_bubbles.R section 5 for the stage\n",
"that zeroed them out). If several analytes plot here but not in the knitted\n",
"report, the difference is environmental -- a stale cached chunk, a different\n",
"residual file on the render machine, or dplyr masking (confirm select/filter/\n",
"mutate resolve to dplyr).\n", sep = "")
hr("END")
