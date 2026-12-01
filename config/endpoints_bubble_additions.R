## =============================================================================
## Additions for config/endpoints.R
## -----------------------------------------------------------------------------
## Paste these into config/endpoints.R, replacing the existing
## BUBBLE_INCLUDE_FEATURE and BUBBLE_INCLUDE_FEATURE_WO definitions.
##
## WHY
##
## C1_arm_contrast.Rmd defined its own feature panel locally instead of using
## BUBBLE_INCLUDE_FEATURE, and the two had drifted apart:
##
##   only in config          : TT_Bmem, PT_Bmem, FHA_Bmem
##   only in C1_arm_contrast : FIM_ADNP, FIM_ADCP, PT_PTNA
##
## 58 features shared, three different on each side. The two documents were
## answering the same question on different panels, and nothing said so. The
## whole-bacterium remap (WHOLE_PTNA displayed as PT_PTNA) also existed only in
## C1_arm_contrast, so the shared child had no way to produce PTNA at all.
##
## The union below is deliberate but it is A DECISION, not a merge: it adds the
## three features each document was missing. If any of the six was excluded on
## purpose, remove it here -- and the reason belongs in a comment beside it, so
## the next person does not reinstate it locally in one document.
## =============================================================================

## ---- whole-bacterium readouts displayed under a representative antigen ------
## Applied AFTER the standardised value is looked up, so the lookup uses the
## original feature name. Previously local to C1_arm_contrast.Rmd.
BUBBLE_FUNCTIONAL_REMAP <- data.frame(
  source_feature  = c("WHOLE_PTNA"),
  display_antigen = c("PT"),
  display_analyte = c("PTNA"),
  stringsAsFactors = FALSE)

## ---- the single feature panel ----------------------------------------------
## Union of the two former lists. Changes from the previous config value:
##   + FIM_ADNP, FIM_ADCP  (were only in C1_arm_contrast)
##   + PT_PTNA             (was only in C1_arm_contrast; produced by the remap)
## Retained from config, absent from C1_arm_contrast:
##     TT_Bmem, PT_Bmem, FHA_Bmem
##
## NOTE on the memory-B features. TT_Bmem, PT_Bmem and FHA_Bmem are measured on
## only ~74 subjects and are 34-50% censored, so their per-antibody values are
## thin. They are kept in the panel for completeness but should not carry an
## interpretation on their own.
BUBBLE_INCLUDE_FEATURE <- c(
  "DT_IgG","DT_IgG1","DT_IgG2","DT_IgG3","DT_IgG4","DT_ADCD","DT_ADNP","DT_ADCP","DT_FcgR2a","DT_FcgR3b",
  "TT_IgG","TT_IgG1","TT_IgG2","TT_IgG3","TT_IgG4","TT_ADCD","TT_ADNP","TT_ADCP","TT_FcgR2a","TT_FcgR3b","TT_Bmem",
  "PT_IgG","PT_IgG1","PT_IgG2","PT_IgG3","PT_IgG4","PT_ADCD","PT_ADNP","PT_ADCP","PT_FcgR2a","PT_FcgR3b","PT_Bmem",
  "FHA_IgG","FHA_IgG1","FHA_IgG2","FHA_IgG3","FHA_IgG4","FHA_ADCD","FHA_ADNP","FHA_ADCP","FHA_FcgR2a","FHA_FcgR3b","FHA_Bmem",
  "PRN_IgG","PRN_IgG1","PRN_IgG2","PRN_IgG3","PRN_IgG4","PRN_ADCD","PRN_ADNP","PRN_ADCP","PRN_FcgR2a","PRN_FcgR3b",
  "FIM_IgG","FIM_IgG1","FIM_IgG2","FIM_IgG3","FIM_IgG4","FIM_ADCD","FIM_ADNP","FIM_ADCP","FIM_FcgR2a","FIM_FcgR3b",
  "PT_PTNA")

## ---- derived, so it cannot drift from the panel -----------------------------
## Previously a hand-maintained second list, which is two places to forget.
## The whole-bacterium display features are excluded as well as total IgG:
## neither has a matched antigen-specific total to be standardised against.
BUBBLE_INCLUDE_FEATURE_WO <- setdiff(
  BUBBLE_INCLUDE_FEATURE,
  c(BUBBLE_IGGLIST,
    paste(BUBBLE_FUNCTIONAL_REMAP$display_antigen,
          BUBBLE_FUNCTIONAL_REMAP$display_analyte, sep = "_")))

## ---- sanity checks, so a future edit fails loudly ---------------------------
stopifnot(
  !anyDuplicated(BUBBLE_INCLUDE_FEATURE),
  all(BUBBLE_IGGLIST %in% BUBBLE_INCLUDE_FEATURE),
  length(BUBBLE_INCLUDE_FEATURE_WO) < length(BUBBLE_INCLUDE_FEATURE))
