################################################################################
##                                                                            ##
##                      EMA HMM PRIOR DETERMINATION                           ##
##                                                                            ##
##  Derives empirical starting values for the multilevel-HMM hyper-priors     ##
##  consumed by hmms_drug.R, hmms_sweet.R and hmms_savory.R, for              ##
##  every (good x group) cell those scripts fit.                              ##
##                                                                            ##
##  Each participant-day is provisionally labeled "elevated"                  ##
##  (participant-centered urge and participant-centered value both above that ##
##  participant's own mean) or "baseline". Those labels feed two models per   ##
##  cell:                                                                     ##
##                                                                            ##
##    - one emission model, whose per-state marginal means become the         ##
##      `urgeEmissPrior` and `valueEmissPrior` config fields;                 ##
##    - two intercept-only transition models, whose fitted probabilities      ##
##      become the `gammaMatrix` config field.                                ##
##                                                                            ##
##  These are priors, not results. The labeling rule is a crude threshold     ##
##  split and exists only to put the hyper-priors in a plausible region.      ##
##                                                                            ##
################################################################################

library(here)

# Load shared resources (packages, %nin%, themes, conflict preferences).
source(here::here("src", "core", "main_code_resources.R"))
source(file.path(SRC_HMM_DIR, "hmm_code_resources.R"))
source(file.path(SRC_HMM_DIR, "run_hmm_cell.R"))
source(file.path(SRC_HMM_DIR, "hmm_priors.R"))


################################################################################
##                                                                            ##
##                                CONSTANTS                                   ##
##                                                                            ##
################################################################################

# One entry per (good x group) cell fitted by the hmms_*.R scripts. This
# mirrors CELL_SPECS in scripts/analysis/value_models.R; CONTROL x heroin is
# absent from both because no model is fitted for it.
CELL_SPECS <- list(
  list(goodId      = GOOD_HEROIN,
       groupValue  = OUD_GROUP,
       urgeCol     = "centPromptUrgeHeroin",
       excludeSubs = NON_HEROIN_USER_IDS),
  list(goodId      = GOOD_SNICKERS,
       groupValue  = OUD_GROUP,
       urgeCol     = "centPromptUrgeSweet",
       excludeSubs = numeric(0)),
  list(goodId      = GOOD_SNICKERS,
       groupValue  = CONTROL_GROUP,
       urgeCol     = "centPromptUrgeSweet",
       excludeSubs = numeric(0)),
  list(goodId      = GOOD_DORITOS,
       groupValue  = OUD_GROUP,
       urgeCol     = "centPromptUrgeSavory",
       excludeSubs = numeric(0)),
  list(goodId      = GOOD_DORITOS,
       groupValue  = CONTROL_GROUP,
       urgeCol     = "centPromptUrgeSavory",
       excludeSubs = numeric(0))
)


################################################################################
##                                                                            ##
##                                 ANALYSIS                                   ##
##                                                                            ##
################################################################################

wtpDat <- ReadPublicWtpData()

priorResults <- lapply(CELL_SPECS, RunPriorCell, wtpData = wtpDat)
names(priorResults) <- vapply(CELL_SPECS, CellLabel, character(1))

emissionPriorDat <- StackPriorComponent(priorResults, "emissionMeans") %>%
  dplyr::arrange(cell, variable, state)

transitionPriorDat <- StackPriorComponent(priorResults, "transitionProbs") %>%
  dplyr::arrange(cell, fromState, toState)

print(emissionPriorDat, n = Inf)
print(transitionPriorDat, n = Inf)
