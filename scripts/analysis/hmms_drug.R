################################################################################
##                                                                            ##
##                            EMA DRUG HMM                                    ##
##                                                                            ##
##  Multilevel HMM on heroin-WTP value and drug-urge for OUD participants who ##
##  used heroin during the study window. Two-state vs one-state model         ##
##  comparison, then state probabilities are interpreted with downstream      ##
##  regression models against urge, value, drug use, and cue exposure.        ##
##                                                                            ##
##  Most of the per-cell logic lives in RunHmmCellAnalysis(); this script     ##
##  is the configuration block plus the object-name bindings that             ##
##  downstream files expect to find in the saved RDATA bundle.                ##
##                                                                            ##
##  Sourcing this script fits every prior set in PRIOR_SETS in turn. The      ##
##  weak-prior run suffixes its objects ("Weak"), chain files, and results    ##
##  bundle ("_weak_prior") so it cannot overwrite the primary analysis.       ##
##                                                                            ##
################################################################################

library(here)

# Load shared resources (packages, %nin%, themes, conflict preferences).
source(here::here("src", "core", "main_code_resources.R"))
source(file.path(SRC_HMM_DIR, "hmm_code_resources.R"))
source(file.path(SRC_HMM_DIR, "run_hmm_cell.R"))


################################################################################
##                                                                            ##
##                                CONSTANTS                                   ##
##                                                                            ##
################################################################################

# Hyper-priors for each prior set. The strong set encodes the substantive
# expectation of a high-urge, high-value state; the weak set is flat in
# both the transition matrix and the emission means.
PRIOR_SETS <- list(
  strong = list(gammaMatrix     = c(0.9, 0.1,
                                    0.7, 0.3),
                urgeEmissPrior  = c(-3, 15),
                valueEmissPrior = c(-1, 5)),
  weak   = list(gammaMatrix     = c(0.5, 0.5,
                                    0.5, 0.5),
                urgeEmissPrior  = c(0, 0),
                valueEmissPrior = c(0, 0))
)


################################################################################
##                                                                            ##
##                                 ANALYSIS                                   ##
##                                                                            ##
################################################################################

wtpDat <- ReadPublicWtpData()

for (priorSetName in names(PRIOR_SETS)) {

  objectSuffix <- PriorObjectSuffix(priorSetName)
  fileSuffix   <- PriorFileSuffix(priorSetName)

  resultsOutputFile <- file.path(
    RESULTS_MODELS_DIR,
    PriorResultsFile(DRUG_HMM_RESULTS_FILE, priorSetName))

  # Cell config: Drug, OUD only, exclude non-heroin users.
  drugOudConfig <- c(list(
    goodId      = GOOD_HEROIN,
    groupValue  = OUD_GROUP,
    urgeCol     = "centPromptUrgeHeroin",
    excludeSubs = NON_HEROIN_USER_IDS,
    modelName   = "centered_urge_value_num_states",
    sampleName  = paste0("drug_prompt_level_oud", fileSuffix),
    outputDir   = RESULTS_MONTE_CARLO_DIR,
    refit       = TRUE
  ), PRIOR_SETS[[priorSetName]])

  # Run the full per-cell analysis.
  drugResults <- RunHmmCellAnalysis(drugOudConfig, wtpData = wtpDat)

  # Bind the cell results to their object names. These same names are saved
  # into the RDATA bundle below and consumed by downstream scripts.
  savedObjectNames <- BindResultObjects(list(
    drugOudHmmMatrixDat     = drugResults$matrixDat,
    drugOudHmmTwoState      = drugResults$twoStateChains,
    drugOudHmmOneState      = drugResults$oneStateChains,
    drugOudHmmComparison    = drugResults$bicDiff,
    drugOudHmmCravingState  = drugResults$cravingState,
    drugOudHmmStateTransDat = drugResults$stateTrans,
    drugOudHmmFinalDat      = drugResults$regressionData,
    drugOudHmmUrgeModel     = drugResults$urgeModel,
    drugOudHmmValueModel    = drugResults$valueModel,
    drugOudHmmDrugUseModel  = drugResults$drugUseModel,
    drugOudHmmCueModel      = drugResults$cueModel
  ), objectSuffix)

  # Bound for interactive inspection only; not saved into the bundle.
  BindResultObjects(list(
    drugOudHmmTransSummary = drugResults$transSummary,
    drugOudHmmEmissSummary = drugResults$emissSummary
  ), objectSuffix)

  # Save estimation files.
  if (!dir.exists(dirname(resultsOutputFile))) {
    dir.create(dirname(resultsOutputFile), recursive = TRUE)
  }

  save(list = savedObjectNames, file = resultsOutputFile)

}
