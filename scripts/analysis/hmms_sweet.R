################################################################################
##                                                                            ##
##                            EMA SWEET HMM                                   ##
##                                                                            ##
##  Multilevel HMMs on snickers-WTP value and sweet-urge, run separately      ##
##  for OUD and CONTROL groups. Each cell follows the standard pipeline:      ##
##  fit two-state and one-state models, BIC-compare, decode states, fit       ##
##  downstream regression models. CONTROL cells skip the drug-use and         ##
##  cue-exposure models because controls did not use heroin.                  ##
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

# Hyper-priors shared by the OUD and CONTROL cells, which mildly favor state
# persistence and a high-urge state. The weak-prior sensitivity analysis is
# run for the drug HMM only.
PRIOR_SETS <- list(
  strong = list(gammaMatrix     = c(0.9, 0.1,
                                    0.7, 0.3),
                urgeEmissPrior  = c(-4, 16),
                valueEmissPrior = c(0, 2))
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
      PriorResultsFile(SWEET_HMM_RESULTS_FILE, priorSetName))

  # --- Sweet, OUD -------------------------------------------------------------

  sweetOudConfig <- c(list(
    goodId     = GOOD_SNICKERS,
    groupValue = OUD_GROUP,
    urgeCol    = "centPromptUrgeSweet",
    modelName  = "centered_urge_value_num_states",
    sampleName = paste0("sweet_prompt_level_oud", fileSuffix),
    outputDir  = RESULTS_MONTE_CARLO_DIR,
    refit      = TRUE
  ), PRIOR_SETS[[priorSetName]])

  sweetOudResults <- RunHmmCellAnalysis(sweetOudConfig, wtpData = wtpDat)

  sweetOudNames <- BindResultObjects(list(
    sweetOudHmmMatrixDat     = sweetOudResults$matrixDat,
    sweetOudHmmTwoState      = sweetOudResults$twoStateChains,
    sweetOudHmmOneState      = sweetOudResults$oneStateChains,
    sweetOudHmmComparison    = sweetOudResults$bicDiff,
    sweetOudHmmCravingState  = sweetOudResults$cravingState,
    sweetOudHmmStateTransDat = sweetOudResults$stateTrans,
    sweetOudHmmFinalDat      = sweetOudResults$regressionData,
    sweetOudHmmUrgeModel     = sweetOudResults$urgeModel,
    sweetOudHmmValueModel    = sweetOudResults$valueModel,
    sweetOudHmmDrugUseModel  = sweetOudResults$drugUseModel,
    sweetOudHmmCueModel      = sweetOudResults$cueModel
  ), objectSuffix)


  # --- Sweet, CONTROL ---------------------------------------------------------

  sweetControlConfig <- c(list(
    goodId     = GOOD_SNICKERS,
    groupValue = CONTROL_GROUP,
    urgeCol    = "centPromptUrgeSweet",
    modelName  = "centered_urge_value_num_states",
    sampleName = paste0("sweet_prompt_level_control", fileSuffix),
    outputDir  = RESULTS_MONTE_CARLO_DIR,
    refit      = TRUE
  ), PRIOR_SETS[[priorSetName]])

  sweetControlResults <- RunHmmCellAnalysis(sweetControlConfig,
                                            wtpData = wtpDat)

  sweetControlNames <- BindResultObjects(list(
    sweetControlHmmMatrixDat     = sweetControlResults$matrixDat,
    sweetControlHmmTwoState      = sweetControlResults$twoStateChains,
    sweetControlHmmOneState      = sweetControlResults$oneStateChains,
    sweetControlHmmComparison    = sweetControlResults$bicDiff,
    sweetControlHmmCravingState  = sweetControlResults$cravingState,
    sweetControlHmmStateTransDat = sweetControlResults$stateTrans,
    sweetControlHmmFinalDat      = sweetControlResults$regressionData,
    sweetControlHmmUrgeModel     = sweetControlResults$urgeModel,
    sweetControlHmmValueModel    = sweetControlResults$valueModel
  ), objectSuffix)


  # --- Save estimation files --------------------------------------------------

  if (!dir.exists(dirname(resultsOutputFile))) {
    dir.create(dirname(resultsOutputFile), recursive = TRUE)
  }

  save(list = c(sweetOudNames, sweetControlNames),
       file = resultsOutputFile)

}
