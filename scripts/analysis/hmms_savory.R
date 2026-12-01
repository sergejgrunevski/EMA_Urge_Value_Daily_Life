################################################################################
##                                                                            ##
##                            EMA SAVORY HMM                                  ##
##                                                                            ##
##  Multilevel HMMs on doritos-WTP value and savory-urge, run separately      ##
##  for OUD and CONTROL groups. CONTROL cells skip the drug-use and           ##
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
                  urgeEmissPrior  = c(-4, 18.5),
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
      PriorResultsFile(SAVORY_HMM_RESULTS_FILE, priorSetName))

  # --- Savory, OUD ------------------------------------------------------------

  savoryOudConfig <- c(list(
    goodId     = GOOD_DORITOS,
    groupValue = OUD_GROUP,
    urgeCol    = "centPromptUrgeSavory",
    modelName  = "centered_urge_value_num_states",
    sampleName = paste0("savory_prompt_level_oud", fileSuffix),
    outputDir  = RESULTS_MONTE_CARLO_DIR,
    refit      = TRUE
  ), PRIOR_SETS[[priorSetName]])

  savoryOudResults <- RunHmmCellAnalysis(savoryOudConfig, wtpData = wtpDat)

  savoryOudNames <- BindResultObjects(list(
    savoryOudHmmMatrixDat     = savoryOudResults$matrixDat,
    savoryOudHmmTwoState      = savoryOudResults$twoStateChains,
    savoryOudHmmOneState      = savoryOudResults$oneStateChains,
    savoryOudHmmComparison    = savoryOudResults$bicDiff,
    savoryOudHmmCravingState  = savoryOudResults$cravingState,
    savoryOudHmmStateTransDat = savoryOudResults$stateTrans,
    savoryOudHmmFinalDat      = savoryOudResults$regressionData,
    savoryOudHmmUrgeModel     = savoryOudResults$urgeModel,
    savoryOudHmmValueModel    = savoryOudResults$valueModel,
    savoryOudHmmDrugUseModel  = savoryOudResults$drugUseModel,
    savoryOudHmmCueModel      = savoryOudResults$cueModel
  ), objectSuffix)


  # --- Savory, CONTROL --------------------------------------------------------

  savoryControlConfig <- c(list(
    goodId     = GOOD_DORITOS,
    groupValue = CONTROL_GROUP,
    urgeCol    = "centPromptUrgeSavory",
    modelName  = "centered_urge_value_num_states",
    sampleName = paste0("savory_prompt_level_control", fileSuffix),
    outputDir  = RESULTS_MONTE_CARLO_DIR,
    refit      = TRUE
  ), PRIOR_SETS[[priorSetName]])

  savoryControlResults <- RunHmmCellAnalysis(savoryControlConfig,
                                             wtpData = wtpDat)

  savoryControlNames <- BindResultObjects(list(
    savoryControlHmmMatrixDat     = savoryControlResults$matrixDat,
    savoryControlHmmTwoState      = savoryControlResults$twoStateChains,
    savoryControlHmmOneState      = savoryControlResults$oneStateChains,
    savoryControlHmmComparison    = savoryControlResults$bicDiff,
    savoryControlHmmCravingState  = savoryControlResults$cravingState,
    savoryControlHmmStateTransDat = savoryControlResults$stateTrans,
    savoryControlHmmFinalDat      = savoryControlResults$regressionData,
    savoryControlHmmUrgeModel     = savoryControlResults$urgeModel,
    savoryControlHmmValueModel    = savoryControlResults$valueModel
  ), objectSuffix)


  # --- Save estimation files --------------------------------------------------

  if (!dir.exists(dirname(resultsOutputFile))) {
    dir.create(dirname(resultsOutputFile), recursive = TRUE)
  }

  save(list = c(savoryOudNames, savoryControlNames),
       file = resultsOutputFile)

}
