################################################################################
##                                                                            ##
##                       HMM CELL-ANALYSIS ORCHESTRATION                      ##
##                                                                            ##
##  RunHmmCellAnalysis() runs one full HMM analysis cell (e.g. "Drug OUD",    ##
##  "Sweet OUD", "Sweet CONTROL"). Each hmms_*.R analysis script builds       ##
##  a config, calls this helper, binds the returned components to the object  ##
##  names downstream scripts expect, and saves the bundle.                    ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                                CONSTANTS                                   ##
##                                                                            ##
################################################################################

# Default model shape for the 28-day EMA cells. Override in the config only
# if a specific cell needs different values. The matching DEFAULT_NUM_ITER
# and DEFAULT_NUM_BURN live in hmm_code_resources.R, which the simulation
# script also sources.
DEFAULT_NUM_STATES <- 2
DEFAULT_NUM_VARS   <- 2

# Reference chain used for Viterbi-decoded state probabilities.
VITERBI_CHAIN_INDEX <- 1L

# wtpDat goods that map to each cell's `goodId` config field.
GOOD_HEROIN   <- "heroin"
GOOD_SNICKERS <- "snickers"
GOOD_DORITOS  <- "doritos"

# Prior sets an analysis script can be run under. "strong" is the primary
# analysis; "weak" is the prior sensitivity run. Each analysis script runs
# both in turn.
PRIOR_SET_NAMES <- c("strong", "weak")

# Appended to object names (camelCase) and to chain-file sample names and
# the results file (snake_case) so a weak-prior run cannot overwrite the
# primary analysis. The strong prior adds nothing, because downstream
# plotting and table code expects those names unchanged.
WEAK_OBJECT_SUFFIX <- "Weak"
WEAK_FILE_SUFFIX   <- "_weak_prior"


################################################################################
##                                                                            ##
##                                PRIOR SETS                                  ##
##                                                                            ##
################################################################################

#' Reject a prior set name that is not one of PRIOR_SET_NAMES.
#' Internal.
#'
#' Args:
#'   priorSetName (str): the requested name.
#'
#' Returns:
#'   str: `priorSetName`, unchanged.
.CheckedPriorSetName <- function(priorSetName) {
    if (!priorSetName %in% PRIOR_SET_NAMES) {
        stop("Unknown prior set '", priorSetName, "'. Expected one of: ",
             paste(PRIOR_SET_NAMES, collapse = ", "), ".", call. = FALSE)
    }
    priorSetName
}

#' Suffix distinguishing a weak-prior run's objects.
#'
#' The name is validated here because an unrecognized one would otherwise
#' fall through to the empty suffix and silently overwrite the primary
#' analysis with a sensitivity run's results.
#'
#' Args:
#'   priorSetName (str): one of PRIOR_SET_NAMES.
#'
#' Returns:
#'   str: WEAK_OBJECT_SUFFIX for the weak prior, "" for the strong prior.
PriorObjectSuffix <- function(priorSetName) {
    if (.CheckedPriorSetName(priorSetName) == "weak") {
        return(WEAK_OBJECT_SUFFIX)
    }
    ""
}

#' Suffix distinguishing a weak-prior run's chain and results files.
#'
#' Validated for the same reason as PriorObjectSuffix().
#'
#' Args:
#'   priorSetName (str): one of PRIOR_SET_NAMES.
#'
#' Returns:
#'   str: WEAK_FILE_SUFFIX for the weak prior, "" for the strong prior.
PriorFileSuffix <- function(priorSetName) {
    if (.CheckedPriorSetName(priorSetName) == "weak") {
        return(WEAK_FILE_SUFFIX)
    }
    ""
}

#' Results file name for a prior set.
#'
#' Args:
#'   resultsFile (str): the strong-prior file name, e.g.
#'     "drug_hmm_results.RDATA".
#'   priorSetName (str): one of PRIOR_SET_NAMES.
#'
#' Returns:
#'   str: the file name to write, tagged for the weak prior.
PriorResultsFile <- function(resultsFile, priorSetName) {
    sub("\\.RDATA$", paste0(PriorFileSuffix(priorSetName), ".RDATA"),
        resultsFile)
}

#' Bind analysis results to their public object names, suffixed.
#'
#' Args:
#'   objects (list): named results; names are the strong-prior object names.
#'   suffix (str): output of PriorObjectSuffix().
#'   envir (environment): where to bind; defaults to the global environment
#'     so that top-level script code and save() both see the objects.
#'
#' Returns:
#'   character: the bound names, ready to pass to save(list = ...).
BindResultObjects <- function(objects, suffix, envir = globalenv()) {
    names(objects) <- paste0(names(objects), suffix)
    list2env(objects, envir = envir)
    names(objects)
}


################################################################################
##                                                                            ##
##                         DATA-PREPARATION HELPERS                           ##
##                                                                            ##
################################################################################

#' Build the matrix that mHMM consumes for one cell, plus a parallel lookup
#' from row position back to (participant, emaDay) so state
#' probabilities can be re-attached on the correct calendar day later.
#'
#' Args:
#'   wtpData (tibble): the WTP data set (one row per
#'     participant-day-good-quant).
#'   goodId (str): one of "heroin", "snickers", "doritos".
#'   groupValue (str): "OUD" or "CONTROL".
#'   urgeCol (str): name of the centered-urge column for this good
#'     (e.g. "centPromptUrgeHeroin").
#'   excludeSubs (numeric): participant IDs to drop entirely (e.g.
#'     non-heroin OUD).
#'
#' Returns:
#'   list with:
#'     $matrix   (matrix): the (participant, momentUrge, momentValue) input
#'       for mHMM.
#'     $dayLookup (tibble): one row per row of $matrix, with columns
#'       participant, emaDay, occasion (1..n per participant). Used to re-attach
#'       calendar emaDay onto Viterbi-decoded states.
BuildCellHmmInput <- function(wtpData, goodId, groupValue, urgeCol,
                              excludeSubs = numeric(0)) {
    # Day-level mean value, mean-centered per participant. Pool across all
    # observations within (participant, emaDay, urgeCol); centring is done
    # by hand with na.rm = TRUE so any (participant, emaDay) with all-NA value
    # observations doesn't poison the entire participant's centered series.
    #
    # Days must be in study order within each participant, since that is the
    # sequence the HMM is fitted on, and summarize(.by) keeps first-appearance
    # order rather than sorting. Participants keep their input order, which
    # decides the subject order mHMM samples in.
    participantOrder <- unique(wtpData$participant)
    daily <- wtpData %>%
        dplyr::filter(!participant %in% excludeSubs,
                      group == groupValue,
                      good == goodId) %>%
        dplyr::arrange(match(participant, participantOrder), emaDay) %>%
        dplyr::select(participant, emaDay, value, quant, good,
                      dplyr::all_of(urgeCol)) %>%
        dplyr::summarize(dayValue = mean(value, na.rm = TRUE),
                         .by = c(participant, emaDay,
                                 !!rlang::sym(urgeCol))) %>%
        dplyr::mutate(.by = participant,
                      centValue = dayValue - mean(dayValue, na.rm = TRUE))
    
    # Day lookup keeps the study day (emaDay) alongside a sequential
    # occasion index. The matrix carries momentUrge/momentValue only. Both come
    # from the same tibble in the same order, so the row-i correspondence holds
    # regardless of how wtpDat was sorted upstream.
    dayLookup <- daily %>%
        dplyr::select(participant, emaDay) %>%
        dplyr::mutate(.by = participant, occasion = dplyr::row_number())
    
    matrixInput <- daily %>%
        dplyr::transmute(participant = participant,
                         momentUrge = !!rlang::sym(urgeCol),
                         momentValue = centValue) %>%
        dplyr::mutate(dplyr::across(dplyr::everything(),
                                    ~ dplyr::na_if(.x, NaN))) %>%
        as.matrix()
    
    list(matrix = matrixInput, dayLookup = dayLookup)
}

#' Build the per-(participant, emaDay) regression-input data set for one cell:
#' day-level value per good, joined to centered state probabilities, with
#' all the auxiliary urge and cue-exposure variables the downstream
#' regression models need.
#'
#' Args:
#'   wtpData (tibble): the WTP data set.
#'   groupValue (str): "OUD" or "CONTROL".
#'   excludeSubs (numeric): participant IDs to drop.
#'   stateTransData (tibble): the output of BindChainStateProbs() with
#'     calendar emaDay re-attached.
#'
#' Returns:
#'   tibble: regression-ready data.
BuildCellRegressionData <- function(wtpData, groupValue,
                                    excludeSubs = numeric(0),
                                    stateTransData) {
    wtpData %>%
        dplyr::filter(!participant %in% excludeSubs, group == groupValue) %>%
        dplyr::select(participant, emaDay, value, quant, good,
                      centPromptUrgeHeroin, centPromptUrgeSweet,
                      centPromptUrgeSavory, opioidUse,
                      centPromptCueExposure, meanPromptCueExposure) %>%
        dplyr::summarize(dayValue = mean(value, na.rm = TRUE),
                         .by = c(participant, emaDay, good,
                                 centPromptUrgeHeroin, centPromptUrgeSweet,
                                 centPromptUrgeSavory, opioidUse,
                                 centPromptCueExposure, meanPromptCueExposure)) %>%
        dplyr::mutate(.by = c(participant, good), .after = good,
                      centValue = dayValue - mean(dayValue, na.rm = TRUE)) %>%
        dplyr::select(!dayValue) %>%
        tidyr::pivot_wider(names_from = good, values_from = centValue) %>%
        dplyr::rename(centValueHeroin = heroin,
                      centValueSweet  = snickers,
                      centValueSavory = doritos) %>%
        dplyr::left_join(stateTransData, by = c("participant", "emaDay"))
}


################################################################################
##                                                                            ##
##                         REGRESSION-MODEL HELPERS                           ##
##                                                                            ##
################################################################################

#' Fit a `lmer` predicting craving-state probability from urge variables.
#' Drops the heroin urge term for CONTROL cells where heroin urges are
#' uninformative (controls did not use heroin).
#'
#' Args:
#'   data (tibble): regression-ready data.
#'   includeHeroin (logical): whether to include centPromptUrgeHeroin.
#'
#' Returns:
#'   lmerMod.
FitUrgeModel <- function(data, includeHeroin) {
    rhs <- if (includeHeroin) {
        "centPromptUrgeHeroin + centPromptUrgeSweet + centPromptUrgeSavory"
    } else {
        "centPromptUrgeSweet + centPromptUrgeSavory"
    }
    formula <- stats::as.formula(
        paste("pCraving ~", rhs, "+ (1 | participant)"))
    model <- lmerTest::lmer(formula, data = data, REML = FALSE,
                            control = lme4::lmerControl(optimizer = "bobyqa"))
    print(summary(model))
    model
}

#' Fit a `lmer` predicting craving-state probability from value variables.
#'
#' Args:
#'   data (tibble): regression-ready data.
#'   includeHeroin (logical): whether to include centValueHeroin.
#'
#' Returns:
#'   lmerMod.
FitValueModel <- function(data, includeHeroin) {
    rhs <- if (includeHeroin) {
        "centValueHeroin + centValueSweet + centValueSavory"
    } else {
        "centValueSweet + centValueSavory"
    }
    formula <- stats::as.formula(
        paste("pCraving ~", rhs, "+ (1 | participant)"))
    model <- lmerTest::lmer(formula, data = data, REML = FALSE,
                            control = lme4::lmerControl(optimizer = "bobyqa"))
    print(summary(model))
    model
}

#' Fit a `glmer` predicting drug use from craving-state probability. Only
#' sensible for OUD cells.
FitDrugUseModel <- function(data) {
    model <- lme4::glmer(opioidUse ~ pCraving + (1 | participant),
                         data = data,
                         family = stats::binomial(link = "logit"),
                         control = DrugUseGlmerControl())
    print(summary(model))
    model
}


#' Fit a `lmer` predicting craving-state probability from cue-exposure
#' variables. Only fitted for OUD cells.
FitCueModel <- function(data) {
    model <- lmerTest::lmer(pCraving ~ meanPromptCueExposure +
                                centPromptCueExposure + (1 | participant),
                            data = data, REML = FALSE,
                            control = lme4::lmerControl(optimizer = "bobyqa"))
    print(summary(model))
    model
}


################################################################################
##                                                                            ##
##                       FULL PER-CELL ORCHESTRATION                          ##
##                                                                            ##
################################################################################

#' Run one HMM analysis cell end-to-end.
#'
#' Builds the cell-specific HMM input data (with calendar-day lookup),
#' fits two-state and one-state HMMs, runs convergence checks, computes
#' the mean BIC difference, decodes Viterbi state probabilities for all
#' chains and re-attaches them to their study day through the day lookup
#' (row position alone would misalign days with missing data), then fits the
#' regression models that interpret the state probabilities.
#'
#' Args:
#'   cellConfig (list): Required fields:
#'       goodId, groupValue, urgeCol, gammaMatrix, urgeEmissPrior,
#'       valueEmissPrior, sampleName, modelName, outputDir
#'     Optional fields (with defaults):
#'       excludeSubs (default numeric(0))
#'       numIter, numBurn, numStates, numVars (defaults from constants)
#'       includeHeroinInModels (default groupValue == OUD_GROUP)
#'       fitDrugUseAndCueModels (default groupValue == OUD_GROUP)
#'       refit (default TRUE): TRUE refits both the two-state and the
#'         one-state model unconditionally, discarding and overwriting any
#'         chain .rds files a previous run left in `outputDir` under the
#'         same (modelName, sampleName). FALSE skips the two FitMhmm()
#'         calls and goes straight to loading those saved chains; use it
#'         when iterating on convergence checks, BIC, Viterbi decoding, or
#'         downstream regressions without re-fitting. The .rds files from a
#'         previous run must already exist in that case.
#'   wtpData (tibble): the wtpDat data set.
#'
#' Returns:
#'   list with: matrixDat, dayLookup, twoStateChains, oneStateChains,
#'     bicDiff, cravingState, stateTrans, regressionData, urgeModel,
#'     valueModel, drugUseModel (NULL if not fit), cueModel (NULL if
#'     not fit),
#'     transSummary, emissSummary, twoStatePsrf, oneStatePsrf,
#'     twoStateMpsrf, oneStateMpsrf.
RunHmmCellAnalysis <- function(cellConfig, wtpData) {
    cfg <- .ResolveCellConfig(cellConfig)
    
    # Build the input matrix and the parallel lookup that maps each matrix
    # row back to its study day.
    cellInput <- BuildCellHmmInput(wtpData, cfg$goodId, cfg$groupValue,
                                   cfg$urgeCol, cfg$excludeSubs)
    
    emissMatrixTwoState <- list(matrix(cfg$urgeEmissPrior,  nrow = 1),
                                matrix(cfg$valueEmissPrior, nrow = 1))
    emissMatrixOneState <- list(matrix(c(0), nrow = 1),
                                matrix(c(0), nrow = 1))
    
    if (cfg$refit) {
        # Delete the previous run's chains before fitting. saveRDS() does
        # overwrite a file it reaches, but a chain that errors out never
        # reaches its own file, and the reload below would then pool chains
        # from two different fits into one bundle.
        .RemoveExistingChainFiles(cfg$outputDir, cfg$modelName,
                                  cfg$sampleName,
                                  numStates = cfg$numStates)
        .RemoveExistingChainFiles(cfg$outputDir, cfg$modelName,
                                  cfg$sampleName, numStates = 1)
        
        FitMhmm(dataSet     = cellInput$matrix,
                numStates   = cfg$numStates,
                numVars     = cfg$numVars,
                numIter     = cfg$numIter,
                numBurn     = cfg$numBurn,
                gammaMatrix = cfg$gammaMatrix,
                emissMatrix = emissMatrixTwoState,
                outputDir   = cfg$outputDir,
                modelName   = cfg$modelName,
                sampleName  = cfg$sampleName)
        
        # One-state fit (no transition matrix needed).
        FitMhmm(dataSet     = cellInput$matrix,
                numStates   = 1,
                numVars     = cfg$numVars,
                numIter     = cfg$numIter,
                numBurn     = cfg$numBurn,
                emissMatrix = emissMatrixOneState,
                outputDir   = cfg$outputDir,
                modelName   = cfg$modelName,
                sampleName  = cfg$sampleName)
    } else {
        .StopIfChainsMissing(cfg$outputDir, cfg$modelName, cfg$sampleName,
                             numStates = cfg$numStates)
        .StopIfChainsMissing(cfg$outputDir, cfg$modelName, cfg$sampleName,
                             numStates = 1)
    }
    
    # Reload the saved chains from disk before the convergence checks and BIC.
    twoStateChains <- .LoadHmmChains(cfg$outputDir, cfg$modelName,
                                     cfg$sampleName, numStates = 2)
    oneStateChains <- .LoadHmmChains(cfg$outputDir, cfg$modelName,
                                     cfg$sampleName, numStates = 1)
    
    # BIC, CCIs, and MAP estimates summarize PD_subj without re-indexing, so
    # chains written before burn_custom() trimmed it would
    # silently fold burn-in draws into those numbers.
    .StopIfNotFullyBurned(twoStateChains, cfg$numStates)
    .StopIfNotFullyBurned(oneStateChains, 1)
    
    # FitMhmm() already enforces the convergence gate when refit = TRUE.
    # Re-checking here is what covers the refit = FALSE path, where the
    # chains come from a previous run that may pre-date the gate.
    twoStateDiagnostics <- ModelDiagnostics(twoStateChains,
                                            numStates = cfg$numStates)
    oneStateDiagnostics <- ModelDiagnostics(oneStateChains,
                                            numStates = 1)
    .StopIfNotConverged(twoStateDiagnostics, cfg$numStates)
    .StopIfNotConverged(oneStateDiagnostics, 1)
    
    # Convergence checks (side effect: prints) and parameter HDIs.
    HmmCheckTrans(twoStateChains)
    HmmCheckEmiss(twoStateChains, numVars = cfg$numVars)
    transSummary <- HmmTransMeansHdis(twoStateChains)
    emissSummary <- HmmEmissMeansHdis(twoStateChains)
    
    bicDiff <- HmmBicDiff(oneStateChains, twoStateChains)
    
    # mHMM's state numbering is arbitrary, so which state is the craving
    # state is read off the emission means, falling back to which state is
    # less persistent, rather than assumed.
    cravingState <- IdentifyCravingState(emissSummary, transSummary)
    
    # Viterbi decoding across all chains, with calendar emaDay recovered
    # via the dayLookup.
    # Average each day's state probabilities over chains first; grouping by
    # each chain's decoded state would split a day the chains disagree on
    # into two rows.
    stateTrans <- BindChainStateProbs(modelChains = twoStateChains,
                                      dataMatrix = cellInput$matrix) %>%
        LabelStateProbs(cravingState) %>%
        dplyr::left_join(cellInput$dayLookup,
                         by = c("participant", "occasion")) %>%
        dplyr::summarize(.by = c("participant", "emaDay"),
                         pCraving  = mean(pCraving,  na.rm = TRUE),
                         pBaseline = mean(pBaseline, na.rm = TRUE)) %>%
        dplyr::mutate(state = factor(
            dplyr::if_else(pCraving > pBaseline,
                           STATE_NAME_CRAVING, STATE_NAME_BASELINE),
            levels = c(STATE_NAME_BASELINE, STATE_NAME_CRAVING)))
    
    regressionData <- BuildCellRegressionData(wtpData,
                                              groupValue = cfg$groupValue,
                                              excludeSubs = cfg$excludeSubs,
                                              stateTransData = stateTrans)
    
    urgeModel    <- FitUrgeModel(regressionData,
                                 includeHeroin = cfg$includeHeroinInModels)
    valueModel   <- FitValueModel(regressionData,
                                  includeHeroin = cfg$includeHeroinInModels)
    drugUseModel <- if (cfg$fitDrugUseAndCueModels)
        FitDrugUseModel(regressionData) else NULL
    cueModel     <- if (cfg$fitDrugUseAndCueModels)
        FitCueModel(regressionData) else NULL
    
    list(matrixDat      = cellInput$matrix,
         dayLookup      = cellInput$dayLookup,
         twoStateChains = twoStateChains,
         oneStateChains = oneStateChains,
         bicDiff        = bicDiff,
         cravingState   = cravingState,
         stateTrans     = stateTrans,
         regressionData = regressionData,
         urgeModel      = urgeModel,
         valueModel     = valueModel,
         drugUseModel   = drugUseModel,
         cueModel       = cueModel,
         transSummary   = transSummary,
         emissSummary   = emissSummary,
         twoStatePsrf   = twoStateDiagnostics$psrf,
         oneStatePsrf   = oneStateDiagnostics$psrf,
         twoStateMpsrf  = twoStateDiagnostics$mpsrf,
         oneStateMpsrf  = oneStateDiagnostics$mpsrf)
}

#' Delete any saved chain files for one model of a cell, so a refit
#' cannot leave chains from an earlier fit behind.
#'
#' Args:
#'   outputDir (str): directory holding the chain .rds files.
#'   modelName (str): file-name prefix.
#'   sampleName (str): file-name suffix identifying the cell.
#'   numStates (int): which model's chains to delete.
#'
#' Returns:
#'   character: the paths that were deleted, invisibly.
.RemoveExistingChainFiles <- function(outputDir, modelName, sampleName,
                                      numStates) {
    existing <- HmmChainPaths(outputDir, modelName, sampleName, numStates)
    existing <- existing[file.exists(existing)]
    if (length(existing) == 0) {
        return(invisible(existing))
    }
    isRemoved <- file.remove(existing)
    if (!all(isRemoved)) {
        stop("Could not delete the ", numStates, "-state chain file(s):\n  ",
             paste(existing[!isRemoved], collapse = "\n  "),
             "\nRefitting would leave chains from the previous fit in place.",
             call. = FALSE)
    }
    invisible(existing)
}

#' Fail loudly when chains still carry burn-in draws inside PD_subj.
#' Reachable via refit = FALSE, where the chains come from a run that
#' predates burn_custom() trimming the nested matrices.
#' Internal.
.StopIfNotFullyBurned <- function(chains, numStates) {
    stale <- which(!vapply(chains, IsFullyBurned, logical(1)))
    if (length(stale) == 0) {
        return(invisible(NULL))
    }
    stop("The ", numStates, "-state chain(s) ",
         paste(stale, collapse = ", "), " on disk still contain burn-in ",
         "draws in PD_subj, so their BIC, MAP, and CCI estimates would be ",
         "wrong. Re-run this cell with refit = TRUE to fit them again.",
         call. = FALSE)
}

#' Fail loudly when chains loaded from disk have not cleared the
#' convergence gate. Only reachable via refit = FALSE, since FitMhmm()
#' refuses to save chains that fail it.
#' Internal.
.StopIfNotConverged <- function(diagnostics, numStates) {
    if (HasConverged(diagnostics)) {
        return(invisible(NULL))
    }
    gated <- .GatedDiagnostics(diagnostics)
    failed <- gated[gated > PSRF_THRESHOLD]
    stop("The ", numStates, "-state chains on disk have not converged ",
         "(PSRF and mPSRF <= ", PSRF_THRESHOLD, "):\n  ",
         paste(names(failed), round(failed, 4), sep = " = ", collapse = "\n  "),
         "\nRe-run this cell with refit = TRUE to fit them again.",
         call. = FALSE)
}

#' Fill in defaults for a cell config and validate required fields.
#' Internal.
.ResolveCellConfig <- function(cellConfig) {
    required <- c("goodId", "groupValue", "urgeCol", "gammaMatrix",
                  "urgeEmissPrior", "valueEmissPrior",
                  "sampleName", "modelName", "outputDir")
    missingRequired <- setdiff(required, names(cellConfig))
    if (length(missingRequired) > 0) {
        stop("RunHmmCellAnalysis cellConfig is missing required fields: ",
             paste(missingRequired, collapse = ", "), call. = FALSE)
    }
    defaults <- list(excludeSubs            = numeric(0),
                     numIter                = DEFAULT_NUM_ITER,
                     numBurn                = DEFAULT_NUM_BURN,
                     numStates              = DEFAULT_NUM_STATES,
                     numVars                = DEFAULT_NUM_VARS,
                     includeHeroinInModels  = cellConfig$groupValue == OUD_GROUP,
                     fitDrugUseAndCueModels = cellConfig$groupValue == OUD_GROUP,
                     refit                  = TRUE)
    for (nm in names(defaults)) {
        if (is.null(cellConfig[[nm]])) {
            cellConfig[[nm]] <- defaults[[nm]]
        }
    }
    cellConfig
}

#' Re-load the four-chain bundle for a cell from disk.
#' Internal.
.LoadHmmChains <- function(outputDir, modelName, sampleName, numStates) {
    lapply(HmmChainPaths(outputDir, modelName, sampleName, numStates),
           readRDS)
}


#' Fail loudly when refit = FALSE is asked to load chains that don't
#' exist on disk. Without this, .LoadHmmChains() would error with a
#' generic readRDS "cannot open file" message; this surface the actual
#' missing-file paths in one message.
#' Internal.
.StopIfChainsMissing <- function(outputDir, modelName, sampleName,
                                 numStates) {
    expected <- HmmChainPaths(outputDir, modelName, sampleName, numStates)
    missingFiles <- expected[!file.exists(expected)]
    if (length(missingFiles) > 0) {
        stop("RunHmmCellAnalysis was called with refit = FALSE but the ",
             numStates, "-state chain files do not exist:\n  ",
             paste(missingFiles, collapse = "\n  "),
             "\nRun once with refit = TRUE first, or correct ",
             "outputDir / modelName / sampleName.",
             call. = FALSE)
    }
}