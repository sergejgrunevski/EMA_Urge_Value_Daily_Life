################################################################################
##                                                                            ##
##                          HMM PRIOR DETERMINATION                           ##
##                                                                            ##
##  Empirical hyper-prior starting values for the multilevel HMMs, derived    ##
##  per (good x group) cell by hmms_prior_determination.R. Builds on          ##
##  BuildCellHmmInput() from run_hmm_cell.R.                                  ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                                 CONSTANTS                                  ##
##                                                                            ##
################################################################################

# Provisional day labels.
STATE_ELEVATED <- "elevated"
STATE_BASELINE <- "baseline"

# State ordering used throughout the summary tables. It matches the HMM
# configs (state 1 baseline, state 2 elevated), so values can be read off the
# tables into `gammaMatrix` and the emission priors in order.
HMM_STATE_ORDER <- c(STATE_BASELINE, STATE_ELEVATED)

# Observed variables, in the order the HMM expects them: BuildCellHmmInput()
# puts participant-centered urge in momentUrge and participant-centered value in
# momentValue, which is the order of the `emissMatrix` list passed to
# FitMhmm().
EMISSION_VARIABLES <- c("centUrge", "centValue")


################################################################################
##                                                                            ##
##                         DATA-PREPARATION FUNCTIONS                         ##
##                                                                            ##
################################################################################

#' Cell identifier used to key the summary tables, e.g. "heroin_OUD".
#'
#' Args:
#'   cellSpec (list): one element of CELL_SPECS.
#'
#' Returns:
#'   str: the label.
CellLabel <- function(cellSpec) {
  paste0(cellSpec$goodId, "_", cellSpec$groupValue)
}

#' Label a participant-day "elevated" when participant-centered urge and
#' participant-centered value are both above that participant's own mean, and
#' "baseline" when at least one of them is at or below it.
#'
#' A component that is known to be at or below the mean settles the label on
#' its own, so the second condition uses `|` rather than `&`; the result is NA
#' only when the components actually present cannot decide the label.
#'
#' Args:
#'   centUrge (numeric): participant-centered urge for the cell's good.
#'   centValue (numeric): participant-centered day-level WTP for the cell's
#'     good.
#'
#' Returns:
#'   character: STATE_ELEVATED, STATE_BASELINE, or NA.
ProvisionalState <- function(centUrge, centValue) {
  dplyr::case_when(
    centUrge > 0 & centValue > 0 ~ STATE_ELEVATED,
    centUrge <= 0 | centValue <= 0 ~ STATE_BASELINE
  )
}

#' Build the day-level series for one cell, labeled with a provisional state
#' and the state that follows it.
#'
#' Reuses BuildCellHmmInput() so the participant set, day aggregation, and
#' participant-centring are identical to what the HMM itself is fitted on.
#' Priors derived from a differently-filtered data set would not describe the
#' fitted series. `occasion` likewise comes from that helper, so consecutive
#' occasions here are consecutive occasions for the HMM.
#'
#' Args:
#'   wtpData (tibble): the WTP data set.
#'   cellSpec (list): one element of CELL_SPECS.
#'
#' Returns:
#'   tibble: one row per participant-day, with columns participant, occasion,
#'     centUrge, centValue, state, nextState (both factors over
#'     HMM_STATE_ORDER), and isNextElevated (1 when the next occasion is
#'     elevated, else 0).
BuildCellStateSeries <- function(wtpData, cellSpec) {
  cellInput <- BuildCellHmmInput(wtpData,
                                 goodId      = cellSpec$goodId,
                                 groupValue  = cellSpec$groupValue,
                                 urgeCol     = cellSpec$urgeCol,
                                 excludeSubs = cellSpec$excludeSubs)

  # bind_cols errors on a row-count mismatch, which is the guarantee this
  # positional join depends on.
  dplyr::bind_cols(
    tibble::as_tibble(cellInput$matrix),
    dplyr::select(cellInput$dayLookup, occasion)
  ) %>%
    dplyr::rename(centUrge = momentUrge, centValue = momentValue) %>%
    dplyr::mutate(state = ProvisionalState(centUrge, centValue)) %>%
    dplyr::mutate(.by = participant,
                  nextState = dplyr::lead(state, order_by = occasion)) %>%
    dplyr::mutate(
      dplyr::across(c(state, nextState),
                    ~ factor(.x, levels = HMM_STATE_ORDER)),
      isNextElevated = as.integer(nextState == STATE_ELEVATED)
    )
}

#' Reshape a cell's state series into the long form the emission model needs:
#' one row per participant-day and observed variable.
#'
#' Args:
#'   stateSeries (tibble): output of BuildCellStateSeries().
#'
#' Returns:
#'   tibble: participant, state, variable (factor over EMISSION_VARIABLES),
#'     outcome.
BuildEmissionData <- function(stateSeries) {
  stateSeries %>%
    dplyr::select(participant, state, dplyr::all_of(EMISSION_VARIABLES)) %>%
    tidyr::pivot_longer(dplyr::all_of(EMISSION_VARIABLES),
                        names_to = "variable", values_to = "outcome") %>%
    dplyr::mutate(variable = factor(variable, levels = EMISSION_VARIABLES))
}


################################################################################
##                                                                            ##
##                              PRIOR MODELS                                  ##
##                                                                            ##
################################################################################

#' Fit the emission-prior model: observed outcome by provisional state and
#' observed variable, with a participant random intercept.
#'
#' Args:
#'   emissionData (tibble): output of BuildEmissionData().
#'
#' Returns:
#'   lmerMod.
FitEmissionModel <- function(emissionData) {
  lmerTest::lmer(outcome ~ state * variable + (1 | participant),
                 data = emissionData, REML = FALSE,
                 control = lme4::lmerControl(optimizer = "bobyqa"))
}

#' Marginal mean of each observed variable within each provisional state --
#' the numbers that become `urgeEmissPrior` and `valueEmissPrior`.
#'
#' Args:
#'   emissionModel (lmerMod): output of FitEmissionModel().
#'
#' Returns:
#'   tibble: variable, state, priorMean.
SummarizeEmissionMeans <- function(emissionModel) {
  emissionModel %>%
    emmeans::emmeans(~ state | variable) %>%
    as.data.frame() %>%
    tibble::as_tibble() %>%
    dplyr::select(variable, state, priorMean = emmean)
}

#' Fit the intercept-only transition model for one origin state: the
#' probability that the following occasion is elevated.
#'
#' The filtering happens on the day-level series, which holds one row per
#' participant-day, so each transition enters the model exactly once.
#'
#' Args:
#'   stateSeries (tibble): output of BuildCellStateSeries().
#'   fromState (str): STATE_ELEVATED or STATE_BASELINE.
#'
#' Returns:
#'   glmerMod.
FitTransitionModel <- function(stateSeries, fromState) {
  transitions <- stateSeries %>%
    dplyr::filter(state == fromState, !is.na(isNextElevated))

  if (nrow(transitions) == 0) {
    stop("No observed transitions out of state '", fromState,
         "'; the provisional labeling left this state empty.", call. = FALSE)
  }

  lme4::glmer(isNextElevated ~ 1 + (1 | participant),
              data = transitions,
              family = stats::binomial(link = "logit"),
              control = lme4::glmerControl(optimizer = "bobyqa"))
}

#' Probability that the following occasion is elevated, on the probability
#' scale.
#'
#' Args:
#'   transitionModel (glmerMod): output of FitTransitionModel().
#'
#' Returns:
#'   numeric: a scalar in [0, 1].
ElevatedTransitionProbability <- function(transitionModel) {
  stats::plogis(lme4::fixef(transitionModel)[["(Intercept)"]])
}

#' Spread one origin state's transition probability across both destination
#' states.
#'
#' Args:
#'   probNextElevated (numeric): scalar in [0, 1].
#'   fromState (str): STATE_ELEVATED or STATE_BASELINE.
#'
#' Returns:
#'   tibble: fromState, toState (both factors over HMM_STATE_ORDER), priorProb.
BuildTransitionProbRow <- function(probNextElevated, fromState) {
  tibble::tibble(
    fromState = factor(fromState, levels = HMM_STATE_ORDER),
    toState   = factor(c(STATE_ELEVATED, STATE_BASELINE),
                       levels = HMM_STATE_ORDER),
    priorProb = c(probNextElevated, 1 - probNextElevated)
  )
}


################################################################################
##                                                                            ##
##                       FULL PER-CELL ORCHESTRATION                          ##
##                                                                            ##
################################################################################

#' Derive both sets of HMM priors for one (good x group) cell.
#'
#' Args:
#'   cellSpec (list): one element of CELL_SPECS.
#'   wtpData (tibble): the WTP data set.
#'
#' Returns:
#'   list with: emissionMeans (tibble), transitionProbs (tibble),
#'     emissionModel (lmerMod), transitionModels (named list of glmerMod).
RunPriorCell <- function(cellSpec, wtpData) {
  stateSeries <- BuildCellStateSeries(wtpData, cellSpec)

  emissionModel <- FitEmissionModel(BuildEmissionData(stateSeries))

  transitionModels <- lapply(HMM_STATE_ORDER, FitTransitionModel,
                             stateSeries = stateSeries)
  names(transitionModels) <- HMM_STATE_ORDER

  transitionProbs <- dplyr::bind_rows(
    Map(function(transitionModel, fromState) {
      BuildTransitionProbRow(
        ElevatedTransitionProbability(transitionModel), fromState)
    },
    transitionModels, HMM_STATE_ORDER)
  )

  list(emissionMeans    = SummarizeEmissionMeans(emissionModel),
       transitionProbs  = transitionProbs,
       emissionModel    = emissionModel,
       transitionModels = transitionModels)
}

#' Stack one component of every cell's results into a single tidy table keyed
#' by cell label.
#'
#' Args:
#'   priorResults (list): named list of RunPriorCell() outputs.
#'   component (str): name of the tibble to pull from each element.
#'
#' Returns:
#'   tibble: the stacked component with a leading `cell` column.
StackPriorComponent <- function(priorResults, component) {
  dplyr::bind_rows(lapply(priorResults, `[[`, component), .id = "cell")
}
