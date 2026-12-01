################################################################################
##                                                                            ##
##                  TESTS: CRAVING-STATE IDENTIFICATION                       ##
##                                                                            ##
##  IdentifyCravingState(), HmmStateLabels(), and LabelStateProbs() from      ##
##  hmm_code_resources.R. mHMM numbers its states arbitrarily, so the central ##
##  property is that renumbering the two states renumbers the answer.         ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 100

TWO_STATES <- c(1L, 2L)
MAX_EMISSION_VARIABLES <- 3

# Spread of the generated emission means, and the range of the gap that
# separates a dominating state from the other on each variable.
EMISSION_MEAN_SD <- 10
MIN_EMISSION_GAP <- 0.01
MAX_EMISSION_GAP <- 5

# Share of mixed cases in which one variable is tied rather than reversed.
TIED_GAP_SHARE <- 0.25

# Range of the generated self-transition probabilities.
MIN_STAY_PROB <- 0.05
MAX_STAY_PROB <- 0.95

# The real summaries carry HDI columns; their values play no part in either
# criterion, so any width will do.
FAKE_HDI_HALF_WIDTH <- 0.5

MIN_STATE_PROB_ROWS <- 5
MAX_STATE_PROB_ROWS <- 40
PARTICIPANT_ID_RANGE <- 100:999


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' Emission summary in the shape HmmEmissMeansHdis() returns.
#'
#' Args:
#'   firstMeans (numeric): state-1 posterior mean of each emission variable.
#'   secondMeans (numeric): state-2 posterior means, same length.
#'
#' Returns:
#'   tibble: dep, mu, mean, hdiLow, hdiHigh; one row per variable and state.
MakeEmissSummary <- function(firstMeans, secondMeans) {
  numVars <- length(firstMeans)
  stateMeans <- as.vector(rbind(firstMeans, secondMeans))
  tibble::tibble(dep     = rep(paste0("dep", seq_len(numVars)), each = 2),
                 mu      = rep(c("mu_1", "mu_2"), times = numVars),
                 mean    = stateMeans,
                 hdiLow  = stateMeans - FAKE_HDI_HALF_WIDTH,
                 hdiHigh = stateMeans + FAKE_HDI_HALF_WIDTH)
}

#' Transition summary in the shape HmmTransMeansHdis() returns.
#'
#' Args:
#'   firstStay (num): probability that state 1 transitions to itself.
#'   secondStay (num): probability that state 2 transitions to itself.
#'
#' Returns:
#'   tibble: state, mean, hdiLow, hdiHigh; one row per transition.
MakeTransSummary <- function(firstStay, secondStay) {
  transitionMeans <- c(firstStay, 1 - firstStay, 1 - secondStay, secondStay)
  tibble::tibble(state   = c("S1toS1", "S1toS2", "S2toS1", "S2toS2"),
                 mean    = transitionMeans,
                 hdiLow  = transitionMeans - FAKE_HDI_HALF_WIDTH,
                 hdiHigh = transitionMeans + FAKE_HDI_HALF_WIDTH)
}

#' Renumber the states of a summary: state 1 becomes state 2 and vice versa.
#'
#' Args:
#'   summary (tibble): an emission or transition summary.
#'   codeColumn (str): the column holding state codes ("mu" or "state").
#'
#' Returns:
#'   tibble: the same summary under the opposite numbering.
SwapStateNumbers <- function(summary, codeColumn) {
  summary[[codeColumn]] <- chartr("12", "21", summary[[codeColumn]])
  summary
}

#' Place a craving-state and a baseline-state value under a given numbering.
#'
#' Args:
#'   cravingValue: the craving state's value.
#'   baselineValue: the baseline state's value.
#'   cravingState (int): the number the craving state carries.
#'
#' Returns:
#'   list: `first` and `second`, the values of states 1 and 2.
ByStateNumber <- function(cravingValue, baselineValue, cravingState) {
  if (cravingState == 1L) {
    return(list(first = cravingValue, second = baselineValue))
  }
  list(first = baselineValue, second = cravingValue)
}

#' Random emission means, one per variable.
RandomMeans <- function(numVars) {
  stats::rnorm(numVars, sd = EMISSION_MEAN_SD)
}

#' Strictly positive gaps, one per variable.
PositiveGaps <- function(numVars) {
  stats::runif(numVars, MIN_EMISSION_GAP, MAX_EMISSION_GAP)
}

#' Gaps (state 1 minus state 2) under which neither state is higher on every
#' variable: at least one is positive and at least one is zero or negative.
#'
#' Args:
#'   numVars (int): number of emission variables, at least 2.
#'
#' Returns:
#'   numeric: one gap per variable, in random order.
MixedGaps <- function(numVars) {
  gaps <- stats::runif(numVars, -MAX_EMISSION_GAP, MAX_EMISSION_GAP)
  gaps[1] <- abs(gaps[1]) + MIN_EMISSION_GAP
  # A tie on a variable also stops a state from being higher on every one.
  gaps[2] <- if (stats::runif(1) < TIED_GAP_SHARE) 0 else -abs(gaps[2])
  sample(gaps)
}

#' Two different self-transition probabilities.
RandomStays <- function() {
  stats::runif(2, MIN_STAY_PROB, MAX_STAY_PROB)
}

#' Decoded state probabilities in the shape BindChainStateProbs() returns.
#'
#' Args:
#'   numRows (int): number of decoded occasions.
#'
#' Returns:
#'   tibble: participant, state, pr_state_1, pr_state_2, occasion, chain.
MakeStateProbs <- function(numRows) {
  firstProb <- stats::runif(numRows)
  tibble::tibble(participant = as.numeric(sample(PARTICIPANT_ID_RANGE,
                                                 numRows, replace = TRUE)),
                 state       = ifelse(firstProb >= 1 - firstProb, 1, 2),
                 pr_state_1  = firstProb,
                 pr_state_2  = 1 - firstProb,
                 occasion    = seq_len(numRows),
                 chain       = 1L)
}

#' Renumber the states of a decoded state-probability table.
SwapStateProbNumbers <- function(stateProbs) {
  probColumns <- match(c("pr_state_1", "pr_state_2"), names(stateProbs))
  names(stateProbs)[probColumns] <- c("pr_state_2", "pr_state_1")
  stateProbs$state <- 3 - stateProbs$state
  stateProbs
}

#' Decoded state probabilities with a random number of rows.
RandomStateProbs <- function() {
  MakeStateProbs(sample(MIN_STATE_PROB_ROWS:MAX_STATE_PROB_ROWS, 1))
}


################################################################################
##                                                                            ##
##                          IdentifyCravingState()                            ##
##                                                                            ##
################################################################################

test_that("the state higher on every emission variable is the craving state, even when it is the more persistent one", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numVars <- sample(MAX_EMISSION_VARIABLES, 1)
    baselineMeans <- RandomMeans(numVars)
    cravingMeans <- baselineMeans + PositiveGaps(numVars)
    stays <- sort(RandomStays())
    cravingState <- sample(TWO_STATES, 1)

    means <- ByStateNumber(cravingMeans, baselineMeans, cravingState)
    # Persistence alone would pick the other state.
    selfTransitions <- ByStateNumber(stays[2], stays[1], cravingState)

    identified <- IdentifyCravingState(
      MakeEmissSummary(means$first, means$second),
      MakeTransSummary(selfTransitions$first, selfTransitions$second))

    expect_equal(identified, cravingState, info = paste("trial", trial))
  }
})

test_that("when no state is higher on every emission variable, the less persistent state is the craving state", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numVars <- sample(2:MAX_EMISSION_VARIABLES, 1)
    firstMeans <- RandomMeans(numVars)
    secondMeans <- firstMeans - MixedGaps(numVars)
    stays <- RandomStays()

    identified <- suppressMessages(IdentifyCravingState(
      MakeEmissSummary(firstMeans, secondMeans),
      MakeTransSummary(stays[1], stays[2])))

    expect_equal(identified, which.min(stays), info = paste("trial", trial))
  }
})

test_that("renumbering the states renumbers the craving state", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numVars <- sample(MAX_EMISSION_VARIABLES, 1)
    emissSummary <- MakeEmissSummary(RandomMeans(numVars),
                                     RandomMeans(numVars))
    stays <- RandomStays()
    transSummary <- MakeTransSummary(stays[1], stays[2])

    identified <- suppressMessages(
      IdentifyCravingState(emissSummary, transSummary))
    identifiedRenumbered <- suppressMessages(IdentifyCravingState(
      SwapStateNumbers(emissSummary, "mu"),
      SwapStateNumbers(transSummary, "state")))

    expect_equal(identifiedRenumbered, 3L - identified,
                 info = paste("trial", trial))
  }
})

test_that("an error is raised when neither criterion separates the states", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numVars <- sample(2:MAX_EMISSION_VARIABLES, 1)
    firstMeans <- RandomMeans(numVars)
    secondMeans <- firstMeans - MixedGaps(numVars)
    stay <- stats::runif(1, MIN_STAY_PROB, MAX_STAY_PROB)

    expect_error(
      IdentifyCravingState(MakeEmissSummary(firstMeans, secondMeans),
                           MakeTransSummary(stay, stay)),
      "Neither criterion", info = paste("trial", trial))
  }
})

test_that("an emission summary from a model with more than two states is rejected", {
  threeStateSummary <- tibble::tibble(
    dep  = rep(c("dep1", "dep2"), each = 3),
    mu   = rep(c("mu_1", "mu_2", "mu_3"), times = 2),
    mean = c(1, 2, 3, 4, 5, 6))

  expect_error(
    IdentifyCravingState(threeStateSummary, MakeTransSummary(0.8, 0.6)),
    "two-state model")
})


################################################################################
##                                                                            ##
##                             HmmStateLabels()                               ##
##                                                                            ##
################################################################################

test_that("each display label is attached to its state's code, baseline first", {
  for (cravingState in TWO_STATES) {
    baselineCode <- paste0("S", 3L - cravingState)
    cravingCode  <- paste0("S", cravingState)
    expected <- stats::setNames(c("Baseline", "Drug Craving"),
                                c(baselineCode, cravingCode))

    expect_identical(HmmStateLabels(cravingState, "Drug Craving", "Baseline"),
                     expected, info = paste("craving state", cravingState))
  }
})


################################################################################
##                                                                            ##
##                             LabelStateProbs()                              ##
##                                                                            ##
################################################################################

test_that("pCraving and pBaseline hold the craving and baseline states' probabilities", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    stateProbs <- RandomStateProbs()
    cravingState <- sample(TWO_STATES, 1)

    labeled <- LabelStateProbs(stateProbs, cravingState)

    expect_identical(labeled$pCraving,
                     stateProbs[[paste0("pr_state_", cravingState)]],
                     info = paste("trial", trial))
    expect_identical(labeled$pBaseline,
                     stateProbs[[paste0("pr_state_", 3L - cravingState)]],
                     info = paste("trial", trial))
  }
})

test_that("decoded states are named, with baseline as the reference level", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    stateProbs <- RandomStateProbs()
    cravingState <- sample(TWO_STATES, 1)
    expected <- factor(
      ifelse(stateProbs$state == cravingState,
             STATE_NAME_CRAVING, STATE_NAME_BASELINE),
      levels = c(STATE_NAME_BASELINE, STATE_NAME_CRAVING))

    labeled <- LabelStateProbs(stateProbs, cravingState)

    expect_identical(labeled$state, expected, info = paste("trial", trial))
  }
})

test_that("renumbering the states leaves the labeled table unchanged", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    stateProbs <- RandomStateProbs()
    cravingState <- sample(TWO_STATES, 1)

    labeled <- LabelStateProbs(stateProbs, cravingState)
    labeledRenumbered <- LabelStateProbs(SwapStateProbNumbers(stateProbs),
                                          3L - cravingState)

    # The renamed columns keep their positions, so compare by name.
    expect_identical(labeledRenumbered[names(labeled)], labeled,
                     info = paste("trial", trial))
  }
})
