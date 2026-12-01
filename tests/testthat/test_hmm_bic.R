################################################################################
##                                                                            ##
##                        TESTS: HMM BIC COMPARISON                           ##
##                                                                            ##
##  HmmBicDiff() from hmm_code_resources.R, behind the one- vs two-state      ##
##  model comparison. The fake chains carry only what the BIC reads: the      ##
##  model dimensions in `input` and each participant's log-likelihood draws   ##
##  in PD_subj.                                                               ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 50

NUM_DEPENDENT_VARIABLES <- 2L

# Free parameters with two dependent variables: a mean and an SD per state
# and variable, plus a transition intercept for each of the m * (m - 1)
# off-diagonal transitions.
ONE_STATE_PARAMETERS <- 4
TWO_STATE_PARAMETERS <- 10

MIN_PARTICIPANTS <- 2L
MAX_PARTICIPANTS <- 10L
MAX_CHAINS <- 4L
MIN_OBSERVATIONS <- 10L
MAX_OBSERVATIONS <- 60L

# Draws on each side of the median. With the median itself the count is odd,
# so the median is one of the draws.
NUM_DRAWS_HALF <- 20L
LOG_LIKELIHOOD_MEAN <- -100
LOG_LIKELIHOOD_SD <- 20

# Draws above the median are spread this many times wider than those below,
# so a mean would differ from the median.
UPPER_TAIL_STRETCH <- 5


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' Log-likelihood draws whose median is exactly `targetMedian` and whose
#' mean is not.
DrawsWithMedian <- function(targetMedian) {
  c(targetMedian - stats::rexp(NUM_DRAWS_HALF),
    targetMedian,
    targetMedian + UPPER_TAIL_STRETCH * stats::rexp(NUM_DRAWS_HALF))
}

#' A fake fitted chain holding one log-likelihood draw matrix per
#' participant.
#'
#' Args:
#'   numStates (int): 1 or 2.
#'   participantDraws (list of num): one vector of draws per participant.
#'   numObservations (num): observations per participant.
#'
#' Returns:
#'   list: `input` and `PD_subj`, as in an mHMM object.
MakeBicChain <- function(numStates, participantDraws, numObservations) {
  list(input = list(m = numStates, n_dep = NUM_DEPENDENT_VARIABLES,
                    n_subj = length(participantDraws),
                    n_vary = numObservations),
       PD_subj = lapply(participantDraws, function(draws) {
         list(log_likl = matrix(draws, ncol = 1,
                                dimnames = list(NULL, "LL")))
       }))
}

#' Random log-likelihood medians, one row per chain and column per
#' participant.
RandomMedians <- function(numChains, numParticipants) {
  matrix(stats::rnorm(numChains * numParticipants, LOG_LIKELIHOOD_MEAN,
                      LOG_LIKELIHOOD_SD),
         nrow = numChains, ncol = numParticipants)
}

#' Fake chains of one model, chain `c`'s participant `s` having median
#' log-likelihood medians[c, s].
MakeBicChains <- function(numStates, medians, numObservations) {
  lapply(seq_len(nrow(medians)), function(chainIndex) {
    MakeBicChain(numStates, lapply(medians[chainIndex, ], DrawsWithMedian),
                 numObservations)
  })
}

#' HmmBicDiff() without its printed summaries.
QuietHmmBicDiff <- function(oneStateChains, twoStateChains) {
  bicDifference <- NULL
  utils::capture.output(
    bicDifference <- HmmBicDiff(oneStateChains, twoStateChains))
  bicDifference
}


################################################################################
##                                                                            ##
##                                  TESTS                                     ##
##                                                                            ##
################################################################################

test_that("with equal fits, the BIC difference is the extra parameters' penalty", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numParticipants <- sample(MIN_PARTICIPANTS:MAX_PARTICIPANTS, 1)
    numObservations <- sample(MIN_OBSERVATIONS:MAX_OBSERVATIONS,
                              numParticipants, replace = TRUE)
    medians <- RandomMedians(sample(MAX_CHAINS, 1), numParticipants)

    bicDifference <- QuietHmmBicDiff(
      MakeBicChains(1, medians, numObservations),
      MakeBicChains(2, medians, numObservations))

    expect_equal(bicDifference,
                 (TWO_STATE_PARAMETERS - ONE_STATE_PARAMETERS) *
                   mean(log(numObservations)),
                 info = paste("trial", trial))
  }
})

test_that("each participant's fit is their median log-likelihood, averaged over chains", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numParticipants <- sample(MIN_PARTICIPANTS:MAX_PARTICIPANTS, 1)
    # One observation each makes the log(n) penalty zero, leaving only the
    # fit term, -2 * log-likelihood.
    numObservations <- rep(1, numParticipants)
    oneStateMedians <- RandomMedians(sample(MAX_CHAINS, 1), numParticipants)
    twoStateMedians <- RandomMedians(sample(MAX_CHAINS, 1), numParticipants)

    bicDifference <- QuietHmmBicDiff(
      MakeBicChains(1, oneStateMedians, numObservations),
      MakeBicChains(2, twoStateMedians, numObservations))

    expected <- mean(-2 * colMeans(twoStateMedians) +
                       2 * colMeans(oneStateMedians))
    expect_equal(bicDifference, expected, info = paste("trial", trial))
  }
})
