################################################################################
##                                                                            ##
##                     TESTS: SPEARMAN CONFIDENCE INTERVAL                    ##
##                                                                            ##
##  SpearmanCi() and FormatCiBound() from urge_correlations.R, behind the     ##
##  intervals printed on the person-level urge correlation heat maps.         ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 100

MAX_ABS_RHO <- 0.95
MAX_PAIRS <- 200L
CONFIDENCE_LEVELS <- c(0.80, 0.90, 0.95, 0.99)

# Bounds this large or larger print legibly in fixed notation. 0.005 itself
# is avoided: in floating point it can fall either side of the rounding
# boundary.
MIN_LEGIBLE_BOUND <- 0.006
MAX_BOUND <- 1

# Exponent range of the bounds tried for the never-prints-zero property.
MIN_BOUND_EXPONENT <- -8
MAX_BOUND_EXPONENT <- 0


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' A random correlation, pair count above the Fisher-z minimum, and
#' confidence level.
RandomCorrelation <- function() {
  list(rho = stats::runif(1, -MAX_ABS_RHO, MAX_ABS_RHO),
       nPairs = sample((FISHER_Z_PAIR_OFFSET + 1L):MAX_PAIRS, 1),
       ciLevel = sample(CONFIDENCE_LEVELS, 1))
}

#' A random sign, +1 or -1.
RandomSign <- function() {
  sample(c(-1, 1), 1)
}


################################################################################
##                                                                            ##
##                               SpearmanCi()                                 ##
##                                                                            ##
################################################################################

test_that("on the Fisher-z scale the interval is centered on the correlation", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    correlation <- RandomCorrelation()

    zBounds <- atanh(SpearmanCi(correlation$rho, correlation$nPairs,
                                correlation$ciLevel))

    expect_equal(mean(zBounds), atanh(correlation$rho),
                 info = paste("trial", trial))
  }
})

test_that("on the Fisher-z scale the half-width uses the Bonett-Wright standard error", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    correlation <- RandomCorrelation()
    bonettWrightSe <- sqrt((1 + correlation$rho^2 / 2) /
                             (correlation$nPairs - 3))
    criticalValue <- stats::qnorm((1 + correlation$ciLevel) / 2)

    zBounds <- atanh(SpearmanCi(correlation$rho, correlation$nPairs,
                                correlation$ciLevel))

    expect_equal(diff(zBounds) / 2, criticalValue * bonettWrightSe,
                 info = paste("trial", trial))
  }
})

test_that("an interval from three or fewer pairs is rejected", {
  for (nPairs in 0:FISHER_Z_PAIR_OFFSET) {
    expect_error(SpearmanCi(0.3, nPairs, 0.95), "Fisher-z interval needs",
                 info = paste(nPairs, "pairs"))
  }
})


################################################################################
##                                                                            ##
##                              FormatCiBound()                               ##
##                                                                            ##
################################################################################

test_that("a nonzero bound is never printed as zero", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    bound <- RandomSign() *
      10^stats::runif(1, MIN_BOUND_EXPONENT, MAX_BOUND_EXPONENT)

    expect_false(as.numeric(FormatCiBound(bound)) == 0,
                 info = paste("bound", bound))
  }
})

test_that("a bound legible at two decimals is printed in fixed notation", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    bound <- RandomSign() * stats::runif(1, MIN_LEGIBLE_BOUND, MAX_BOUND)

    expect_identical(FormatCiBound(bound),
                     formatC(bound, format = "f", digits = CI_TEXT_DIGITS),
                     info = paste("bound", bound))
  }
})

test_that("a bound of exactly zero is printed as zero", {
  expect_identical(FormatCiBound(0), "0.00")
})
