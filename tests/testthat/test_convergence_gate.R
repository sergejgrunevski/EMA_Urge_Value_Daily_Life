################################################################################
##                                                                            ##
##                        TESTS: CONVERGENCE GATE                             ##
##                                                                            ##
##  HasConverged() from hmm_code_resources.R, on diagnostics in the shape     ##
##  ModelDiagnostics() returns: a named PSRF point estimate per group-level   ##
##  parameter, and a multivariate PSRF per block (NA where it is undefined,   ##
##  as for every block of a one-state model).                                 ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 100

MIN_PARAMETERS <- 2L
MAX_PARAMETERS <- 8L
MAX_BLOCKS <- 3L

# Lowest generated PSRF. Values near 1 are what converged chains produce.
MIN_PSRF <- 1

# How far above the threshold a failing diagnostic is placed.
MIN_EXCESS <- 1e-6
MAX_EXCESS <- 1


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' Diagnostics with every value at or below PSRF_THRESHOLD, one PSRF and one
#' multivariate PSRF sitting exactly on it.
#'
#' Returns:
#'   list: psrf (named num), mpsrf (named num, all defined).
MakePassingDiagnostics <- function() {
  numParameters <- sample(MIN_PARAMETERS:MAX_PARAMETERS, 1)
  numBlocks <- sample(MAX_BLOCKS, 1)
  psrf <- stats::runif(numParameters, MIN_PSRF, PSRF_THRESHOLD)
  mpsrf <- stats::runif(numBlocks, MIN_PSRF, PSRF_THRESHOLD)
  psrf[sample.int(numParameters, 1)] <- PSRF_THRESHOLD
  mpsrf[sample.int(numBlocks, 1)] <- PSRF_THRESHOLD
  list(psrf  = stats::setNames(psrf, paste0("param", seq_len(numParameters))),
       mpsrf = stats::setNames(mpsrf, paste0("dep", seq_len(numBlocks))))
}

#' A value strictly above PSRF_THRESHOLD.
ExceedingPsrf <- function() {
  PSRF_THRESHOLD + stats::runif(1, MIN_EXCESS, MAX_EXCESS)
}


################################################################################
##                                                                            ##
##                                  TESTS                                     ##
##                                                                            ##
################################################################################

test_that("a model passes when every PSRF and multivariate PSRF is at or below the threshold", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    expect_true(HasConverged(MakePassingDiagnostics()),
                info = paste("trial", trial))
  }
})

test_that("a model fails when any single PSRF exceeds the threshold", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    diagnostics <- MakePassingDiagnostics()
    diagnostics$psrf[sample.int(length(diagnostics$psrf), 1)] <-
      ExceedingPsrf()

    expect_false(HasConverged(diagnostics), info = paste("trial", trial))
  }
})

test_that("a model fails when any single multivariate PSRF exceeds the threshold", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    diagnostics <- MakePassingDiagnostics()
    diagnostics$mpsrf[sample.int(length(diagnostics$mpsrf), 1)] <-
      ExceedingPsrf()

    expect_false(HasConverged(diagnostics), info = paste("trial", trial))
  }
})

test_that("undefined multivariate PSRFs do not block convergence, even when none is defined", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    diagnostics <- MakePassingDiagnostics()
    numBlocks <- length(diagnostics$mpsrf)
    numUndefined <- sample(numBlocks, 1)
    diagnostics$mpsrf[sample.int(numBlocks, numUndefined)] <- NA_real_

    expect_true(HasConverged(diagnostics), info = paste("trial", trial))
  }
})
