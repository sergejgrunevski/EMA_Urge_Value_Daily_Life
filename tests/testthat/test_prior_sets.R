################################################################################
##                                                                            ##
##                          TESTS: PRIOR-SET NAMING                           ##
##                                                                            ##
##  PriorObjectSuffix(), PriorFileSuffix(), PriorResultsFile(), and           ##
##  BindResultObjects() from run_hmm_cell.R, which keep the weak-prior        ##
##  sensitivity run from overwriting the primary (strong-prior) analysis.     ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 50

STRONG_PRIOR <- "strong"
WEAK_PRIOR   <- "weak"

RESULTS_EXTENSION <- ".RDATA"
MIN_STEM_LENGTH <- 3L
MAX_STEM_LENGTH <- 20L
STEM_CHARACTERS <- c(letters, "_")

# Names that resemble a prior set but are not one.
UNKNOWN_PRIOR_SETS <- c("Weak", "STRONG", "medium", "", "weak ")

MAX_RESULT_OBJECTS <- 5L


#' A random results file name in the pipeline's style.
RandomResultsFile <- function() {
  stemLength <- sample(MIN_STEM_LENGTH:MAX_STEM_LENGTH, 1)
  paste0(paste(sample(STEM_CHARACTERS, stemLength, replace = TRUE),
               collapse = ""),
         RESULTS_EXTENSION)
}


test_that("the strong prior keeps the primary analysis's object and file names", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    resultsFile <- RandomResultsFile()

    expect_identical(PriorResultsFile(resultsFile, STRONG_PRIOR), resultsFile,
                     info = resultsFile)
  }
  expect_identical(PriorObjectSuffix(STRONG_PRIOR), "")
  expect_identical(PriorFileSuffix(STRONG_PRIOR), "")
})

test_that("the weak prior never reuses a primary-analysis name", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    resultsFile <- RandomResultsFile()

    weakFile <- PriorResultsFile(resultsFile, WEAK_PRIOR)

    expect_false(identical(weakFile, resultsFile), info = resultsFile)
    expect_true(endsWith(weakFile, RESULTS_EXTENSION), info = weakFile)
  }
  expect_true(nzchar(PriorObjectSuffix(WEAK_PRIOR)))
  expect_true(nzchar(PriorFileSuffix(WEAK_PRIOR)))
})

test_that("an unknown prior set is rejected rather than treated as the primary analysis", {
  for (priorSetName in UNKNOWN_PRIOR_SETS) {
    expect_error(PriorObjectSuffix(priorSetName), "Unknown prior set",
                 info = sprintf("'%s'", priorSetName))
    expect_error(PriorFileSuffix(priorSetName), "Unknown prior set",
                 info = sprintf("'%s'", priorSetName))
    expect_error(PriorResultsFile(RandomResultsFile(), priorSetName),
                 "Unknown prior set", info = sprintf("'%s'", priorSetName))
  }
})

test_that("results are bound under their names plus the suffix, in the given environment", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numObjects <- sample(MAX_RESULT_OBJECTS, 1)
    objects <- stats::setNames(lapply(seq_len(numObjects), function(i) {
      stats::rnorm(i)
    }), paste0("result", seq_len(numObjects)))
    suffix <- sample(c("", PriorObjectSuffix(WEAK_PRIOR)), 1)
    targetEnvironment <- new.env()

    boundNames <- BindResultObjects(objects, suffix,
                                    envir = targetEnvironment)

    expect_identical(boundNames, paste0(names(objects), suffix))
    expect_identical(mget(boundNames, envir = targetEnvironment),
                     stats::setNames(objects, boundNames))
  }
})
