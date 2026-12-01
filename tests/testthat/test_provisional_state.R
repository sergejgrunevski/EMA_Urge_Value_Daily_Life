################################################################################
##                                                                            ##
##                       TESTS: PROVISIONAL DAY STATES                        ##
##                                                                            ##
##  ProvisionalState() from hmm_priors.R, which labels each participant-day   ##
##  for the empirical HMM priors: elevated when centered urge and centered    ##
##  value are both above the participant's mean, baseline when either is at   ##
##  or below it, and NA only when the values present cannot decide.           ##
##                                                                            ##
################################################################################


TEST_SEED <- 20261130

# Days generated per combination of urge and value signs.
DAYS_PER_COMBINATION <- 20L
MAX_MAGNITUDE <- 50

SIGN_CLASSES <- c("negative", "zero", "positive", "missing")
AT_OR_BELOW_MEAN <- c("negative", "zero")


#' Random values of one sign class.
ValuesOfClass <- function(signClass, numValues) {
  magnitudes <- stats::runif(numValues, 0, MAX_MAGNITUDE)
  switch(signClass,
    negative = -magnitudes - .Machine$double.eps,
    zero     = rep(0, numValues),
    positive = magnitudes + .Machine$double.eps,
    missing  = rep(NA_real_, numValues))
}

#' The label a pair of sign classes implies.
ExpectedState <- function(urgeClass, valueClass) {
  if (urgeClass == "positive" && valueClass == "positive") {
    return(STATE_ELEVATED)
  }
  if (urgeClass %in% AT_OR_BELOW_MEAN || valueClass %in% AT_OR_BELOW_MEAN) {
    return(STATE_BASELINE)
  }
  NA_character_
}


test_that("every day gets the label its urge and value signs imply", {
  withr::local_seed(TEST_SEED)
  combinations <- expand.grid(urgeClass = SIGN_CLASSES,
                              valueClass = SIGN_CLASSES,
                              stringsAsFactors = FALSE)
  for (row in seq_len(nrow(combinations))) {
    urgeClass <- combinations$urgeClass[row]
    valueClass <- combinations$valueClass[row]

    states <- ProvisionalState(
      ValuesOfClass(urgeClass, DAYS_PER_COMBINATION),
      ValuesOfClass(valueClass, DAYS_PER_COMBINATION))

    expect_identical(states,
                     rep(ExpectedState(urgeClass, valueClass),
                         DAYS_PER_COMBINATION),
                     info = paste("urge", urgeClass, "value", valueClass))
  }
})
