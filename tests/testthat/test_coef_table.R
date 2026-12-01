################################################################################
##                                                                            ##
##                       TESTS: COEFFICIENT TABLES                            ##
##                                                                            ##
##  BuildCoefTable() from table_helpers.R, which formats every supplementary  ##
##  coefficient table. The formatted cells are parsed back into numbers and   ##
##  compared with the model they came from, so the tests check what a reader  ##
##  of the table sees rather than how the formatting is done.                 ##
##                                                                            ##
################################################################################


TEST_SEED <- 20261130

# Each trial fits a mixed model and profiles it.
NUM_MODEL_TRIALS <- 5

MIN_PARTICIPANTS <- 12L
MAX_PARTICIPANTS <- 20L
OBSERVATIONS_PER_PARTICIPANT <- 8L
PARTICIPANT_SD <- 1
MAX_SLOPE <- 2

# The predictor is rescaled by 10^k, shrinking or inflating its coefficient
# by the same factor, so estimates land on both sides of
# SCIENTIFIC_NOTATION_THRESHOLD and in both signs.
MIN_SCALE_EXPONENT <- -2
MAX_SCALE_EXPONENT <- 3

# glmer data: enough binary observations for the profile to be well behaved.
GLMER_PARTICIPANTS <- 30L
GLMER_OBSERVATIONS_PER_PARTICIPANT <- 12L

# A value printed to two decimals is off by at most half a unit in the last
# place, in absolute terms for fixed notation and relative to the value for
# scientific notation (whose mantissa is at least 1).
ROUNDING_HALF_UNIT <- 0.005
TOLERANCE_SLACK <- 1 + 1e-6

SIGNIFICANCE_THRESHOLDS <- c(0.05, 0.01, 0.001)

LMER_COLUMNS  <- c("measure", "beta", "ci95", "standardError", "df", "t",
                   "pFormatted")
GLMER_COLUMNS <- c("measure", "oR", "beta", "ci95", "standardError", "t",
                   "pFormatted")

SUPERSCRIPT_VALUES <- stats::setNames(
  0:9, c("\U2070", "\U00B9", "\U00B2", "\U00B3", "\U2074", "\U2075",
         "\U2076", "\U2077", "\U2078", "\U2079"))
SUPERSCRIPT_MINUS <- "\U207B"


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' Repeated-measures data with a participant intercept and one predictor
#' whose scale is set by `scaleExponent`.
#'
#' Returns:
#'   tibble: participant, predictor, response.
MakeMixedData <- function(scaleExponent) {
  numParticipants <- sample(MIN_PARTICIPANTS:MAX_PARTICIPANTS, 1)
  participant <- rep(seq_len(numParticipants),
                     each = OBSERVATIONS_PER_PARTICIPANT)
  intercepts <- stats::rnorm(numParticipants, sd = PARTICIPANT_SD)
  rawPredictor <- stats::rnorm(length(participant))
  tibble::tibble(
    participant = participant,
    predictor = rawPredictor * 10^scaleExponent,
    response = intercepts[participant] +
      stats::runif(1, -MAX_SLOPE, MAX_SLOPE) * rawPredictor +
      stats::rnorm(length(participant)))
}

#' A random-intercept lmer fit on rescaled data.
FitRandomLmer <- function() {
  scaleExponent <- sample(MIN_SCALE_EXPONENT:MAX_SCALE_EXPONENT, 1)
  # lme4 warns when predictors differ greatly in scale; that difference is
  # the point of the rescaling here.
  suppressWarnings(lmerTest::lmer(response ~ predictor + (1 | participant),
                                  data = MakeMixedData(scaleExponent),
                                  REML = FALSE))
}

#' A random-intercept logistic glmer fit, with the project's drug-use
#' optimizer settings so that profiling finds the optimum.
FitRandomGlmer <- function() {
  participant <- rep(seq_len(GLMER_PARTICIPANTS),
                     each = GLMER_OBSERVATIONS_PER_PARTICIPANT)
  intercepts <- stats::rnorm(GLMER_PARTICIPANTS, sd = PARTICIPANT_SD)
  predictor <- stats::rnorm(length(participant))
  logOdds <- intercepts[participant] +
    stats::runif(1, -MAX_SLOPE, MAX_SLOPE) * predictor
  glmerData <- tibble::tibble(
    participant = participant,
    predictor = predictor,
    response = stats::rbinom(length(participant), 1, stats::plogis(logOdds)))
  lme4::glmer(response ~ predictor + (1 | participant), data = glmerData,
              family = stats::binomial(link = "logit"),
              control = DrugUseGlmerControl())
}

#' Row labels for a fitted model's coefficients.
MeasureNames <- function(model) {
  paste0("measure", seq_len(nrow(summary(model)$coefficients)))
}


################################################################################
##                                                                            ##
##                            READING CELLS BACK                              ##
##                                                                            ##
################################################################################

#' Parse a formatted number, in fixed notation or as "m×10ⁿ".
ParseFormattedNumber <- function(text) {
  if (!grepl(TIMES_SIGN, text, fixed = TRUE)) {
    return(as.numeric(text))
  }
  parts <- strsplit(text, paste0(TIMES_SIGN, "10"), fixed = TRUE)[[1]]
  exponentCharacters <- strsplit(parts[2], "")[[1]]
  isNegativeExponent <- exponentCharacters[1] == SUPERSCRIPT_MINUS
  digitCharacters <- exponentCharacters[exponentCharacters !=
                                          SUPERSCRIPT_MINUS]
  exponent <- as.numeric(paste(SUPERSCRIPT_VALUES[digitCharacters],
                               collapse = ""))
  as.numeric(parts[1]) * 10^(if (isNegativeExponent) -exponent else exponent)
}

#' Strip a p-value cell's significance stars.
WithoutStars <- function(text) {
  sub("\\*+$", "", text)
}

#' Number of significance stars a p-value cell carries.
StarCount <- function(text) {
  nchar(text) - nchar(WithoutStars(text))
}

#' Split an "[low,high]" cell into the text of its two bounds.
IntervalBoundTexts <- function(text) {
  strsplit(gsub("^\\[|\\]$", "", text), ",", fixed = TRUE)[[1]]
}

#' Whether a formatted cell reads back as `value` to its printed precision.
ReadsBackAs <- function(text, value) {
  printedValue <- ParseFormattedNumber(text)
  isScientific <- abs(value) < SCIENTIFIC_NOTATION_THRESHOLD
  tolerance <- ROUNDING_HALF_UNIT * (if (isScientific) abs(value) else 1)
  abs(printedValue - value) <= tolerance * TOLERANCE_SLACK
}


################################################################################
##                                                                            ##
##                                  TESTS                                     ##
##                                                                            ##
################################################################################

test_that("estimates, standard errors, and p-values read back as the model's values", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_MODEL_TRIALS)) {
    model <- FitRandomLmer()
    coefficients <- summary(model)$coefficients

    coefTable <- BuildCoefTable(model, MeasureNames(model))

    cells <- c(coefTable$beta, coefTable$standardError,
               WithoutStars(coefTable$pFormatted))
    values <- c(coefficients[, "Estimate"], coefficients[, "Std. Error"],
                coefficients[, "Pr(>|t|)"])
    isReadBack <- mapply(ReadsBackAs, cells, values)
    expect_true(all(isReadBack),
                info = paste("trial", trial, "misread:",
                             toString(cells[!isReadBack])))
  }
})

test_that("each interval reads back as its coefficient's profile interval", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_MODEL_TRIALS)) {
    model <- FitRandomLmer()
    coefficientNames <- rownames(summary(model)$coefficients)
    profileIntervals <- stats::confint(
      model, parm = "beta_", method = "profile", level = CONFIDENCE_LEVEL,
      devmatchtol = PROFILE_DEV_MATCH_TOLERANCE)[coefficientNames, ,
                                                 drop = FALSE]

    coefTable <- BuildCoefTable(model, MeasureNames(model))

    for (row in seq_along(coefficientNames)) {
      isReadBack <- mapply(ReadsBackAs,
                           IntervalBoundTexts(coefTable$ci95[row]),
                           profileIntervals[row, ])
      expect_true(all(isReadBack),
                  info = paste("trial", trial, coefficientNames[row],
                               coefTable$ci95[row]))
    }
  }
})

test_that("each p-value carries one star per significance threshold it falls below", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_MODEL_TRIALS)) {
    model <- FitRandomLmer()
    pValues <- summary(model)$coefficients[, "Pr(>|t|)"]
    expectedStars <- vapply(pValues,
                            function(p) sum(p < SIGNIFICANCE_THRESHOLDS),
                            integer(1), USE.NAMES = FALSE)

    coefTable <- BuildCoefTable(model, MeasureNames(model))

    expect_identical(unname(StarCount(coefTable$pFormatted)), expectedStars,
                     info = paste("trial", trial, "p:", toString(pValues)))
  }
})

test_that("a glmer table's odds ratio is the exponentiated estimate", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_MODEL_TRIALS)) {
    model <- FitRandomGlmer()
    estimates <- summary(model)$coefficients[, "Estimate"]

    coefTable <- BuildCoefTable(model, MeasureNames(model))

    isReadBack <- mapply(ReadsBackAs, coefTable$oR, exp(estimates))
    expect_true(all(isReadBack),
                info = paste("trial", trial, toString(coefTable$oR)))
  }
})

test_that("lmer and glmer tables lay out their columns in the reported order", {
  withr::local_seed(TEST_SEED)
  lmerModel <- FitRandomLmer()
  glmerModel <- FitRandomGlmer()

  expect_identical(
    names(BuildCoefTable(lmerModel, MeasureNames(lmerModel))),
    LMER_COLUMNS)
  expect_identical(
    names(BuildCoefTable(glmerModel, MeasureNames(glmerModel))),
    GLMER_COLUMNS)
})

test_that("a row-label count that does not match the coefficients is rejected", {
  withr::local_seed(TEST_SEED)
  model <- FitRandomLmer()

  expect_error(BuildCoefTable(model, c(MeasureNames(model), "extra")),
               "measureNames provided")
})
