################################################################################
##                                                                            ##
##                     TESTS: VALUE-MODEL SELECTION                           ##
##                                                                            ##
##  ComputeBicEvidence(), SelectBestBic(), BuildQuantityCandidates(), and     ##
##  FormatSpecificityLabel() from value_models.R, which decide which WTP      ##
##  value model is reported for each cell and how it is labeled.             ##
##                                                                            ##
##  The candidate models here are ordinary `lm` fits: BIC() works on them,    ##
##  and their summary carries the "Pr(>|t|)" column the significance screen   ##
##  reads, so no mixed model needs fitting.                                   ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 50

TEST_DOMAIN <- "drug"
MIN_OBSERVATIONS <- 40L
MAX_OBSERVATIONS <- 120L
MAX_EFFECT <- 1

MAX_CANDIDATES <- 4L
CANDIDATE_RHS <- c("1", "personUrgeDrug", "momentUrgeDrug",
                   "personUrgeDrug + momentUrgeDrug",
                   "personUrgeDrug * momentUrgeDrug")

MIN_TABLE_ROWS <- 2L
MAX_TABLE_ROWS <- 6L
BIC_SPREAD <- 100

# Main-effect urge terms of the matched domain, and their interaction, as
# they are named among the fitted coefficients.
MAIN_URGE_TERMS <- c("personUrgeDrug", "momentUrgeDrug")
URGE_INTERACTION_TERM <- "personUrgeDrug:momentUrgeDrug"


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' WTP-like data with person- and moment-level drug urges, a quantity, and a
#' value with random main and interaction effects of the urges.
#'
#' Returns:
#'   tibble: personUrgeDrug, momentUrgeDrug, quant, value.
MakeValueData <- function() {
  numObservations <- sample(MIN_OBSERVATIONS:MAX_OBSERVATIONS, 1)
  effects <- stats::runif(3, -MAX_EFFECT, MAX_EFFECT)
  tibble::tibble(
    personUrgeDrug = stats::rnorm(numObservations),
    momentUrgeDrug = stats::rnorm(numObservations),
    quant = stats::rnorm(numObservations)) %>%
    dplyr::mutate(value = effects[1] * personUrgeDrug +
                    effects[2] * momentUrgeDrug +
                    effects[3] * personUrgeDrug * momentUrgeDrug +
                    stats::rnorm(numObservations))
}

#' Fit `value ~ rhs` by ordinary least squares.
FitValueLm <- function(rhs, valueData) {
  stats::lm(stats::as.formula(paste("value ~", rhs)), data = valueData)
}

#' Several differently specified fits of the same data, named model1, ...
RandomCandidateModels <- function() {
  valueData <- MakeValueData()
  rhsChoices <- sample(CANDIDATE_RHS, sample(MAX_CANDIDATES, 1))
  models <- lapply(rhsChoices, FitValueLm, valueData = valueData)
  stats::setNames(models, paste0("model", seq_along(models)))
}

#' SelectBestBic() without its printed BIC table.
QuietSelectBestBic <- function(models) {
  selection <- NULL
  utils::capture.output(selection <- SelectBestBic(models))
  selection
}

#' Non-intercept p-values of a fit, named by term, in coefficient order.
TermPValues <- function(model) {
  pValues <- summary(model)$coefficients[, "Pr(>|t|)"]
  pValues[names(pValues) != "(Intercept)"]
}

#' A significance level under which exactly the `numSignificant` smallest
#' p-values are significant.
#'
#' Args:
#'   pValues (num): the p-values to split.
#'   numSignificant (int): how many of them should fall below the level.
#'
#' Returns:
#'   num: the level, halfway between the last p-value admitted and the
#'     first one excluded (or 0 or 1 at the ends).
AlphaAdmitting <- function(pValues, numSignificant) {
  bounds <- c(0, sort(pValues), 1)
  mean(bounds[numSignificant + 1:2])
}


################################################################################
##                                                                            ##
##                    ComputeBicEvidence() and SelectBestBic()                ##
##                                                                            ##
################################################################################

test_that("the evidence is the best BIC minus the runner-up's, whatever the table order", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    bics <- stats::runif(sample(MIN_TABLE_ROWS:MAX_TABLE_ROWS, 1), 0,
                         BIC_SPREAD)
    sortedBics <- sort(bics)

    expect_equal(ComputeBicEvidence(data.frame(BIC = bics)),
                 sortedBics[1] - sortedBics[2], info = paste("trial", trial))
  }
})

test_that("a single model has no evidence", {
  expect_identical(ComputeBicEvidence(data.frame(BIC = 123.4)), NA_real_)
})

test_that("the selected model is the candidate with the lowest BIC", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    models <- RandomCandidateModels()
    lowestName <- names(models)[which.min(vapply(models, stats::BIC,
                                                 numeric(1)))]

    selection <- QuietSelectBestBic(models)

    expect_identical(selection$bestName, lowestName,
                     info = paste("trial", trial))
    expect_identical(selection$best, models[[lowestName]],
                     info = paste("trial", trial))
  }
})

test_that("the BIC table lists every model best first, with its distance from the winner", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    models <- RandomCandidateModels()
    modelBics <- vapply(models, stats::BIC, numeric(1))
    sortedBics <- sort(modelBics)

    bicTable <- QuietSelectBestBic(models)$bicTable

    expect_identical(bicTable$model, names(sortedBics),
                     info = paste("trial", trial))
    expect_equal(bicTable$dBic, unname(sortedBics - sortedBics[1]),
                 info = paste("trial", trial))
  }
})

test_that("an empty, unnamed, or partly named model list is rejected", {
  fit <- FitValueLm("personUrgeDrug", MakeValueData())

  expect_error(SelectBestBic(list()), "fully named list")
  expect_error(SelectBestBic(list(fit, fit)), "fully named list")
  expect_error(SelectBestBic(list(first = fit, fit)), "fully named list")
})


################################################################################
##                                                                            ##
##                       BuildQuantityCandidates()                            ##
##                                                                            ##
################################################################################

test_that("the additive quantity candidate is always offered", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    form <- sample(c("simple", "crossed"), 1)
    rhs <- UrgeTerm(TEST_DOMAIN, form)
    model <- FitValueLm(rhs, MakeValueData())
    pValues <- TermPValues(model)
    alpha <- AlphaAdmitting(pValues, sample(0:length(pValues), 1))

    candidates <- BuildQuantityCandidates(rhs, model, alpha)

    expect_identical(candidates$additive, paste(rhs, "+ quant"),
                     info = paste("trial", trial))
  }
})

test_that("with nothing significant, only the additive candidate is offered", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    rhs <- UrgeTerm(TEST_DOMAIN, sample(c("simple", "crossed"), 1))
    model <- FitValueLm(rhs, MakeValueData())
    alpha <- AlphaAdmitting(TermPValues(model), 0)

    candidates <- BuildQuantityCandidates(rhs, model, alpha)

    expect_identical(names(candidates), "additive",
                     info = paste("trial", trial))
  }
})

test_that("a significant urge interaction carries the whole urge structure into the quantity interaction", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    rhs <- UrgeTerm(TEST_DOMAIN, "crossed")
    model <- FitValueLm(rhs, MakeValueData())
    pValues <- TermPValues(model)
    # Any level above the interaction's p-value, whatever the main effects do.
    alpha <- stats::runif(1, pValues[[URGE_INTERACTION_TERM]], 1)

    candidates <- BuildQuantityCandidates(rhs, model, alpha)

    expect_identical(candidates$nonadditive, paste0("(", rhs, ") * quant"),
                     info = paste("trial", trial))
  }
})

test_that("without a significant interaction, quantity crosses exactly the significant main effects", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    rhs <- UrgeTerm(TEST_DOMAIN, "simple")
    model <- FitValueLm(rhs, MakeValueData())
    pValues <- TermPValues(model)
    alpha <- AlphaAdmitting(pValues, sample(seq_along(pValues), 1))
    significantTerms <- names(pValues)[pValues < alpha]

    candidates <- BuildQuantityCandidates(rhs, model, alpha)

    expected <- paste(c(rhs, "quant", paste0(significantTerms, ":quant")),
                      collapse = " + ")
    expect_identical(candidates$nonadditive, expected,
                     info = paste("trial", trial))
  }
})

test_that("a crossed model whose interaction misses alpha crosses quantity with its significant main effects only", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    rhs <- UrgeTerm(TEST_DOMAIN, "crossed")
    model <- FitValueLm(rhs, MakeValueData())
    pValues <- TermPValues(model)
    mainPValues <- pValues[MAIN_URGE_TERMS]
    interactionPValue <- pValues[[URGE_INTERACTION_TERM]]
    # Only a level between a main effect's p-value and the interaction's
    # separates them; skip draws where every main effect is weaker.
    if (min(mainPValues) >= interactionPValue) {
      next
    }
    alpha <- stats::runif(1, min(mainPValues), interactionPValue)
    significantTerms <- names(pValues)[pValues < alpha]

    candidates <- BuildQuantityCandidates(rhs, model, alpha)

    expected <- paste(c(rhs, "quant", paste0(significantTerms, ":quant")),
                      collapse = " + ")
    expect_identical(candidates$nonadditive, expected,
                     info = paste("trial", trial))
  }
})


################################################################################
##                                                                            ##
##                        FormatSpecificityLabel()                            ##
##                                                                            ##
################################################################################

test_that("a matched urge on its own is labeled specific to its domain", {
  expectedLabels <- c(drug   = "Drug-specific",
                      sweet  = "Sweet-specific",
                      savory = "Savory-specific")
  for (domain in names(expectedLabels)) {
    expect_identical(FormatSpecificityLabel(domain, domain),
                     expectedLabels[[domain]], info = domain)
  }
})

test_that("an omnibus winner is labeled nonspecific, listing its domains in key order", {
  expect_identical(FormatSpecificityLabel("drug+sweet", "drug"),
                   "Nonspecific (Drug + Sweet)")
  expect_identical(FormatSpecificityLabel("savory+drug+sweet", "savory"),
                   "Nonspecific (Savory + Drug + Sweet)")
})
