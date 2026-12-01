################################################################################
##                                                                            ##
##                     TESTS: GOOD BY GROUP MIXED MODELS                      ##
##                                                                            ##
##  SimpleCodedFactor() and PairwiseGroupContrasts() from                     ##
##  good_by_group_models.R, which code the urge mean and SD models and        ##
##  produce their group contrasts.                                            ##
##                                                                            ##
##  The contrast tests use balanced data, every participant rating every      ##
##  good. With a saturated good-by-group fixed part, the mixed model's cell   ##
##  estimates then equal the raw cell means, which gives each contrast an     ##
##  oracle that does not depend on emmeans.                                   ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 50

# Each trial fits a mixed model, so fewer of them.
NUM_MODEL_TRIALS <- 10

# SimpleCodedFactor() data.
MAX_LEVELS <- 4L
MIN_ROWS_PER_LEVEL <- 3L
MAX_ROWS_PER_LEVEL <- 8L
LEVEL_MEAN_SD <- 5

# Mixed-model data.
GOODS <- c(GOOD_REFERENCE_LEVEL, "Sweet", "Savory")
MIN_PARTICIPANTS_PER_GROUP <- 10L
MAX_PARTICIPANTS_PER_GROUP <- 20L
PARTICIPANT_SD <- 1
CELL_EFFECT_SD <- 1
RESIDUAL_SD <- 1

# The mixed models are fitted by numerical optimization.
MODEL_TOLERANCE <- 1e-6


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' A response with a different mean in each level of a random factor.
#'
#' Returns:
#'   list: `data` (tibble: level, response), `levelMeans` (named num: the
#'     sample mean of each level), and `referenceLevel` (str).
MakeLevelData <- function() {
  levelNames <- LETTERS[seq_len(sample(2:MAX_LEVELS, 1))]
  rowsPerLevel <- sample(MIN_ROWS_PER_LEVEL:MAX_ROWS_PER_LEVEL,
                         length(levelNames), replace = TRUE)
  trueMeans <- stats::rnorm(length(levelNames), sd = LEVEL_MEAN_SD)
  rowLevels <- rep(levelNames, times = rowsPerLevel)
  data <- tibble::tibble(
    level = rowLevels,
    response = stats::rnorm(length(rowLevels),
                            mean = rep(trueMeans, times = rowsPerLevel)))
  # tapply() returns a one-dimensional array, which keeps its dim attribute
  # when subset; a plain named vector compares cleanly with coefficients.
  levelMeans <- tapply(data$response, data$level, mean)
  list(data = data,
       levelMeans = stats::setNames(as.vector(levelMeans), names(levelMeans)),
       referenceLevel = sample(levelNames, 1))
}

#' Fit an ordinary regression of the response on a simple-coded level factor.
FitSimpleCodedRegression <- function(levelData) {
  modelData <- data.frame(
    response = levelData$data$response,
    coded = SimpleCodedFactor(levelData$data$level, levelData$referenceLevel))
  stats::lm(response ~ coded, data = modelData)
}

#' Balanced urge data: one row per participant and good, every participant
#' rating every good, with a participant intercept and a different mean in
#' every group-by-good cell.
#'
#' Returns:
#'   tibble: participant, group, good, urge.
MakeUrgeSummaryData <- function() {
  groupSizes <- sample(MIN_PARTICIPANTS_PER_GROUP:MAX_PARTICIPANTS_PER_GROUP,
                       2, replace = TRUE)
  groupLevels <- factor(GROUP_FACTOR_LEVELS, levels = GROUP_FACTOR_LEVELS)
  participants <- tibble::tibble(
    participant = seq_len(sum(groupSizes)),
    group = rep(groupLevels, times = groupSizes),
    intercept = stats::rnorm(sum(groupSizes), sd = PARTICIPANT_SD))
  cellEffects <- tidyr::expand_grid(group = groupLevels, good = GOODS) %>%
    dplyr::mutate(cellEffect = stats::rnorm(dplyr::n(), sd = CELL_EFFECT_SD))

  tidyr::expand_grid(participants, good = GOODS) %>%
    dplyr::left_join(cellEffects, by = c("group", "good")) %>%
    dplyr::mutate(urge = intercept + cellEffect +
                    stats::rnorm(dplyr::n(), sd = RESIDUAL_SD)) %>%
    dplyr::select(participant, group, good, urge)
}

#' Raw control-minus-OUD difference in mean urge within each good.
#'
#' Returns:
#'   named num: one difference per good.
RawGroupDifferences <- function(urgeData) {
  cellMeans <- tapply(urgeData$urge,
                      list(urgeData$good, as.character(urgeData$group)),
                      mean)
  cellMeans[, CONTROL_GROUP] - cellMeans[, OUD_GROUP]
}


################################################################################
##                                                                            ##
##                          SimpleCodedFactor()                               ##
##                                                                            ##
################################################################################

test_that("each coefficient is its level's difference from the reference level", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    levelData <- MakeLevelData()
    otherLevels <- setdiff(names(levelData$levelMeans),
                           levelData$referenceLevel)

    coefficients <- stats::coef(FitSimpleCodedRegression(levelData))

    expected <- levelData$levelMeans[otherLevels] -
      levelData$levelMeans[[levelData$referenceLevel]]
    expect_equal(unname(coefficients[paste0("coded", otherLevels)]),
                 unname(expected), info = paste("trial", trial))
  }
})

test_that("the intercept is the unweighted mean of the level means", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    levelData <- MakeLevelData()

    coefficients <- stats::coef(FitSimpleCodedRegression(levelData))

    expect_equal(unname(coefficients[["(Intercept)"]]),
                 mean(levelData$levelMeans), info = paste("trial", trial))
  }
})

test_that("a reference level absent from the data is rejected", {
  expect_error(SimpleCodedFactor(c("A", "B"), "C"), "not among the levels")
})


################################################################################
##                                                                            ##
##                        PairwiseGroupContrasts()                            ##
##                                                                            ##
################################################################################

test_that("each contrast is the control-minus-OUD difference in that good's mean", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_MODEL_TRIALS)) {
    urgeData <- MakeUrgeSummaryData()
    model <- FitGoodByGroupLmm(urgeData, "urge")

    groupContrasts <- PairwiseGroupContrasts(model)

    contrastGoods <- as.character(groupContrasts$good)
    expected <- RawGroupDifferences(urgeData)[contrastGoods]
    expect_equal(groupContrasts$estimate, unname(expected),
                 tolerance = MODEL_TOLERANCE, info = paste("trial", trial))
  }
})

test_that("the Holm correction spans every contrast of the model, not each good separately", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_MODEL_TRIALS)) {
    model <- FitGoodByGroupLmm(MakeUrgeSummaryData(), "urge")

    groupContrasts <- PairwiseGroupContrasts(model)

    expect_equal(groupContrasts$pHolm,
                 stats::p.adjust(groupContrasts$p, method = "holm"),
                 info = paste("trial", trial))
  }
})

test_that("Cohen's d divides each difference by the model's total SD", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_MODEL_TRIALS)) {
    model <- FitGoodByGroupLmm(MakeUrgeSummaryData(), "urge")
    participantVariance <- as.numeric(lme4::VarCorr(model)$participant)
    totalSd <- sqrt(participantVariance + stats::sigma(model)^2)

    groupContrasts <- PairwiseGroupContrasts(model)

    expect_equal(groupContrasts$cohensD, groupContrasts$estimate / totalSd,
                 tolerance = MODEL_TOLERANCE, info = paste("trial", trial))
  }
})
