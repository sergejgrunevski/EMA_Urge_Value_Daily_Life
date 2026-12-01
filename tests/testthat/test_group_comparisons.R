################################################################################
##                                                                            ##
##                       TESTS: GROUP COMPARISONS                             ##
##                                                                            ##
##  CompareGroups() and FormatComparison() from table_helpers.R, which        ##
##  produce the Table 1 and compliance group comparisons. Each effect size    ##
##  is checked against the definition the manuscript reports for it, so a     ##
##  reader can recompute it from the printed statistic.                       ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 50

COMPARED_COLUMN <- "score"
COMPARISON_TYPES <- c("t", "wilcox", "chisq")

MIN_GROUP_SIZE <- 8L
MAX_GROUP_SIZE <- 30L
MAX_GROUP_SHIFT <- 2

# Categorical groups are large enough that every expected count clears the
# chi-square approximation's usual minimum of 5.
MIN_CATEGORICAL_GROUP_SIZE <- 60L
MAX_CATEGORICAL_GROUP_SIZE <- 100L
MAX_CATEGORIES <- 4L
UNOBSERVED_CATEGORY <- "Z"

MISSING_SHARE <- 0.15

# A formatted number: optional sign, digits with thousands separators, two
# decimals, and optionally a Unicode-superscript power of ten.
SUPERSCRIPT_CHARACTERS <- paste0("\U207B\U2070\U00B9\U00B2\U00B3\U2074",
                                 "\U2075\U2076\U2077\U2078\U2079")
NUMBER_PATTERN <- paste0("-?[0-9,]+\\.[0-9]{2}",
                         "(", TIMES_SIGN, "10[", SUPERSCRIPT_CHARACTERS,
                         "]+)?")


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' Random group sizes for the control and OUD groups.
RandomGroupSizes <- function(minSize, maxSize) {
  c(control = sample(minSize:maxSize, 1), oud = sample(minSize:maxSize, 1))
}

#' A group column for the given sizes, control rows first.
GroupColumn <- function(groupSizes) {
  factor(rep(c(CONTROL_GROUP, OUD_GROUP), times = groupSizes),
         levels = GROUP_FACTOR_LEVELS)
}

#' One row per participant with a continuous score, the control group shifted
#' by a random amount.
#'
#' Returns:
#'   tibble: group, score.
MakeContinuousData <- function() {
  groupSizes <- RandomGroupSizes(MIN_GROUP_SIZE, MAX_GROUP_SIZE)
  shift <- stats::runif(1, -MAX_GROUP_SHIFT, MAX_GROUP_SHIFT)
  tibble::tibble(
    group = GroupColumn(groupSizes),
    score = c(stats::rnorm(groupSizes[["control"]], mean = shift),
              stats::rnorm(groupSizes[["oud"]])))
}

#' One row per participant with a categorical score; every category is
#' observed in both groups.
#'
#' Args:
#'   numCategories (int): number of categories, at least 2.
#'
#' Returns:
#'   tibble: group, score (character).
MakeCategoricalData <- function(numCategories) {
  categories <- LETTERS[seq_len(numCategories)]
  groupSizes <- RandomGroupSizes(MIN_CATEGORICAL_GROUP_SIZE,
                                 MAX_CATEGORICAL_GROUP_SIZE)
  GroupCategories <- function(groupSize) {
    sample(c(categories,
             sample(categories, groupSize - numCategories, replace = TRUE)))
  }
  tibble::tibble(
    group = GroupColumn(groupSizes),
    score = c(GroupCategories(groupSizes[["control"]]),
              GroupCategories(groupSizes[["oud"]])))
}

#' Data suited to one comparison type.
MakeComparisonData <- function(type) {
  if (type == "chisq") {
    return(MakeCategoricalData(sample(2:MAX_CATEGORIES, 1)))
  }
  MakeContinuousData()
}

#' One group's scores.
GroupScores <- function(data, groupValue) {
  data[[COMPARED_COLUMN]][data$group == groupValue]
}

#' The pattern a formatted comparison of one type must match in full.
ComparisonPattern <- function(type) {
  statisticPattern <- switch(type,
    t      = paste0(ITALIC_T, "\\(", NUMBER_PATTERN, "\\)=", NUMBER_PATTERN),
    wilcox = paste0(ITALIC_W, "=", NUMBER_PATTERN),
    chisq  = paste0(ITALIC_CHI_SQ, "\\([0-9]+\\)=", NUMBER_PATTERN))
  effectSymbol <- switch(type,
    t      = ITALIC_D,
    wilcox = RANK_BISERIAL_SYMBOL,
    chisq  = paste0("(", ITALIC_PHI, "|", ITALIC_V, ")"))
  paste0("^", statisticPattern,
         ", ", ITALIC_P, "=", NUMBER_PATTERN,
         ", ", effectSymbol, "=", NUMBER_PATTERN,
         ", ", round(100 * CONFIDENCE_LEVEL), "% CI \\[",
         NUMBER_PATTERN, ", ", NUMBER_PATTERN, "\\]$")
}


################################################################################
##                                                                            ##
##                             EFFECT SIZES                                   ##
##                                                                            ##
################################################################################

test_that("Cohen's d is the control-minus-OUD mean difference over the pooled SD", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    data <- MakeContinuousData()
    control <- GroupScores(data, CONTROL_GROUP)
    oud <- GroupScores(data, OUD_GROUP)
    pooledVariance <- ((length(control) - 1) * stats::var(control) +
                         (length(oud) - 1) * stats::var(oud)) /
      (length(control) + length(oud) - 2)

    comparison <- CompareGroups(data, COMPARED_COLUMN, "t")

    expect_equal(comparison$effectSize,
                 (mean(control) - mean(oud)) / sqrt(pooledVariance),
                 info = paste("trial", trial))
  }
})

test_that("the rank-biserial correlation can be recomputed from the reported W", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    data <- MakeContinuousData()
    numControl <- length(GroupScores(data, CONTROL_GROUP))
    numOud <- length(GroupScores(data, OUD_GROUP))

    comparison <- CompareGroups(data, COMPARED_COLUMN, "wilcox")
    rankSum <- unname(comparison$test$statistic)

    expect_equal(comparison$effectSize,
                 2 * rankSum / (numControl * numOud) - 1,
                 info = paste("trial", trial))
  }
})

test_that("Cramer's V can be recomputed from the reported chi-square", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    data <- MakeCategoricalData(sample(2:MAX_CATEGORIES, 1))
    numCategories <- length(unique(data[[COMPARED_COLUMN]]))

    comparison <- CompareGroups(data, COMPARED_COLUMN, "chisq")
    chiSquare <- unname(comparison$test$statistic)
    smallerDimension <- min(2, numCategories)

    expect_equal(comparison$effectSize,
                 sqrt(chiSquare / (nrow(data) * (smallerDimension - 1))),
                 info = paste("trial", trial))
  }
})

test_that("the phi and V interval is one-sided, its upper bound pinned at 1", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    data <- MakeCategoricalData(sample(2:MAX_CATEGORIES, 1))

    comparison <- CompareGroups(data, COMPARED_COLUMN, "chisq")

    expect_equal(comparison$effectSizeCi[2], 1, info = paste("trial", trial))
  }
})


################################################################################
##                                                                            ##
##                              DATA HANDLING                                 ##
##                                                                            ##
################################################################################

test_that("missing values are dropped before every comparison", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    type <- sample(COMPARISON_TYPES, 1)
    data <- MakeComparisonData(type)
    withMissing <- data
    isMissing <- stats::runif(nrow(data)) < MISSING_SHARE
    withMissing[[COMPARED_COLUMN]][isMissing] <- NA

    expect_identical(CompareGroups(withMissing, COMPARED_COLUMN, type),
                     CompareGroups(withMissing[!isMissing, ], COMPARED_COLUMN,
                                   type),
                     info = paste("trial", trial, "type", type))
  }
})

test_that("unused factor levels are not counted as categories", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    data <- MakeCategoricalData(sample(2:MAX_CATEGORIES, 1))
    withUnusedLevel <- data
    withUnusedLevel[[COMPARED_COLUMN]] <- factor(
      data[[COMPARED_COLUMN]],
      levels = c(sort(unique(data[[COMPARED_COLUMN]])), UNOBSERVED_CATEGORY))

    expect_identical(CompareGroups(withUnusedLevel, COMPARED_COLUMN, "chisq"),
                     CompareGroups(data, COMPARED_COLUMN, "chisq"),
                     info = paste("trial", trial))
  }
})

test_that("a column missing from the data is rejected", {
  data <- MakeContinuousData()

  expect_error(CompareGroups(data, "notAColumn", "t"), "not in the data")
})

test_that("an unknown comparison type is rejected", {
  data <- MakeContinuousData()

  expect_error(CompareGroups(data, COMPARED_COLUMN, "anova"),
               "Unknown comparison type")
})


################################################################################
##                                                                            ##
##                             FormatComparison()                             ##
##                                                                            ##
################################################################################

test_that("a two-category comparison is reported as phi and a larger one as V", {
  withr::local_seed(TEST_SEED)
  twoByTwo <- FormatComparison(
    CompareGroups(MakeCategoricalData(2), COMPARED_COLUMN, "chisq"))
  twoByThree <- FormatComparison(
    CompareGroups(MakeCategoricalData(3), COMPARED_COLUMN, "chisq"))

  expect_true(grepl(paste0(ITALIC_PHI, "="), twoByTwo, fixed = TRUE))
  expect_true(grepl(paste0(ITALIC_V, "="), twoByThree, fixed = TRUE))
})

test_that("every comparison reads statistic, p, effect size, then interval, with no spaces around '='", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    type <- sample(COMPARISON_TYPES, 1)
    formatted <- FormatComparison(
      CompareGroups(MakeComparisonData(type), COMPARED_COLUMN, type))

    expect_true(grepl(ComparisonPattern(type), formatted, perl = TRUE),
                info = paste("type", type, "formatted:", formatted))
  }
})
