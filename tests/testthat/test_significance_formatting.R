################################################################################
##                                                                            ##
##                     TESTS: P-VALUES AND SIGNIFICANCE STARS                 ##
##                                                                            ##
##  FormatPValue() from table_helpers.R, used in every reported group         ##
##  comparison, and SignificanceStars() from urge_correlations.R, which       ##
##  annotates the heat-map cells.                                             ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 100

# p-values below 0.005 round to "0.00" at two decimals. 0.005 itself is
# avoided: in floating point it can fall either side of the rounding boundary.
MAX_TINY_P_EXPONENT <- log10(0.0049)
MIN_TINY_P_EXPONENT <- -15
MIN_LEGIBLE_P <- 0.006

ROUNDING_HALF_UNIT <- 0.005
TOLERANCE_SLACK <- 1 + 1e-6

SUPERSCRIPT_VALUES <- stats::setNames(
  0:9, c("\U2070", "\U00B9", "\U00B2", "\U00B3", "\U2074", "\U2075",
         "\U2076", "\U2077", "\U2078", "\U2079"))
SUPERSCRIPT_MINUS <- "\U207B"


#' Parse a number printed as "m×10ⁿ".
ParseUnicodeScientific <- function(text) {
  parts <- strsplit(text, paste0(TIMES_SIGN, "10"), fixed = TRUE)[[1]]
  exponentCharacters <- strsplit(parts[2], "")[[1]]
  isNegativeExponent <- exponentCharacters[1] == SUPERSCRIPT_MINUS
  digitCharacters <- exponentCharacters[exponentCharacters !=
                                          SUPERSCRIPT_MINUS]
  exponent <- as.numeric(paste(SUPERSCRIPT_VALUES[digitCharacters],
                               collapse = ""))
  as.numeric(parts[1]) * 10^(if (isNegativeExponent) -exponent else exponent)
}


################################################################################
##                                                                            ##
##                              FormatPValue()                                ##
##                                                                            ##
################################################################################

test_that("a p-value that would round to zero is shown in scientific notation that reads back", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    p <- 10^stats::runif(1, MIN_TINY_P_EXPONENT, MAX_TINY_P_EXPONENT)

    formatted <- FormatPValue(p)

    expect_lte(abs(ParseUnicodeScientific(formatted) - p),
               ROUNDING_HALF_UNIT * p * TOLERANCE_SLACK)
  }
})

test_that("a p-value legible at two decimals is shown with exactly two", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    p <- stats::runif(1, MIN_LEGIBLE_P, 1)

    formatted <- FormatPValue(p)

    expect_match(formatted, "^[01]\\.[0-9]{2}$", info = paste("p =", p))
    expect_lte(abs(as.numeric(formatted) - p),
               ROUNDING_HALF_UNIT * TOLERANCE_SLACK)
  }
})

test_that("a missing p-value stays missing", {
  expect_identical(FormatPValue(NA_real_), NA_character_)
})


################################################################################
##                                                                            ##
##                            SignificanceStars()                             ##
##                                                                            ##
################################################################################

test_that("stars follow the .05, .01, and .001 thresholds, each one exclusive", {
  expectedStars <- c("0.2"     = "",
                     "0.05"    = "",
                     "0.0499"  = "*",
                     "0.01"    = "*",
                     "0.0099"  = "**",
                     "0.001"   = "**",
                     "0.00099" = "***",
                     "0"       = "***")
  for (pText in names(expectedStars)) {
    expect_identical(SignificanceStars(as.numeric(pText)),
                     expectedStars[[pText]], info = paste("p =", pText))
  }
})

test_that("a missing p-value has no stars to show", {
  expect_identical(SignificanceStars(NA_real_), NA_character_)
})

test_that("more than one p-value at a time is rejected", {
  expect_error(SignificanceStars(c(0.01, 0.2)), "single p-value")
})
