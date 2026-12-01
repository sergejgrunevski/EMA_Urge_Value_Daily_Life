################################################################################
##                                                                            ##
##                       TESTS: DAY-LEVEL DRUG USE                            ##
##                                                                            ##
##  AnyUseOrNA(), JoinMorningNightDrugUse(), ScoreDayDrugUse(), and           ##
##  BuildDayDrugUseData() from drug_use_summaries.R, which build the          ##
##  outcome of the drug-use models.                                           ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 100

ANSWER_VALUES <- c(0, 1, NA)
MAX_ANSWERS <- 6L

# A short study keeps the morning, night, and general days overlapping often.
STUDY_DAYS <- 10L
MIN_PROMPT_DAYS <- 3L
MAX_PROMPT_DAYS <- 8L
MAX_PARTICIPANTS <- 3L
PARTICIPANT_ID_RANGE <- 100:999
EXAMPLE_PARTICIPANT_ID <- 101

MIN_SCORED_DAYS <- 20L
MAX_SCORED_DAYS <- 40L

DAY_ANSWER_COLUMNS <- c("generalOpioidUse", "morningPromptOpioidUse",
                        "nightPromptOpioidUse")

# Any responseType other than SUBMISSION_RESPONSE_TYPE; none of the code
# under test reads it.
MISSED_RESPONSE_TYPE <- "Missed"


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' Random 0/1/NA answers.
RandomAnswers <- function(numAnswers) {
  sample(ANSWER_VALUES, numAnswers, replace = TRUE)
}

#' Participant-day keys, for matching rows across tables.
DayKeys <- function(participant, emaDay) {
  paste(participant, emaDay, sep = "_")
}

#' One row per prompt day for each participant, on a random subset of the
#' study days (plus the day after them, which a morning prompt can fall on).
#'
#' Args:
#'   participants (num): participant IDs.
#'
#' Returns:
#'   tibble: participant, group, emaDay, responseType.
MakePromptDays <- function(participants) {
  promptDays <- dplyr::bind_rows(lapply(participants, function(id) {
    numDays <- sample(MIN_PROMPT_DAYS:MAX_PROMPT_DAYS, 1)
    tibble::tibble(participant = id,
                   emaDay = as.numeric(sort(sample(STUDY_DAYS + 1L, numDays))))
  }))
  promptDays$group <- factor(OUD_GROUP, levels = GROUP_FACTOR_LEVELS)
  promptDays$responseType <- SUBMISSION_RESPONSE_TYPE
  promptDays
}

#' Prompts of one type, as SelectPromptType() returns them.
#'
#' Args:
#'   participants (num): participant IDs.
#'   answerColumns (chr): the prompt type's columns, filled with 0/1/NA.
#'
#' Returns:
#'   tibble: one row per prompt.
MakePrompts <- function(participants, answerColumns) {
  prompts <- MakePromptDays(participants)
  for (column in answerColumns) {
    prompts[[column]] <- RandomAnswers(nrow(prompts))
  }
  prompts
}

#' General-prompt days, as SummarizeGeneralPromptDays() returns them.
#'
#' Args:
#'   participants (num): participant IDs.
#'
#' Returns:
#'   tibble: participant, group, emaDay, generalOpioidUse.
MakeGeneralDays <- function(participants) {
  MakePromptDays(participants) %>%
    dplyr::transmute(participant, group, emaDay,
                     generalOpioidUse = RandomAnswers(dplyr::n()))
}

#' Random participant IDs.
RandomParticipants <- function() {
  as.numeric(sample(PARTICIPANT_ID_RANGE, sample(MAX_PARTICIPANTS, 1)))
}

#' A prompt file in the shape ReadPublicPromptData() returns: every prompt
#' type's columns are present on every row, NA where they do not apply.
#'
#' Args:
#'   prompts (tibble): the prompt rows, holding only the columns they use.
#'
#' Returns:
#'   tibble: `prompts` with every public prompt column added.
MakePromptFile <- function(prompts) {
  allColumns <- unique(c(PUBLIC_KEY_COLUMNS, "promptType",
                         unlist(PUBLIC_PROMPT_TYPE_COLUMNS)))
  for (column in setdiff(allColumns, names(prompts))) {
    prompts[[column]] <- if (column %in% PUBLIC_PROMPT_TEXT_COLUMNS) {
      NA_character_
    } else {
      NA_real_
    }
  }
  prompts
}


################################################################################
##                                                                            ##
##                               AnyUseOrNA()                                 ##
##                                                                            ##
################################################################################

test_that("an answer set with nothing answered is NA", {
  for (numAnswers in seq_len(MAX_ANSWERS)) {
    expect_identical(AnyUseOrNA(rep(NA_real_, numAnswers)), NA_real_,
                     info = paste(numAnswers, "answers"))
  }
})

test_that("an answer set with something answered reports use exactly when an answer is 1", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    answers <- RandomAnswers(sample(MAX_ANSWERS, 1))
    answers[sample.int(length(answers), 1)] <- sample(c(0, 1), 1)

    expect_identical(AnyUseOrNA(answers), as.numeric(any(answers %in% 1)),
                     info = paste("answers:", toString(answers)))
  }
})


################################################################################
##                                                                            ##
##                        JoinMorningNightDrugUse()                           ##
##                                                                            ##
################################################################################

test_that("a morning answer is credited to the previous study day", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    participants <- RandomParticipants()
    morning <- MakePrompts(participants, PUBLIC_MORNING_PROMPT_COLUMNS)

    joined <- JoinMorningNightDrugUse(
      MakeGeneralDays(participants), morning,
      MakePrompts(participants, PUBLIC_NIGHT_PROMPT_COLUMNS))
    expected <- morning$morningPromptOpioidUse[
      match(DayKeys(joined$participant, joined$emaDay + 1),
            DayKeys(morning$participant, morning$emaDay))]

    expect_identical(joined$morningPromptOpioidUse, expected,
                     info = paste("trial", trial))
  }
})

test_that("night answers and medication stay on their own study day", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    participants <- RandomParticipants()
    night <- MakePrompts(participants, PUBLIC_NIGHT_PROMPT_COLUMNS)

    joined <- JoinMorningNightDrugUse(
      MakeGeneralDays(participants),
      MakePrompts(participants, PUBLIC_MORNING_PROMPT_COLUMNS), night)
    nightRows <- match(DayKeys(joined$participant, joined$emaDay),
                       DayKeys(night$participant, night$emaDay))

    expect_identical(joined$nightPromptOpioidUse,
                     night$nightPromptOpioidUse[nightRows],
                     info = paste("trial", trial))
    expect_identical(joined$moudTaken, night$moudTaken[nightRows],
                     info = paste("trial", trial))
  }
})

test_that("joining keeps exactly the general-prompt days, in order", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    participants <- RandomParticipants()
    generalDays <- MakeGeneralDays(participants)

    joined <- JoinMorningNightDrugUse(
      generalDays,
      MakePrompts(participants, PUBLIC_MORNING_PROMPT_COLUMNS),
      MakePrompts(participants, PUBLIC_NIGHT_PROMPT_COLUMNS))

    expect_equal(joined[names(generalDays)], generalDays,
                 info = paste("trial", trial))
  }
})


################################################################################
##                                                                            ##
##                            ScoreDayDrugUse()                               ##
##                                                                            ##
################################################################################

test_that("each day's opioid use combines only that day's three answers", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numDays <- sample(MIN_SCORED_DAYS:MAX_SCORED_DAYS, 1)
    dayData <- tibble::tibble(
      participant = EXAMPLE_PARTICIPANT_ID,
      group = factor(OUD_GROUP, levels = GROUP_FACTOR_LEVELS),
      emaDay = as.numeric(seq_len(numDays)),
      generalOpioidUse = RandomAnswers(numDays),
      morningPromptOpioidUse = RandomAnswers(numDays),
      nightPromptOpioidUse = RandomAnswers(numDays),
      moudTaken = RandomAnswers(numDays))

    answers <- as.matrix(dayData[DAY_ANSWER_COLUMNS])
    isUnanswered <- rowSums(!is.na(answers)) == 0
    expected <- ifelse(isUnanswered, NA_real_,
                       as.numeric(rowSums(answers == 1, na.rm = TRUE) > 0))

    expect_identical(ScoreDayDrugUse(dayData)$opioidUse, expected,
                     info = paste("trial", trial))
  }
})


################################################################################
##                                                                            ##
##                          BuildDayDrugUseData()                             ##
##                                                                            ##
################################################################################

test_that("a day whose general prompts were all missed is scored from the next morning's answer", {
  missedDay <- 3
  nextDay <- missedDay + 1
  # Both general prompts of the missed day go unanswered; the next morning
  # reports use the night before.
  prompts <- tibble::tibble(
    participant  = EXAMPLE_PARTICIPANT_ID,
    group        = factor(OUD_GROUP, levels = GROUP_FACTOR_LEVELS),
    promptType   = c(PROMPT_TYPE_GENERAL, PROMPT_TYPE_GENERAL,
                     PROMPT_TYPE_GENERAL, PROMPT_TYPE_MORNING),
    emaDay       = c(missedDay, missedDay, nextDay, nextDay),
    responseType = c(MISSED_RESPONSE_TYPE, MISSED_RESPONSE_TYPE,
                     SUBMISSION_RESPONSE_TYPE, SUBMISSION_RESPONSE_TYPE),
    genPromptOpioidUse     = c(NA, NA, 0, NA),
    morningPromptOpioidUse = c(NA, NA, NA, 1))

  dayDrugUse <- BuildDayDrugUseData(MakePromptFile(prompts))

  expect_identical(dayDrugUse$opioidUse[dayDrugUse$emaDay == missedDay], 1)
})
