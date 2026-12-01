################################################################################
##                                                                            ##
##                      TESTS: CONTEXT AND CUE ENDORSEMENT                    ##
##                                                                            ##
##  FlagContextAnswers() and BuildEndorsementData() from figure_helpers.R,    ##
##  behind Figure 1B and 1C. Every submitted prompt is in the denominator,    ##
##  so an item left blank on a submitted prompt counts as not endorsed.       ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 50

# Context answers.
MIN_ANSWERS <- 2L
MAX_ANSWERS <- 8L
MIN_PROMPTS <- 5L
MAX_PROMPTS <- 40L
CONTEXT_SEPARATOR <- ", "
MISSING_CONTEXT_SHARE <- 0.2
COMMA_ANSWER_SHARE <- 0.5

# Endorsement items.
MIN_PARTICIPANTS <- 3L
MAX_PARTICIPANTS <- 8L
MIN_PROMPTS_PER_PARTICIPANT <- 2L
MAX_PROMPTS_PER_PARTICIPANT <- 15L
MIN_ITEMS <- 2L
MAX_ITEMS <- 5L
ITEM_VALUES <- c(0, 1, NA)

PROMPT_LEVEL <- "prompt"
PARTICIPANT_LEVEL <- "participant"


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' Context answers in the style of the real ones: several contain commas,
#' which is why the answers are matched whole. None is contained in another.
#'
#' Returns:
#'   named chr: answer texts, named by the column each should become.
RandomContextAnswers <- function() {
  numAnswers <- sample(MIN_ANSWERS:MAX_ANSWERS, 1)
  answerIds <- LETTERS[seq_len(numAnswers)]
  answers <- ifelse(stats::runif(numAnswers) < COMMA_ANSWER_SHARE,
                    paste0("Activity ", answerIds, ", with a comma"),
                    paste0("Activity ", answerIds, " alone"))
  stats::setNames(answers, paste0("context", answerIds))
}

#' Prompts whose `context` lists a random non-empty subset of the answers, in
#' random order, or is NA.
#'
#' Returns:
#'   list: `promptData` (tibble with context) and `ticked` (logical matrix,
#'     one row per prompt and one column per answer).
MakeContextPrompts <- function(contextAnswers) {
  numPrompts <- sample(MIN_PROMPTS:MAX_PROMPTS, 1)
  ticked <- matrix(FALSE, nrow = numPrompts, ncol = length(contextAnswers),
                   dimnames = list(NULL, names(contextAnswers)))
  context <- character(numPrompts)
  for (prompt in seq_len(numPrompts)) {
    chosen <- sample(length(contextAnswers),
                     sample(length(contextAnswers), 1))
    ticked[prompt, chosen] <- TRUE
    context[prompt] <- paste(contextAnswers[chosen],
                             collapse = CONTEXT_SEPARATOR)
  }
  isMissing <- stats::runif(numPrompts) < MISSING_CONTEXT_SHARE
  context[isMissing] <- NA_character_
  ticked[isMissing, ] <- NA
  list(promptData = tibble::tibble(context = context), ticked = ticked)
}

#' Submitted prompts with 0/1/NA item columns, several per participant.
#'
#' Returns:
#'   tibble: participant plus one column per item, named item1, item2, ...
MakeItemPrompts <- function() {
  numParticipants <- sample(MIN_PARTICIPANTS:MAX_PARTICIPANTS, 1)
  promptsPerParticipant <- sample(
    MIN_PROMPTS_PER_PARTICIPANT:MAX_PROMPTS_PER_PARTICIPANT,
    numParticipants, replace = TRUE)
  promptData <- tibble::tibble(
    participant = rep(seq_len(numParticipants), times = promptsPerParticipant))
  numItems <- sample(MIN_ITEMS:MAX_ITEMS, 1)
  for (item in paste0("item", seq_len(numItems))) {
    promptData[[item]] <- sample(ITEM_VALUES, nrow(promptData),
                                 replace = TRUE)
  }
  promptData
}

#' Item columns of an item-prompt table.
ItemColumns <- function(promptData) {
  setdiff(names(promptData), "participant")
}

#' One level's percentages from BuildEndorsementData() output, by item.
PercentsAtLevel <- function(endorsementData, levelName, items) {
  atLevel <- endorsementData[endorsementData$level == levelName, ]
  atLevel$percent[match(items, as.character(atLevel$item))]
}

#' Percent of prompts endorsing an item, each participant weighted equally.
ExpectedPromptPercents <- function(promptData) {
  vapply(ItemColumns(promptData), function(item) {
    isEndorsed <- promptData[[item]] %in% 1
    # sum / length rather than mean(), matching the arithmetic of the code
    # under test, so exact ties stay ties when items are ordered.
    shares <- tapply(isEndorsed, promptData$participant,
                     function(x) sum(x) / length(x))
    100 * mean(shares)
  }, numeric(1), USE.NAMES = FALSE)
}

#' Percent of participants endorsing an item on at least one prompt.
ExpectedParticipantPercents <- function(promptData) {
  vapply(ItemColumns(promptData), function(item) {
    isEndorsed <- promptData[[item]] %in% 1
    100 * mean(tapply(isEndorsed, promptData$participant, any))
  }, numeric(1), USE.NAMES = FALSE)
}


################################################################################
##                                                                            ##
##                          FlagContextAnswers()                              ##
##                                                                            ##
################################################################################

test_that("each answer is flagged exactly on the prompts that ticked it, commas and all", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    contextAnswers <- RandomContextAnswers()
    prompts <- MakeContextPrompts(contextAnswers)
    isAnswered <- !is.na(prompts$promptData$context)

    flagged <- FlagContextAnswers(prompts$promptData, contextAnswers)

    flags <- as.matrix(flagged[names(contextAnswers)])
    expect_equal(unname(flags[isAnswered, , drop = FALSE]),
                 unname(1 * prompts$ticked[isAnswered, , drop = FALSE]),
                 info = paste("trial", trial))
  }
})

test_that("a prompt with no context answer gets NA for every answer", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    contextAnswers <- RandomContextAnswers()
    prompts <- MakeContextPrompts(contextAnswers)
    isMissing <- is.na(prompts$promptData$context)

    flagged <- FlagContextAnswers(prompts$promptData, contextAnswers)

    flags <- as.matrix(flagged[names(contextAnswers)])
    expect_true(all(is.na(flags[isMissing, ])), info = paste("trial", trial))
  }
})


################################################################################
##                                                                            ##
##                         BuildEndorsementData()                             ##
##                                                                            ##
################################################################################

test_that("prompt-level endorsement averages each participant's share of their prompts", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    promptData <- MakeItemPrompts()
    items <- ItemColumns(promptData)

    endorsement <- BuildEndorsementData(promptData, items)

    expect_equal(PercentsAtLevel(endorsement, PROMPT_LEVEL, items),
                 ExpectedPromptPercents(promptData),
                 info = paste("trial", trial))
  }
})

test_that("participant-level endorsement is the share of participants who endorsed the item at least once", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    promptData <- MakeItemPrompts()
    items <- ItemColumns(promptData)

    endorsement <- BuildEndorsementData(promptData, items)

    expect_equal(PercentsAtLevel(endorsement, PARTICIPANT_LEVEL, items),
                 ExpectedParticipantPercents(promptData),
                 info = paste("trial", trial))
  }
})

test_that("items are ordered from least to most endorsed, participant level first", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    promptData <- MakeItemPrompts()
    items <- ItemColumns(promptData)
    expectedOrder <- items[order(ExpectedParticipantPercents(promptData),
                                 ExpectedPromptPercents(promptData))]

    endorsement <- BuildEndorsementData(promptData, items)

    expect_identical(levels(endorsement$item), expectedOrder,
                     info = paste("trial", trial))
  }
})
