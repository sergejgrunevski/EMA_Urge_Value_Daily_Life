################################################################################
##                                                                            ##
##                       TESTS: CELL HMM INPUT                                ##
##                                                                            ##
##  BuildCellHmmInput() from run_hmm_cell.R, which defines the series every   ##
##  HMM cell is fitted on and the day lookup that maps decoded states back    ##
##  to their study day.                                                       ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 25

WTP_GOODS <- c(GOOD_HEROIN, GOOD_SNICKERS, GOOD_DORITOS)
URGE_COLUMNS <- c("centPromptUrgeHeroin", "centPromptUrgeSweet",
                  "centPromptUrgeSavory")
WTP_QUANTITIES <- c(1, 2, 4)

STUDY_DAYS <- 28L
MIN_DAYS_PER_PARTICIPANT <- 3L
MAX_DAYS_PER_PARTICIPANT <- 10L

# Enough participants that each group usually holds several, so that
# excluding some of a cell's participants still leaves others behind.
MIN_PARTICIPANTS <- 4L
MAX_PARTICIPANTS <- 8L
PARTICIPANT_ID_RANGE <- 100:999

URGE_LIMIT <- 50
VALUE_MAX  <- 100
MISSING_SHARE <- 0.15


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' Replace a random share of values with NA.
WithMissing <- function(values) {
  values[stats::runif(length(values)) < MISSING_SHARE] <- NA
  values
}

#' Participant-day keys, for matching rows across tables.
DayKeys <- function(participant, emaDay) {
  paste(participant, emaDay, sep = "_")
}

#' One participant's study days, each with its day-level urges.
#'
#' Args:
#'   participantId (num): the participant's ID.
#'   groupValue (str): OUD_GROUP or CONTROL_GROUP.
#'
#' Returns:
#'   tibble: participant, group, emaDay, and one column per URGE_COLUMNS.
MakeParticipantDays <- function(participantId, groupValue) {
  numDays <- sample(MIN_DAYS_PER_PARTICIPANT:MAX_DAYS_PER_PARTICIPANT, 1)
  days <- tibble::tibble(
    participant = participantId,
    group       = factor(groupValue, levels = GROUP_FACTOR_LEVELS),
    emaDay      = as.numeric(sort(sample(STUDY_DAYS, numDays))))
  for (urgeColumn in URGE_COLUMNS) {
    days[[urgeColumn]] <- WithMissing(
      stats::runif(numDays, -URGE_LIMIT, URGE_LIMIT))
  }
  days
}

#' A WTP data set: every participant-day crossed with every good and
#' quantity, one value per row, sorted by participant and day.
#'
#' Returns:
#'   tibble: participant, group, emaDay, the urge columns, good, quant,
#'     value.
MakeWtpData <- function() {
  numParticipants <- sample(MIN_PARTICIPANTS:MAX_PARTICIPANTS, 1)
  participantIds <- as.numeric(sample(PARTICIPANT_ID_RANGE, numParticipants))
  groups <- sample(rep_len(c(OUD_GROUP, CONTROL_GROUP), numParticipants))
  days <- dplyr::bind_rows(Map(MakeParticipantDays, participantIds, groups))
  tidyr::expand_grid(days, good = WTP_GOODS, quant = WTP_QUANTITIES) %>%
    dplyr::mutate(value = WithMissing(stats::runif(dplyr::n(), 0, VALUE_MAX)))
}

#' A random cell of a WTP data set. The group is taken from a random row, so
#' the cell always holds at least one participant.
#'
#' Returns:
#'   list: goodId, groupValue, urgeCol.
RandomCell <- function(wtpData) {
  list(goodId     = sample(WTP_GOODS, 1),
       groupValue = as.character(sample(wtpData$group, 1)),
       urgeCol    = sample(URGE_COLUMNS, 1))
}

#' Which rows of a WTP data set belong to a cell.
IsCellRow <- function(wtpData, cell) {
  wtpData$group == cell$groupValue & wtpData$good == cell$goodId
}

#' BuildCellHmmInput() called for a cell.
BuildInputForCell <- function(wtpData, cell, excludeSubs = numeric(0)) {
  BuildCellHmmInput(wtpData, cell$goodId, cell$groupValue, cell$urgeCol,
                    excludeSubs)
}


################################################################################
##                                                                            ##
##                                  TESTS                                     ##
##                                                                            ##
################################################################################

test_that("there is one matrix row per participant-day of the cell, matched row for row by the day lookup", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    wtpData <- MakeWtpData()
    cell <- RandomCell(wtpData)
    cellRows <- wtpData[IsCellRow(wtpData, cell), ]

    cellInput <- BuildInputForCell(wtpData, cell)
    lookupKeys <- DayKeys(cellInput$dayLookup$participant,
                          cellInput$dayLookup$emaDay)

    expect_equal(sort(lookupKeys),
                 sort(unique(DayKeys(cellRows$participant, cellRows$emaDay))),
                 info = paste("trial", trial))
    expect_equal(unname(cellInput$matrix[, "participant"]),
                 cellInput$dayLookup$participant,
                 info = paste("trial", trial))
  }
})

test_that("momentValue is the day's mean value centered on the participant's mean over days", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    wtpData <- MakeWtpData()
    cell <- RandomCell(wtpData)
    cellRows <- wtpData[IsCellRow(wtpData, cell), ]

    cellInput <- BuildInputForCell(wtpData, cell)
    lookup <- cellInput$dayLookup

    dayMeans <- tapply(cellRows$value,
                       DayKeys(cellRows$participant, cellRows$emaDay),
                       mean, na.rm = TRUE)
    lookupDayMeans <- as.numeric(dayMeans[DayKeys(lookup$participant,
                                                  lookup$emaDay)])
    participantMeans <- stats::ave(lookupDayMeans, lookup$participant,
                                   FUN = function(x) mean(x, na.rm = TRUE))
    expected <- lookupDayMeans - participantMeans
    expected[is.nan(expected)] <- NA

    expect_equal(unname(cellInput$matrix[, "momentValue"]), expected,
                 info = paste("trial", trial))
  }
})

test_that("a day with no observed value is NA in the matrix, not NaN", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    wtpData <- MakeWtpData()
    cell <- RandomCell(wtpData)
    cellRowIndices <- which(IsCellRow(wtpData, cell))
    cellKeys <- DayKeys(wtpData$participant[cellRowIndices],
                        wtpData$emaDay[cellRowIndices])
    emptyDay <- sample(cellKeys, 1)
    wtpData$value[cellRowIndices[cellKeys == emptyDay]] <- NA

    cellInput <- BuildInputForCell(wtpData, cell)
    isEmptyDay <- DayKeys(cellInput$dayLookup$participant,
                          cellInput$dayLookup$emaDay) == emptyDay

    expect_identical(unname(cellInput$matrix[isEmptyDay, "momentValue"]),
                     NA_real_, info = paste("trial", trial))
  }
})

test_that("momentUrge is the day's value of the cell's urge column", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    wtpData <- MakeWtpData()
    cell <- RandomCell(wtpData)
    dayUrges <- dplyr::distinct(
      wtpData[IsCellRow(wtpData, cell),
              c("participant", "emaDay", cell$urgeCol)])

    cellInput <- BuildInputForCell(wtpData, cell)
    lookup <- cellInput$dayLookup
    expected <- dayUrges[[cell$urgeCol]][
      match(DayKeys(lookup$participant, lookup$emaDay),
            DayKeys(dayUrges$participant, dayUrges$emaDay))]

    expect_equal(unname(cellInput$matrix[, "momentUrge"]), expected,
                 info = paste("trial", trial))
  }
})

test_that("values outside the cell and the other urge columns do not affect the input", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    wtpData <- MakeWtpData()
    cell <- RandomCell(wtpData)

    perturbed <- wtpData
    isOutsideCell <- !IsCellRow(wtpData, cell)
    perturbed$value[isOutsideCell] <- stats::runif(sum(isOutsideCell), 0,
                                                   VALUE_MAX)
    for (urgeColumn in setdiff(URGE_COLUMNS, cell$urgeCol)) {
      perturbed[[urgeColumn]] <- stats::runif(nrow(perturbed), -URGE_LIMIT,
                                              URGE_LIMIT)
    }

    expect_identical(BuildInputForCell(perturbed, cell),
                     BuildInputForCell(wtpData, cell),
                     info = paste("trial", trial))
  }
})

test_that("excluding participants matches removing their rows beforehand", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    wtpData <- MakeWtpData()
    cell <- RandomCell(wtpData)
    cellParticipants <- unique(wtpData$participant[IsCellRow(wtpData, cell)])
    # Leave at least one participant in the cell.
    numExcluded <- sample.int(length(cellParticipants), 1) - 1L
    excluded <- cellParticipants[sample.int(length(cellParticipants),
                                            numExcluded)]
    remaining <- wtpData[!wtpData$participant %in% excluded, ]

    expect_identical(BuildInputForCell(wtpData, cell, excludeSubs = excluded),
                     BuildInputForCell(remaining, cell),
                     info = paste("trial", trial))
  }
})

test_that("occasions follow study-day order within each participant, however the input rows are ordered", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    wtpData <- MakeWtpData()
    cell <- RandomCell(wtpData)
    shuffled <- wtpData[sample(nrow(wtpData)), ]

    dayOrder <- BuildInputForCell(shuffled, cell)$dayLookup %>%
      dplyr::arrange(participant, occasion) %>%
      dplyr::summarize(.by = participant,
                       isInDayOrder = !is.unsorted(emaDay, strictly = TRUE))

    expect_true(all(dayOrder$isInDayOrder), info = paste("trial", trial))
  }
})
