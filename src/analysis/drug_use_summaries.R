################################################################################
##                                                                            ##
##                     EMA DRUG USE AND CRAVING SUMMARIES                     ##
##                                                                            ##
##  Day-level opioid use and medication rebuilt from the public prompt        ##
##  file, and the per-participant EMA and craving summaries reported by       ##
##  moud.R. Uses FormatMeanSd() and FormatNumber() from                       ##
##  table_helpers.R.                                                          ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                                 CONSTANTS                                  ##
##                                                                            ##
################################################################################

# --- Reported EMA summary -----------------------------------------------------
#
# Label -> column in the per-participant EMA summary.
EMA_SUMMARY_MEASURES <- c(
  "EMA: medication taken (prop. of days)" = "emaMoudTaken",
  "EMA: opioid use (prop. of days)"       = "emaOpioidUse"
)

# --- Reported craving ---------------------------------------------------------

# Prompt items are rated 0-100. A response strictly above this counts as high.
HIGH_RESPONSE_THRESHOLD <- 50

# Label -> column in the prompt-level craving data.
CRAVING_MEASURES <- c("Heroin/opioid urge" = "promptUrgeHeroin")


################################################################################
##                                                                            ##
##                            INDICATOR FUNCTIONS                             ##
##                                                                            ##
################################################################################

#' Mean ignoring missing values, returning NA (not NaN) for an all-NA input.
MeanOrNA <- function(values) {
  result <- mean(values, na.rm = TRUE)
  if (is.nan(result)) NA_real_ else result
}

#' Whether any of a set of 0/1 drug-use answers reports use.
#'
#' Unanswered items are ignored, but a set with no answers at all stays NA:
#' scoring it 0 would assert that no use occurred on a day with no
#' observations, and prompts are more likely to be missed on days with use.
#'
#' Args:
#'   values (num): 0/1/NA answers.
#'
#' Returns:
#'   numeric(1): 1 if any answer is 1, 0 if every answer is 0, NA if none
#'     was answered.
AnyUseOrNA <- function(values) {
  if (all(is.na(values))) {
    return(NA_real_)
  }
  as.numeric(any(values == 1, na.rm = TRUE))
}


################################################################################
##                                                                            ##
##                           DAY-LEVEL DRUG USE                               ##
##                                                                            ##
##  Rebuilds the day-level opioid-use and medication indicators from the      ##
##  public prompt file, matching the day-level data the wrangling pipeline    ##
##  derived: one row per participant-day of the general prompts, including    ##
##  days on which every general prompt was missed.                            ##
##                                                                            ##
################################################################################

#' Reduce the general prompts to one row per participant-day.
#'
#' Missed prompts carry no answers, so they add nothing to the day's score,
#' but a day whose prompts were all missed keeps its row: the morning and
#' night prompts can still score it.
#'
#' Args:
#'   generalData (tibble): general prompts from SelectPromptType().
#'
#' Returns:
#'   tibble: participant, group, emaDay, generalOpioidUse.
SummarizeGeneralPromptDays <- function(generalData) {
  generalData %>%
    dplyr::summarize(
      .by = c(participant, group, emaDay),
      generalOpioidUse = AnyUseOrNA(genPromptOpioidUse)
    )
}

#' Join the morning and night drug-use answers onto the participant-days.
#'
#' The morning prompt asks about use "last night", i.e. during the night that
#' belongs to the previous study day, so a morning answer on day d is credited
#' to day d - 1.
#'
#' Args:
#'   dayData (tibble): output of SummarizeGeneralPromptDays().
#'   morningData, nightData (tibble): morning and night prompts from
#'     SelectPromptType().
#'
#' Returns:
#'   tibble: `dayData` plus morningPromptOpioidUse, nightPromptOpioidUse, and
#'     moudTaken.
JoinMorningNightDrugUse <- function(dayData, morningData, nightData) {
  morningDrugUse <- morningData %>%
    dplyr::transmute(participant, emaDay = emaDay - 1, morningPromptOpioidUse)
  nightDrugUse <- nightData %>%
    dplyr::select(participant, emaDay, nightPromptOpioidUse, moudTaken)

  dayData %>%
    dplyr::left_join(morningDrugUse, by = c("participant", "emaDay"),
                     relationship = "one-to-one") %>%
    dplyr::left_join(nightDrugUse, by = c("participant", "emaDay"),
                     relationship = "one-to-one")
}

#' Score each participant-day's opioid use across the three prompt types.
#'
#' Args:
#'   dayData (tibble): output of JoinMorningNightDrugUse().
#'
#' Returns:
#'   tibble: participant, group, emaDay, opioidUse, moudTaken.
ScoreDayDrugUse <- function(dayData) {
  dayData %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      opioidUse = AnyUseOrNA(
        c(generalOpioidUse, morningPromptOpioidUse, nightPromptOpioidUse)
      )
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(participant, group, emaDay, opioidUse, moudTaken)
}

#' Build the day-level opioid-use and medication data from the prompt file.
#'
#' Args:
#'   promptData (tibble): output of ReadPublicPromptData().
#'
#' Returns:
#'   tibble: one row per participant-day, with opioidUse and moudTaken.
BuildDayDrugUseData <- function(promptData) {
  promptData %>%
    SelectPromptType(PROMPT_TYPE_GENERAL) %>%
    SummarizeGeneralPromptDays() %>%
    JoinMorningNightDrugUse(
      morningData = SelectPromptType(promptData, PROMPT_TYPE_MORNING),
      nightData   = SelectPromptType(promptData, PROMPT_TYPE_NIGHT)
    ) %>%
    ScoreDayDrugUse()
}


################################################################################
##                                                                            ##
##                            EMA-SIDE AGGREGATION                            ##
##                                                                            ##
################################################################################

#' Summarize the EMA day-level data to one row per OUD participant.
#'
#' Args:
#'   dayData (data.frame): output of BuildDayDrugUseData().
#'   excludedParticipantIds (num): participants to drop.
#'
#' Returns:
#'   tibble: participant and the two EMA proportions.
SummarizeEmaDrugUse <- function(dayData, excludedParticipantIds) {
  dayData %>%
    dplyr::filter(group == OUD_GROUP,
                  participant %nin% excludedParticipantIds) %>%
    dplyr::summarize(
      .by = participant,
      emaMoudTaken = MeanOrNA(moudTaken),
      emaOpioidUse = MeanOrNA(opioidUse)
    )
}

#' Format the reported measures as mean (SD) strings, one row per measure.
BuildEmaSummaryTable <- function(participantData,
                                 measures = EMA_SUMMARY_MEASURES) {
  tibble::tibble(
    measure = names(measures),
    meanSd = vapply(measures,
                    function(column) FormatMeanSd(participantData[[column]]),
                    character(1), USE.NAMES = FALSE)
  )
}


################################################################################
##                                                                            ##
##                            CRAVING AGGREGATION                             ##
##                                                                            ##
################################################################################

#' Reduce one measure to a per-participant mean and share of high responses.
#'
#' Args:
#'   responseData (data.frame): one row per completed prompt, with
#'     participant.
#'   column (str): measure column to summarize.
#'   threshold (num): value a response must exceed to count as high.
#'
#' Returns:
#'   tibble: participant, participantMean, and propAboveThreshold, one row per
#'     participant with at least one observed response for `column`.
SummarizeParticipantResponses <- function(responseData, column,
                                      threshold = HIGH_RESPONSE_THRESHOLD) {
  responseData %>%
    dplyr::filter(!is.na(.data[[column]])) %>%
    dplyr::summarize(
      .by = participant,
      participantMean        = mean(.data[[column]]),
      propAboveThreshold = mean(.data[[column]] > threshold)
    )
}

#' Format an already-computed proportion as a percentage string.
#'
#' FormatPercent() renders the same way but derives the proportion itself by
#' matching a category, which does not apply to a continuous measure.
FormatProportionPercent <- function(proportion) {
  paste0(FormatNumber(100 * proportion), "%")
}

#' Format one measure's three reported summaries.
#'
#' Every summary weights participants equally: the mean (SD) is taken across
#' participant means, and the response share is the mean of the
#' per-participant shares rather than a pooled share, so participants with
#' more prompts do not dominate.
#'
#' Args:
#'   responseData (data.frame): one row per completed prompt.
#'   column (str): measure column.
#'   threshold (num): high-response cutoff.
#'
#' Returns:
#'   tibble: one row with meanSd, percentParticipantsAbove,
#'     percentResponsesAbove.
#'
#' Raises:
#'   Errors when no participant has an observed response for `column`.
BuildCravingRow <- function(responseData, column,
                            threshold = HIGH_RESPONSE_THRESHOLD) {
  participantSummary <- SummarizeParticipantResponses(responseData, column,
                                                      threshold)
  if (nrow(participantSummary) == 0) {
    stop("No observed responses for measure: ", column, call. = FALSE)
  }
  tibble::tibble(
    meanSd = FormatMeanSd(participantSummary$participantMean),
    percentParticipantsAbove = FormatProportionPercent(
      mean(participantSummary$participantMean > threshold)
    ),
    percentResponsesAbove = FormatProportionPercent(
      mean(participantSummary$propAboveThreshold)
    )
  )
}

#' Format the craving measures as one row per measure.
#'
#' Args:
#'   responseData (data.frame): one row per completed prompt.
#'   measures (chr): named label -> column map.
#'
#' Returns:
#'   tibble: measure, meanSd, percentParticipantsAbove, percentResponsesAbove.
BuildCravingTable <- function(responseData, measures = CRAVING_MEASURES) {
  rows <- lapply(measures,
                 function(column) BuildCravingRow(responseData, column))
  dplyr::bind_rows(rows) %>%
    tibble::add_column(measure = names(measures), .before = 1)
}
