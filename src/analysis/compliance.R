################################################################################
##                                                                            ##
##                          PROMPT COMPLIANCE TABLES                          ##
##                                                                            ##
##  Per-participant and per-day prompt counts behind the compliance metrics   ##
##  in descriptives_correlations.R.                                           ##
##                                                                            ##
################################################################################

#' Build the per-data-source unique-participant lookup used to filter the daily
#' compliance tables to participants who appear at the prompt or WTP level.
#'
#' Args:
#'   promptData, wtpData, morningData, nightData (tibble): the four
#'     EMA data sets, each with participant and group columns.
#'
#' Returns:
#'   tibble: participant, group, type (one of "promptLevel", "wtpLevel",
#'     "morningLevel", "nightLevel"). Rows duplicate by data source.
BuildParticipantCountTable <- function(promptData, wtpData, morningData,
                                       nightData) {
  DistinctParticipantsOfType <- function(data, typeLabel) {
    data %>%
      dplyr::select(participant, group) %>%
      dplyr::distinct() %>%
      dplyr::mutate(type = typeLabel)
  }
  promptParticipants  <- DistinctParticipantsOfType(promptData,  "promptLevel")
  wtpParticipants     <- DistinctParticipantsOfType(wtpData,     "wtpLevel")
  morningParticipants <- DistinctParticipantsOfType(morningData, "morningLevel")
  nightParticipants   <- DistinctParticipantsOfType(nightData,   "nightLevel")

  promptParticipants %>%
    dplyr::full_join(wtpParticipants,     by = c("participant", "group")) %>%
    dplyr::full_join(morningParticipants, by = c("participant", "group")) %>%
    dplyr::full_join(nightParticipants,   by = c("participant", "group"))
}

#' Build a per (participant, day) table with prompt counts from each data
#' source, restricted to participants/days that appear in either the
#' prompt-level or WTP data. This is the shared backbone of every
#' "compliance" metric below.
#'
#' Returns:
#'   tibble: participant, group, emaDay, nMorning, nPrompt, nWtp,
#'     nNight (NA where the participant didn't respond to that source that day).
BuildDailyPromptCountTable <- function(promptData, wtpData,
                                       morningData, nightData,
                                       participantCounts) {
  CountSubmissionsPerDay <- function(data, countCol) {
    data %>%
      dplyr::filter(responseType == SUBMISSION_RESPONSE_TYPE) %>%
      dplyr::summarize(
        "{countCol}" := dplyr::n(),
        .by = c(participant, group, emaDay)
      )
  }
  morningCounts <- CountSubmissionsPerDay(morningData, "nMorning")
  promptCounts  <- CountSubmissionsPerDay(promptData,  "nPrompt")
  # WTP counts a single distinct prompt per day rather than n() over all rows
  # because of the long-format WTP layout (multiple goods per prompt).
  wtpCounts <- wtpData %>%
    dplyr::filter(responseType == SUBMISSION_RESPONSE_TYPE) %>%
    dplyr::select(participant, group, emaDay) %>%
    dplyr::distinct() %>%
    dplyr::summarize(
      nWtp = dplyr::n(),
      .by = c(participant, group, emaDay)
    )
  nightCounts <- CountSubmissionsPerDay(nightData, "nNight")

  morningCounts %>%
    dplyr::full_join(promptCounts, by = c("participant", "group", "emaDay")) %>%
    dplyr::full_join(wtpCounts,    by = c("participant", "group", "emaDay")) %>%
    dplyr::full_join(nightCounts,  by = c("participant", "group", "emaDay")) %>%
    dplyr::left_join(participantCounts, by = c("participant", "group"),
                     relationship = "many-to-many") %>%
    dplyr::filter(type.x == "promptLevel" | type.y == "wtpLevel")
}
