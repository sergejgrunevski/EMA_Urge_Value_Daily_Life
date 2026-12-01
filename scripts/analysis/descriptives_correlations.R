################################################################################
##                                                                            ##
##                  EMA DESCRIPTIVES AND FIRST RESULTS                        ##
##                                                                            ##
##  Reads the public prompt and WTP files and produces:                       ##
##    - participant counts by data source                                     ##
##    - prompt-completion compliance metrics (min-1, all-5, total %, obs.     ##
##      period) and Wilcoxon comparisons between groups, each with a rank-    ##
##      biserial r and its 95% CI                                             ##
##    - urge mean / SD random-intercept mixed models (good within x group     ##
##      between), each reporting partial eta squared per term with a          ##
##      one-sided 95% noncentral-F interval, and pairwise emmeans contrasts   ##
##      carrying Holm-adjusted p and, for the difference and its Cohen's d,   ##
##      an analytic 95% interval                                              ##
##    - urge correlation matrices (person-level Spearman + repeated-          ##
##      measures), each cell carrying an analytic 95% CI                      ##
##                                                                            ##
##  Saves the results-of-record into the outputs RDATA bundle.                ##
##                                                                            ##
################################################################################

library(here)

# Load shared resources (packages, %nin%, themes, conflict preferences).
source(here::here("src", "core", "main_code_resources.R"))
# Group comparisons (CompareGroups, FormatComparison).
source(file.path(SRC_TABLES_DIR, "table_helpers.R"))
source(file.path(SRC_ANALYSIS_DIR, "compliance.R"))
source(file.path(SRC_ANALYSIS_DIR, "good_by_group_models.R"))
source(file.path(SRC_ANALYSIS_DIR, "urge_correlations.R"))


################################################################################
##                                                                            ##
##                                 CONSTANTS                                  ##
##                                                                            ##
################################################################################

# The full study window. The EMA sampling design sends, per day:
# 1 morning prompt + 3 general prompts + 1 WTP prompt + 1 night prompt = 6.
EMA_DAYS <- 28
PROMPTS_PER_DAY <- 1 + 3 + 1 + 1

# Three goods are presented in each WTP prompt across five quantities.
URGE_GOOD_LEVELS <- c("Sweet", "Savory", "Heroin")
SD_GOOD_LEVELS   <- c("Heroin", "Sweet", "Savory")

# Test behind the compliance comparisons: per-participant day counts and
# percentages are bounded and skewed, so the rank-sum test rather than t.
COMPLIANCE_COMPARISON_TYPE <- "wilcox"

# Output bundle path for results of record.
RESULTS_OUTPUT_FILE <- file.path(RESULTS_MODELS_DIR, FIRST_RESULTS_FILE)

# Participant-centered columns backing the repeated-measures correlations,
# keyed by the domain names used in CORR_CELLS.
URGE_REPEATED_COLS <- c(
  Drug   = "centPromptUrgeHeroin",
  Sweet  = "centPromptUrgeSweet",
  Savory = "centPromptUrgeSavory"
)


################################################################################
##                                                                            ##
##                                  ANALYSIS                                  ##
##                                                                            ##
################################################################################

publicPromptDat <- ReadPublicPromptData()
promptLevelDat  <- SelectPromptType(publicPromptDat, PROMPT_TYPE_GENERAL)
morningDat      <- SelectPromptType(publicPromptDat, PROMPT_TYPE_MORNING)
nightDat        <- SelectPromptType(publicPromptDat, PROMPT_TYPE_NIGHT)
wtpDat          <- ReadPublicWtpData()


################################################################################
##                                                                            ##
##                           DESCRIPTIVES: COUNTS                             ##
##                                                                            ##
################################################################################

# Participant lookup keyed by data source, used to filter the daily compliance
# tables to participants who showed up in either the prompt-level or WTP data.
participantCountDat <- BuildParticipantCountTable(promptLevelDat, wtpDat,
                                                  morningDat, nightDat)

# Total participants per group.
print(participantCountDat %>%  dplyr::count(group))


################################################################################
##                                                                            ##
##                          DESCRIPTIVES: PROMPT COMPLETION                   ##
##                                                                            ##
################################################################################

# Days with at least one general urge prompt per participant.
urgeComplianceDat <- promptLevelDat %>%
  dplyr::filter(
    responseType == SUBMISSION_RESPONSE_TYPE,
    !is.na(promptUrgeHeroin),
    !is.na(promptUrgeSweet),
    !is.na(promptUrgeSavory)
  ) %>%
  dplyr::summarize(
    nPrompt = dplyr::n(),
    .by = c(participant, emaDay)
  ) %>%
  dplyr::mutate(
    minOnePrompt = dplyr::case_when(nPrompt >= 1 ~ 1, TRUE ~ 0)
  ) %>%
  dplyr::summarize(
    num = sum(minOnePrompt, na.rm = TRUE),
    .by = c(participant)
  )

# Total person-days with at least one urge prompt completed.
print(sum(urgeComplianceDat$num, na.rm = TRUE))

# Days with at least one urge prompt AND a WTP prompt.
urgeValueComplianceDat <- promptLevelDat %>%
  dplyr::filter(
    responseType == SUBMISSION_RESPONSE_TYPE,
    !is.na(promptUrgeHeroin),
    !is.na(promptUrgeSweet),
    !is.na(promptUrgeSavory)
  ) %>%
  dplyr::summarize(
    nPrompt = dplyr::n(),
    .by = c(participant, emaDay)
  ) %>%
  dplyr::full_join(
    wtpDat %>%
      dplyr::filter(responseType == SUBMISSION_RESPONSE_TYPE) %>%
      dplyr::select(participant, group, emaDay) %>%
      dplyr::distinct() %>%
      dplyr::summarize(
        nWtp = dplyr::n(),
        .by = c(participant, emaDay)
      ),
    by = c("participant", "emaDay")
  ) %>%
  dplyr::mutate(
    minOnePrompt = dplyr::case_when(
      nPrompt >= 1 & nWtp == 1 ~ 1,
      TRUE ~ 0
    )
  ) %>%
  dplyr::summarize(
    num = sum(minOnePrompt, na.rm = TRUE),
    .by = c(participant)
  )

print(sum(urgeValueComplianceDat$num, na.rm = TRUE))

# Daily prompt counts table is the shared backbone of the next three
# compliance metrics.
dailyPromptCountDat <- BuildDailyPromptCountTable(
  promptLevelDat, wtpDat, morningDat, nightDat, participantCountDat
)

# At least one prompt of any kind per (participant, day).
minOnePromptComplianceDat <- dailyPromptCountDat %>%
  dplyr::mutate(
    minOnePrompt = dplyr::case_when(
      nMorning == 1 | nPrompt >= 1 | nWtp == 1 | nNight == 1 ~ 1,
      TRUE ~ 0
    )
  ) %>%
  dplyr::summarize(
    num = sum(minOnePrompt, na.rm = TRUE),
    .by = c(participant, group)
  )

sum(minOnePromptComplianceDat$num)

print(
  minOnePromptComplianceDat %>%
    dplyr::summarize(
      meanNum = mean(num, na.rm = TRUE),
      sdNum   = stats::sd(num, na.rm = TRUE),
      .by = group
    )
)
print(FormatComparison(CompareGroups(
  minOnePromptComplianceDat, "num", COMPLIANCE_COMPARISON_TYPE,
  ciLevel = CONFIDENCE_LEVEL
)))

# All five prompt types completed (morning + 3 general + WTP + night).
allPromptComplianceDat <- dailyPromptCountDat %>%
  dplyr::mutate(
    allPrompts = dplyr::case_when(
      nMorning == 1 & nPrompt >= 3 & nWtp == 1 & nNight == 1 ~ 1,
      TRUE ~ 0
    )
  ) %>%
  dplyr::summarize(
    num = sum(allPrompts, na.rm = TRUE),
    .by = c(participant, group)
  )

print(
  allPromptComplianceDat %>%
    dplyr::summarize(
      meanNum = mean(num, na.rm = TRUE),
      sdNum   = stats::sd(num, na.rm = TRUE),
      .by = group
    )
)
print(FormatComparison(CompareGroups(
  allPromptComplianceDat, "num", COMPLIANCE_COMPARISON_TYPE,
  ciLevel = CONFIDENCE_LEVEL
)))

# Total compliance proportion across the full study period (cap nPrompt at 3
# because the platform sometimes sent more than three general prompts per day).
totalPromptComplianceDat <- dailyPromptCountDat %>%
  dplyr::mutate(
    nPrompt = dplyr::case_when(nPrompt > 3 ~ 3, TRUE ~ nPrompt)
  ) %>%
  dplyr::summarize(
    totalPrompts = 100 * sum(c(nMorning, nPrompt, nWtp, nNight), na.rm = TRUE) /
      (EMA_DAYS * PROMPTS_PER_DAY),
    .by = c(participant, group)
  )

print(
  totalPromptComplianceDat %>%
    dplyr::summarize(
      meanNum = mean(totalPrompts, na.rm = TRUE),
      sdNum   = stats::sd(totalPrompts, na.rm = TRUE),
      .by = group
    )
)
print(FormatComparison(CompareGroups(
  totalPromptComplianceDat, "totalPrompts", COMPLIANCE_COMPARISON_TYPE,
  ciLevel = CONFIDENCE_LEVEL
)))

# Observation period: span (days) between first and last day with any prompt.
observationDat <- dailyPromptCountDat %>%
  dplyr::arrange(participant, emaDay) %>%
  dplyr::summarize(
    firstDay = min(emaDay),
    lastDay  = max(emaDay),
    observationPeriod = lastDay - firstDay + 1,
    .by = c(participant, group)
  )

print(
  observationDat %>%
    dplyr::summarize(
      num   = mean(observationPeriod, na.rm = TRUE),
      sdNum = stats::sd(observationPeriod, na.rm = TRUE),
      .by = group
    )
)
print(FormatComparison(CompareGroups(
  observationDat, "observationPeriod", COMPLIANCE_COMPARISON_TYPE,
  ciLevel = CONFIDENCE_LEVEL
)))


################################################################################
##                                                                            ##
##                FIRST RESULTS: MEAN AND VARIABILITY COMPARISONS             ##
##                                                                            ##
################################################################################

# --- Urge means by good x group -----------------------------------------------

urgeLmmDat <- promptLevelDat %>%
  dplyr::select(participant, group, meanPromptUrgeHeroin,
                meanPromptUrgeSweet, meanPromptUrgeSavory) %>%
  dplyr::distinct() %>%
  tidyr::pivot_longer(
    cols = meanPromptUrgeHeroin:meanPromptUrgeSavory,
    names_to = "good", values_to = "meanPromptUrge"
  ) %>%
  dplyr::mutate(
    good = gsub("meanPromptUrge", "", good),
    good = factor(good, levels = URGE_GOOD_LEVELS)
  )

urgeLmm <- RunGoodByGroupLmm(urgeLmmDat, "meanPromptUrge")
urgeComp           <- urgeLmm$model
urgeEffectSizeDat  <- urgeLmm$effectSizes
urgeContrastDat    <- urgeLmm$contrasts

# --- Urge SDs by good x group -------------------------------------------------

sdevDat <- promptLevelDat %>%
  dplyr::select(participant, group,
                promptUrgeHeroin, promptUrgeSweet, promptUrgeSavory) %>%
  dplyr::summarize(
    sDevHeroin = stats::sd(promptUrgeHeroin, na.rm = TRUE),
    sDevSweet  = stats::sd(promptUrgeSweet,  na.rm = TRUE),
    sDevSavory = stats::sd(promptUrgeSavory, na.rm = TRUE),
    .by = c(participant, group)
  ) %>%
  dplyr::filter(!is.na(sDevHeroin)) %>%
  tidyr::pivot_longer(
    cols = sDevHeroin:sDevSavory,
    names_to = "good", values_to = "sDev"
  ) %>%
  dplyr::mutate(
    good = gsub("sDev", "", good),
    good = factor(good, levels = SD_GOOD_LEVELS)
  )

sdUrgeLmm <- RunGoodByGroupLmm(sdevDat, "sDev")
sdUrgeComp          <- sdUrgeLmm$model
sdUrgeEffectSizeDat <- sdUrgeLmm$effectSizes
sdUrgeContrastDat   <- sdUrgeLmm$contrasts


################################################################################
##                                                                            ##
##                       FIRST RESULTS: COVARIATION TESTS                     ##
##                                                                            ##
################################################################################

# --- Correlate inputs ---------------------------------------------------------

# Wide participant-level urge means used as input to cor().
urgeWideDat <- promptLevelDat %>%
  dplyr::select(participant, group,
                meanPromptUrgeHeroin, meanPromptUrgeSweet, meanPromptUrgeSavory) %>%
  dplyr::distinct() %>%
  dplyr::rename(
    Drug   = meanPromptUrgeHeroin,
    Sweet  = meanPromptUrgeSweet,
    Savory = meanPromptUrgeSavory
  )

# --- Urge: Spearman + repeated-measures correlation matrices ------------------

urgeCorrMats <- BuildCorrelationMatrices(
  wideData     = urgeWideDat,
  repeatedData = promptLevelDat,
  repeatedCols = URGE_REPEATED_COLS
)
urgeSpearmanCorrMat <- urgeCorrMats$spearman
urgeRepeatedCorrMat <- urgeCorrMats$repeated

# --- Reported correlations ----------------------------------------------------

covariationDat <- dplyr::bind_rows(
  SummarizeCorrelationMatrix(urgeSpearmanCorrMat, "Urge", "Spearman"),
  SummarizeCorrelationMatrix(urgeRepeatedCorrMat, "Urge", "Repeated measures")
)

print(covariationDat)


################################################################################
##                                                                            ##
##                                   SAVE                                     ##
##                                                                            ##
################################################################################

if (!dir.exists(dirname(RESULTS_OUTPUT_FILE))) {
  dir.create(dirname(RESULTS_OUTPUT_FILE), recursive = TRUE)
}

save(
  participantCountDat,
  urgeComp, sdUrgeComp,
  urgeEffectSizeDat, urgeContrastDat,
  sdUrgeEffectSizeDat, sdUrgeContrastDat,
  urgeSpearmanCorrMat, urgeRepeatedCorrMat,
  covariationDat,
  file = RESULTS_OUTPUT_FILE
)
