################################################################################
##                                                                            ##
##                       EMA MOUD ADHERENCE AND DRUG USE                      ##
##                                                                            ##
##  For the OUD group, produces:                                              ##
##    - a printed mean (SD) of the EMA day-level opioid-use and medication    ##
##      (MOUD) adherence proportions                                          ##
##    - a printed summary of heroin/opioid urge ratings                       ##
##    - three models linking same-day MOUD adherence to drug use and to drug  ##
##      craving state probability                                             ##
##                                                                            ##
##  Reads the public prompt and demographics files and the Drug HMM results.  ##
##  Saves the three MOUD models to MOUD_RESULTS_FILE in results/models/.      ##
##                                                                            ##
################################################################################

library(here)

# Load shared resources (packages, %nin%, themes, conflict preferences).
source(here::here("src", "core", "main_code_resources.R"))
source(file.path(SRC_TABLES_DIR, "table_helpers.R"))
source(file.path(SRC_ANALYSIS_DIR, "drug_use_summaries.R"))


################################################################################
##                                                                            ##
##                                 CONSTANTS                                  ##
##                                                                            ##
################################################################################

# medicationDuration label for participants on a monthly injection
# (buprenorphine 100 mg or naltrexone; see
# demographics_clinical_table_wrangling.R).
INJECTION_MEDICATION <- "Long-acting"


################################################################################
##                                                                            ##
##                                 ANALYSIS                                   ##
##                                                                            ##
################################################################################

publicPromptDat      <- ReadPublicPromptData()
demographicsClinical <- ReadPublicDemographics()

# The EMA medication item asks whether medication was taken today, which is
# not meaningful for participants on a monthly injection.
injectionParticipantIds <- demographicsClinical %>%
  dplyr::filter(medicationDuration == INJECTION_MEDICATION) %>%
  dplyr::pull(participant)

dayDrugUseDat <- BuildDayDrugUseData(publicPromptDat)


################################################################################
##                                                                            ##
##                    EMA OPIOID USE AND MEDICATION ADHERENCE                 ##
##                                                                            ##
################################################################################

emaDrugDat <- SummarizeEmaDrugUse(dayDrugUseDat, injectionParticipantIds)

print(BuildEmaSummaryTable(emaDrugDat), n = Inf)


################################################################################
##                                                                            ##
##                            HEROIN CRAVING                                  ##
##                                                                            ##
################################################################################

cravingDat <- publicPromptDat %>%
  SelectPromptType(PROMPT_TYPE_GENERAL) %>%
  dplyr::filter(group == OUD_GROUP,
                responseType == SUBMISSION_RESPONSE_TYPE)

print(BuildCravingTable(cravingDat), n = Inf)


################################################################################
##                                                                            ##
##                          MOUD COVARIATION AND SUCH                         ##
##                                                                            ##
################################################################################

load(DRUG_HMM_RESULTS_PATH)

# The drug HMM's regression data with each day's medication report, without
# the non-heroin users and the participants on a monthly injection.
moudModelDat <- drugOudHmmFinalDat %>%
  dplyr::filter(
    participant %nin% c(NON_HEROIN_USER_IDS, injectionParticipantIds)
  ) %>%
  dplyr::left_join(
    dayDrugUseDat %>%
      dplyr::select(participant, emaDay, moudTaken) %>%
      dplyr::mutate(moudTaken = factor(moudTaken, levels = c(0, 1))),
    by = c("participant", "emaDay"), relationship = "many-to-one"
  )

useMoudModel <- lme4::glmer(
  opioidUse ~ moudTaken + (1 | participant),
  family = stats::binomial(link = "logit"),
  data = moudModelDat,
  control = DrugUseGlmerControl()
)

summary(useMoudModel)

drugStateMoudModel <- lmerTest::lmer(
  pCraving ~ moudTaken + (1 | participant),
  data = moudModelDat,
  REML = FALSE,
  control = lme4::lmerControl(optimizer = "bobyqa")
)

summary(drugStateMoudModel)

useDrugStateMoudModel <- lme4::glmer(
  opioidUse ~ pCraving * moudTaken + (1 | participant),
  family = stats::binomial(link = "logit"),
  data = moudModelDat,
  control = DrugUseGlmerControl()
)

summary(useDrugStateMoudModel)


save(
  useMoudModel,
  drugStateMoudModel,
  useDrugStateMoudModel,
  file = MOUD_RESULTS_PATH
)
