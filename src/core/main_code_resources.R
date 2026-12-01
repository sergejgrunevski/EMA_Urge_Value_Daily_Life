################################################################################
##                                                                            ##
##                            MAIN CODE                                       ##
##                                                                            ##
##  Project-wide setup: package loads, custom ggplot theme, and a couple of   ##
##  tiny utility helpers shared across every analysis script.                 ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                              SETUP                                         ##
##                                                                            ##
################################################################################

# Set seed for reproducibility. Value is arbitrary; what matters is that it's
# the same across runs.
set.seed(9873145)

# Negation of `%in%`.
`%nin%` <- Negate(`%in%`)

# Penalize scientific notation in printed output (it's still used in formatted
# tables via insight::format_p where appropriate).
options(scipen = 999)


################################################################################
##                                                                            ##
##                         PACKAGE LOADS                                      ##
##                                                                            ##
##  `tidyverse` already attaches dplyr, purrr, tibble, tidyr, readr, forcats, ##
##  ggplot2, and lubridate. They aren't loaded a second time below.           ##
##                                                                            ##
################################################################################

library(conflicted)     # package conflict resolution
library(tidyverse)      # data wrangling, plotting (attaches dplyr, ggplot2, etc.)
library(readxl)         # read in Excel files
library(reshape2)       # data reshaping (legacy melt/dcast)
library(scales)         # rescaling variables
library(janitor)        # clean up column names
library(ggpubr)         # additional plotting
library(ggforce)        # ellipse plotting
library(lme4)           # mixed modeling
library(lmerTest)       # Satterthwaite p-values
library(emmeans)        # model predictions
library(rmcorr)         # repeated-measures correlation
library(rempsyc)        # APA tables
library(flextable)      # tables
library(pbmcapply)      # parallel processing
library(mHMMbayes)      # hidden Markov models
library(parallel)
library(depmixS4)       # hidden Markov models
library(markovchain)    # Markov parameters
library(coda)           # MCMC diagnostics
library(bayestestR)     # Bayes HDI


################################################################################
##                                                                            ##
##                         PALETTES AND THEMES                                ##
##                                                                            ##
################################################################################

# Colorblind-friendly palette (Wong 2011).
CBB_PALETTE <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442",
                 "#0072B2", "#D55E00", "#CC79A7", "#999999")

#' Custom ggplot theme used throughout the manuscript figures.
#'
#' Returns:
#'   ggplot2::theme: layered on top of `theme_classic()` or similar in
#'   individual figure-building helpers.
CustomTheme <- function() {
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(face = "plain", size = 32,
      margin = ggplot2::margin(b = 5, t = 5)),
    axis.text.x  = ggplot2::element_text(size = 32, color = "black",
                                         hjust = 0.40,
      margin = ggplot2::margin(t = 3)),
    axis.title.y = ggplot2::element_text(face = "plain", angle = 90,
                                         size = 32,
      margin = ggplot2::margin(l = 5, r = 5)),
    axis.text.y  = ggplot2::element_text(size = 32, color = "black",
                                         vjust = 0.45,
      margin = ggplot2::margin(r = 3)),
    axis.line = ggplot2::element_line(color = "black", linewidth = 0),
    axis.ticks.length = ggplot2::unit(5, "pt"),
    plot.title = ggplot2::element_text(color = "black", size = 32,
                                       face = "plain",
      margin = ggplot2::margin(b = 10, t = 10), hjust = 0.5),
    strip.text.x = ggplot2::element_text(face = "plain", size = 32,
      margin = ggplot2::margin(t = 10, b = 10, unit = "pt")),
    strip.background = ggplot2::element_blank(),
    legend.position = "right",
    legend.text  = ggplot2::element_text(size = 32, face = "plain",
      margin = ggplot2::margin(t = 5, b = 5, r = 0, l = 0, unit = "pt")),
    legend.spacing.y = ggplot2::unit(10, "pt"),
    legend.key.width = ggplot2::unit(37, "pt"),
    legend.key.height = ggplot2::unit(10, "pt"),
    legend.background = ggplot2::element_rect(color = NA),
    legend.title = ggplot2::element_text(size = 20, face = "plain"),
    panel.background = ggplot2::element_blank(),
    panel.border = ggplot2::element_rect(fill = NA, color = "black",
                                         linewidth = 1),
    panel.spacing = ggplot2::unit(1, "lines"),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(t = 30, b = 30, r = 30, l = 50)
  )
}


################################################################################
##                                                                            ##
##                         DRUG-USE GLMER SETTINGS                            ##
##                                                                            ##
################################################################################

# Optimizer settings for every drug-use glmer (the HMM cells and the MOUD
# models). The PIRLS tolerance is tighter than glmer's default (1e-7) and
# bobyqa gets a larger evaluation budget so the fit lands on the true optimum;
# a loose optimum makes profiling report a new, lower deviance and aborts the
# profile-likelihood intervals in the coefficient tables.
DRUG_USE_TOL_PWRSS     <- 1e-10
DRUG_USE_MAX_FUN_EVALS <- 1e5

#' Optimizer control for the drug-use glmers.
#'
#' Returns:
#'   glmerControl: bobyqa with DRUG_USE_TOL_PWRSS and DRUG_USE_MAX_FUN_EVALS.
DrugUseGlmerControl <- function() {
  lme4::glmerControl(
    optimizer = "bobyqa",
    tolPwrss  = DRUG_USE_TOL_PWRSS,
    optCtrl   = list(maxfun = DRUG_USE_MAX_FUN_EVALS)
  )
}


################################################################################
##                                                                            ##
##                       CORRELATION HELPERS                                  ##
##                                                                            ##
################################################################################

#' Pearson p-value for two columns of a data frame, restricted to a group.
#'
#' Args:
#'   data (data.frame): wide-format data with `group` and the two named cols.
#'   var1, var2 (str): column names to correlate.
#'   groupValue (str): value of `group` to filter to.
#'
#' Returns:
#'   numeric: the p-value from cor.test on the filtered subset.
PearsonP <- function(data, var1, var2, groupValue) {
  stats::cor.test(
    data[[var1]][data$group == groupValue],
    data[[var2]][data$group == groupValue],
    method = "pearson"
  )$p.value
}

#' Repeated-measures correlation between two long-format columns,
#' restricted to a group.
#'
#' Args:
#'   data (data.frame): long-format data including `participant`, `group`,
#'     and the two named columns.
#'   x, y (str): column names to correlate (passed via NSE).
#'   groupValue (str): value of `group` to filter to.
#'   ciLevel (num): confidence level for that interval, e.g. 0.95.
#'
#' Returns:
#'   rmc: an rmcorr::rmcorr() result object, its `CI` element the analytic
#'     Fisher-z interval.
RepeatedR <- function(data, x, y, groupValue, ciLevel) {
  filtered <- data %>% dplyr::filter(group == groupValue)
  do.call(
    rmcorr::rmcorr,
    list(
      participant = quote(participant),
      measure1    = as.name(x),
      measure2    = as.name(y),
      dataset     = filtered,
      CIs         = "analytic",
      CI.level    = ciLevel
    )
  )
}


################################################################################
##                                                                            ##
##                       PROJECT PATHS                                        ##
##                                                                            ##
##  All path-root constants live here so that any future re-organization of   ##
##  the directory tree is a one-file edit. Consumers reference                ##
##  e.g. `file.path(DATA_PROCESSED_DIR, PROCESSED_DATA_FILE)` rather          ##
##  than calling `here::here(...)` directly.                                  ##
##                                                                            ##
################################################################################

# Source directories -----------------------------------------------------------
SRC_CORE_DIR    <- here::here("src", "core")
SRC_FIGURES_DIR <- here::here("src", "figures")
SRC_TABLES_DIR  <- here::here("src", "tables")
SRC_HMM_DIR     <- here::here("src", "hmm")
SRC_ANALYSIS_DIR <- here::here("src", "analysis")

# Data directories -------------------------------------------------------------
DATA_DIR              <- here::here("data")
DATA_RAW_DIR          <- here::here("data", "raw")
DATA_PROCESSED_DIR    <- here::here("data", "processed")
DATA_PUBLIC_DIR       <- here::here("data", "public")

# Results directories ----------------------------------------------------------
# RESULTS_MONTE_CARLO_DIR holds the fitted-chain .rds files the analysis
# scripts write; RESULTS_SIMULATION_DIR holds the per-replicate bundles from
# the Monte Carlo simulation. The names are close, so check which one a
# consumer actually wants.
RESULTS_MODELS_DIR       <- here::here("results", "models")
RESULTS_PPC_DIR          <- here::here("results", "ppc")
RESULTS_MONTE_CARLO_DIR  <- here::here("results", "monte_carlo")
RESULTS_SIMULATION_DIR   <- here::here("results", "simulation")
RESULTS_FIGURES_DIR      <- here::here("results", "figures")
RESULTS_TABLES_DIR       <- here::here("results", "tables")

# Test directories -------------------------------------------------------------
TESTS_DIR <- here::here("tests", "testthat")


################################################################################
##                                                                            ##
##                       PROCESSED / RESULTS FILENAMES                        ##
##                                                                            ##
##  Single canonical filenames for the .RDATA bundles produced by the         ##
##  pipeline. Version history lives in git, not in filenames.                 ##
##                                                                            ##
################################################################################

PROCESSED_DATA_FILE        <- "data.RDATA"
DEMOGRAPHICS_CLINICAL_FILE <- "demographics_clinical_processed.rds"
FIRST_RESULTS_FILE         <- "first_results.RDATA"
VALUE_MODELS_FILE          <- "value_models.RDATA"
DRUG_HMM_RESULTS_FILE      <- "drug_hmm_results.RDATA"
SWEET_HMM_RESULTS_FILE     <- "sweet_hmm_results.RDATA"
SAVORY_HMM_RESULTS_FILE    <- "savory_hmm_results.RDATA"
DRUG_HMM_PPC_FILE          <- "drug_hmm_two_state_ppc.RDATA"
DRUG_HMM_VALIDATION_FILE   <- "drug_hmm_validation.RDATA"
MOUD_RESULTS_FILE          <- "moud_results.RDATA"
PUBLIC_PROMPT_DATA_FILE    <- "prompt_data.csv"
PUBLIC_WTP_DATA_FILE       <- "wtp_data.csv"
PUBLIC_DEMOGRAPHICS_FILE   <- "demographics_clinical.csv"

# Convenience full paths for the most-loaded files. Consumers can either
# reference these directly or build their own with file.path().
PROCESSED_DATA_PATH        <- file.path(DATA_PROCESSED_DIR, PROCESSED_DATA_FILE)
DEMOGRAPHICS_CLINICAL_PATH <- file.path(DATA_PROCESSED_DIR, DEMOGRAPHICS_CLINICAL_FILE)
FIRST_RESULTS_PATH         <- file.path(RESULTS_MODELS_DIR, FIRST_RESULTS_FILE)
VALUE_MODELS_PATH          <- file.path(RESULTS_MODELS_DIR, VALUE_MODELS_FILE)
DRUG_HMM_RESULTS_PATH      <- file.path(RESULTS_MODELS_DIR, DRUG_HMM_RESULTS_FILE)
SWEET_HMM_RESULTS_PATH     <- file.path(RESULTS_MODELS_DIR, SWEET_HMM_RESULTS_FILE)
SAVORY_HMM_RESULTS_PATH    <- file.path(RESULTS_MODELS_DIR, SAVORY_HMM_RESULTS_FILE)
DRUG_HMM_PPC_PATH          <- file.path(RESULTS_PPC_DIR,    DRUG_HMM_PPC_FILE)
MOUD_RESULTS_PATH          <- file.path(RESULTS_MODELS_DIR, MOUD_RESULTS_FILE)
PUBLIC_PROMPT_DATA_PATH    <- file.path(DATA_PUBLIC_DIR, PUBLIC_PROMPT_DATA_FILE)
PUBLIC_WTP_DATA_PATH       <- file.path(DATA_PUBLIC_DIR, PUBLIC_WTP_DATA_FILE)
PUBLIC_DEMOGRAPHICS_PATH   <- file.path(DATA_PUBLIC_DIR, PUBLIC_DEMOGRAPHICS_FILE)


################################################################################
##                                                                            ##
##                       PUBLIC DATA                                          ##
##                                                                            ##
##  The analyses read the three de-identified CSVs that                       ##
##  public_data_export.R writes. The column lists below define those          ##
##  files, so the export and the readers cannot drift apart.                  ##
##                                                                            ##
################################################################################

# Labels for the `promptType` column, and their within-day order for sorting.
PROMPT_TYPE_MORNING <- "morning"
PROMPT_TYPE_GENERAL <- "general"
PROMPT_TYPE_NIGHT   <- "night"
PROMPT_TYPE_ORDER   <- c(PROMPT_TYPE_MORNING, PROMPT_TYPE_GENERAL,
                         PROMPT_TYPE_NIGHT)

# Kept on every row. Calendar dates and clock times are dropped to
# de-identify the data; `emaDay` orders days within a participant instead.
PUBLIC_KEY_COLUMNS <- c("participant", "group", "emaDay", "responseType")

# The six drug-cue items sum to `promptCueExposure`. `context` holds every
# activity a participant ticked, joined by commas.
PUBLIC_CUE_ITEM_COLUMNS <- c(
  "cueSawOpioids", "cueOfferedOpioids", "cueTemptedToUseOpioids",
  "cueHandledOver10InCash", "cueCuriousWhatWouldHappenIfUsedOpioids",
  "cueWithUsePartner"
)

PUBLIC_GENERAL_PROMPT_COLUMNS <- c(
  "promptNumber",
  "promptUrgeHeroin", "promptUrgeSweet", "promptUrgeSavory",
  "meanPromptUrgeHeroin", "meanPromptUrgeSweet", "meanPromptUrgeSavory",
  "centPromptUrgeHeroin", "centPromptUrgeSweet", "centPromptUrgeSavory",
  "promptCueExposure", "meanPromptCueExposure", "centPromptCueExposure",
  PUBLIC_CUE_ITEM_COLUMNS,
  "context",
  "genPromptOpioidUse", "genPromptOtherDrugUse"
)

PUBLIC_MORNING_PROMPT_COLUMNS <- c("morningPromptOpioidUse",
                                   "morningPromptOtherDrugUse")

PUBLIC_NIGHT_PROMPT_COLUMNS <- c("nightPromptOpioidUse",
                                 "nightPromptOtherDrugUse", "moudTaken")

PUBLIC_PROMPT_TYPE_COLUMNS <- list(
  morning = PUBLIC_MORNING_PROMPT_COLUMNS,
  general = PUBLIC_GENERAL_PROMPT_COLUMNS,
  night   = PUBLIC_NIGHT_PROMPT_COLUMNS
)

# Raw paired urges and cue exposure are omitted: each equals its `mean*`
# plus `cent*` column, and the analyses use only those two.
PUBLIC_WTP_COLUMNS <- c(
  "good", "quant", "value",
  "meanPromptUrgeHeroin", "meanPromptUrgeSweet", "meanPromptUrgeSavory",
  "centPromptUrgeHeroin", "centPromptUrgeSweet", "centPromptUrgeSavory",
  "meanPromptCueExposure", "centPromptCueExposure",
  "opioidUse", "otherDrugUse", "moudTaken"
)

# Text columns of each file; every other column is numeric. `group` is read
# separately, as a factor.
PUBLIC_PROMPT_TEXT_COLUMNS <- c("promptType", "responseType", "context")
PUBLIC_WTP_TEXT_COLUMNS    <- c("responseType", "good")
PUBLIC_DEMOGRAPHICS_TEXT_COLUMNS <- c(
  "gender", "ethnicity", "race", "education", "medication",
  "medicationDuration"
)

# Group labels, as stored in the `group` column.
OUD_GROUP     <- "OUD"
CONTROL_GROUP <- "CONTROL"

# CONTROL first, as in the processed data: the urge models' simple coding and
# the direction of the emmeans group contrasts follow this order.
GROUP_FACTOR_LEVELS <- c(CONTROL_GROUP, OUD_GROUP)

# `responseType` of a prompt the participant completed.
SUBMISSION_RESPONSE_TYPE <- "Submission"

# Anonymized IDs of the two OUD participants who never used heroin. Their
# heroin willingness-to-pay responses are uninformative, so every
# heroin-value analysis drops them.
NON_HEROIN_USER_IDS <- c(303, 572)

#' Read one public CSV with every column's type fixed in advance.
#'
#' readr would otherwise guess types from the first rows, and a column that
#' happens to be empty there is read as logical, turning its later values
#' into NA.
#'
#' Args:
#'   path (str): Path to the CSV.
#'   textColumns (chr): Columns to read as character.
#'
#' Returns:
#'   tibble: The file, `group` as a factor with GROUP_FACTOR_LEVELS and
#'     every column not in `textColumns` as double.
#'
#' Raises:
#'   Errors if any value fails to parse, including a group label outside
#'     GROUP_FACTOR_LEVELS.
ReadPublicCsv <- function(path, textColumns) {
  textTypes <- rep(list(readr::col_character()), length(textColumns))
  names(textTypes) <- textColumns
  columnTypes <- do.call(readr::cols, c(
    list(group = readr::col_factor(levels = GROUP_FACTOR_LEVELS)),
    textTypes,
    list(.default = readr::col_double())
  ))

  publicData <- readr::read_csv(path, col_types = columnTypes)
  parseProblems <- readr::problems(publicData)
  if (nrow(parseProblems) > 0) {
    stop(nrow(parseProblems), " values in ", path, " failed to parse; ",
         "inspect them with readr::problems().", call. = FALSE)
  }
  publicData
}

#' Read the public prompt file (morning, general, and night prompts stacked).
ReadPublicPromptData <- function(path = PUBLIC_PROMPT_DATA_PATH) {
  ReadPublicCsv(path, PUBLIC_PROMPT_TEXT_COLUMNS)
}

#' Read the public willingness-to-pay (WTP) file.
ReadPublicWtpData <- function(path = PUBLIC_WTP_DATA_PATH) {
  ReadPublicCsv(path, PUBLIC_WTP_TEXT_COLUMNS)
}

#' Read the public demographics and clinical file.
ReadPublicDemographics <- function(path = PUBLIC_DEMOGRAPHICS_PATH) {
  ReadPublicCsv(path, PUBLIC_DEMOGRAPHICS_TEXT_COLUMNS)
}

#' Keep one prompt type's rows and columns of the public prompt file.
#'
#' Args:
#'   promptData (tibble): Output of ReadPublicPromptData().
#'   selectedPromptType (str): One of PROMPT_TYPE_ORDER.
#'
#' Returns:
#'   tibble: PUBLIC_KEY_COLUMNS plus that type's columns, one row per prompt.
#'
#' Raises:
#'   Errors if `selectedPromptType` is not a known prompt type.
SelectPromptType <- function(promptData, selectedPromptType) {
  if (!selectedPromptType %in% PROMPT_TYPE_ORDER) {
    stop("Unknown prompt type '", selectedPromptType, "'. Expected one of: ",
         paste(PROMPT_TYPE_ORDER, collapse = ", "), ".", call. = FALSE)
  }
  typeColumns <- PUBLIC_PROMPT_TYPE_COLUMNS[[selectedPromptType]]
  promptData %>%
    dplyr::filter(promptType == selectedPromptType) %>%
    dplyr::select(dplyr::all_of(c(PUBLIC_KEY_COLUMNS, typeColumns)))
}


################################################################################
##                                                                            ##
##                       RAW DATA NA SENTINELS                                ##
##                                                                            ##
##  Every string any raw export uses to mean "missing". One shared set so     ##
##  all readers treat missingness the same way. The CONDITION_SKIPPED /       ##
##  NO_ANSWER / SKIPPED codes come from the EMA app exports; the "#" codes    ##
##  from spreadsheet exports.                                                 ##
##                                                                            ##
################################################################################

NA_VALUES <- c(
  "", " ", "NA", "N/A", "n/a", "N/a", "NaN", "#NA", "#N/A",
  "CONDITION_SKIPPED", "NO_ANSWER", "SKIPPED"
)


################################################################################
##                                                                            ##
##                       RAW FTND SMOKER-STATUS CONSTANTS                     ##
##                                                                            ##
##  Used by demographics_clinical_table_wrangling.R to score the FTND.        ##
##                                                                            ##
################################################################################

# REDCap exports and Drive files name the participant ID column differently.
REDCAP_SUBJECT_ID_COLUMN <- "Subject ID"
DRIVE_SUBJECT_ID_COLUMN  <- "Subject ID:"

FTND_DRIVE_FILE  <- "FTND_Drive.csv"
FTND_REDCAP_FILE <- "FTND_Redcap.csv"

FTND_SMOKER_COLUMN <- "Are you a current smoker?"
# Any smoker-status response containing this text marks a current smoker
# (e.g. "Yes - current smoker." and "Yes - current smoker but I am trying
# to quit ...").
FTND_CURRENT_SMOKER_MARKER <- "Yes"

FTND_COMMENTS_COLUMN <- "Comments:"

# Assessor comments on the FTND indicating that a "Yes" smoker uses a
# non-cigarette nicotine product (vape, hookah, cigarillos) rather than
# cigarettes. Such participants are treated as non-smokers so no FTND score is
# kept. Matched exactly, typos included, as they appear in the raw exports.
VAPE_COMMENTS <- c(
  "Vapes, does not smoke cigarettes.",
  "Smoke Black & Milds not cigarettes.",
  paste("uses e-cigarette, does not smoke regular cigarettes at all,",
        "switched last year"),
  "Smokes black and milds",
  "Smoking refers to hookah",
  paste("uses vape most of the time now, but uses cigarettes on occasion --",
        "Q1, Q3 refers to vaping, Q4 refers to cigarette, Q6 will not smoke",
        "cigarettes if sick, but will use vape"),
  paste("Past smoker, now uses vaping products - questions answered are in",
        "relation to vaping"),
  "Referring to vaping products",
  "Does not smoke cigarettes just vapes nicotine products",
  "Smokes e-cigarette/vape",
  "Questions referring to Vaping products not cigarettes",
  "Doesn't smoke cigarettes, responses reflect vaping.",
  "Uses vape products",
  "Questions referring to vaping products",
  "only vapes, does not smoke cigarettes",
  "4. - Vape - no cigarettes",
  "Answers refer to vaping",
  "Subject vapes nicotene, but does not smoke cigarettes",
  "Subject no longer smoked cigarettes, they vape.",
  "4. Nicotine vape",
  "Subject does not smoke cigarettes, they vape.",
  "Vapes nicotine  4. hits on the vape",
  "Subject Vapes.",
  "Subject vapes"
)

# Participants who vape but answered the FTND as current smokers about their
# vaping without a VAPE_COMMENTS note, so they are also treated as
# non-smokers.
FTND_VAPER_CATEGORY <- "ftndVaper"


################################################################################
##                                                                            ##
##                       PARTICIPANT EXCLUSION METADATA                       ##
##                                                                            ##
##  Subject IDs are kept out of source code in a CSV at                       ##
##  data/participantExclusions.csv with two columns:                          ##
##  SubID, category. LoadParticipantExclusions() reads it once and returns    ##
##  a named list of integer vectors keyed by category.                        ##
##                                                                            ##
################################################################################

PARTICIPANT_EXCLUSIONS_PATH <- file.path(DATA_DIR, "participantExclusions.csv")

#' Read the participant-exclusions CSV and return a named list of
#' integer-vector exclusion sets keyed by category.
#'
#' Returns:
#'   list: with names matching distinct `category` values; each element is
#'     an integer vector of SubIDs. Empty list if the file is missing
#'     (with a warning), so calling code can decide how to handle it.
LoadParticipantExclusions <- function(path = PARTICIPANT_EXCLUSIONS_PATH) {
  if (!file.exists(path)) {
    warning("participantExclusions.csv not found at ", path,
            "; returning empty exclusion sets.", call. = FALSE)
    return(list())
  }
  raw <- readr::read_csv(path, show_col_types = FALSE)
  split(raw$SubID, raw$category)
}
