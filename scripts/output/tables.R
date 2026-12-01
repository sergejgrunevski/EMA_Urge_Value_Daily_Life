################################################################################
##                                                                            ##
##                              EMA TABLES                                    ##
##                                                                            ##
##  Generates every supplementary table in the manuscript. Table 1 is built   ##
##  inline from the public demographics file. The LMER / GLMER coefficient    ##
##  tables are built from the fitted models by SaveCoefTables().              ##
##                                                                            ##
################################################################################

library(here)

source(here::here("src", "core", "main_code_resources.R"))
source(file.path(SRC_HMM_DIR,    "hmm_code_resources.R"))
source(file.path(SRC_HMM_DIR,    "hmm_simulation.R"))
source(file.path(SRC_TABLES_DIR, "table_helpers.R"))
source(file.path(SRC_TABLES_DIR, "coef_table_specs.R"))

load(file.path(RESULTS_MODELS_DIR, FIRST_RESULTS_FILE))
load(file.path(RESULTS_MODELS_DIR, VALUE_MODELS_FILE))
load(file.path(RESULTS_MODELS_DIR, DRUG_HMM_RESULTS_FILE))
load(file.path(RESULTS_MODELS_DIR, SWEET_HMM_RESULTS_FILE))
load(file.path(RESULTS_MODELS_DIR, SAVORY_HMM_RESULTS_FILE))
load(file.path(RESULTS_MODELS_DIR, DRUG_HMM_VALIDATION_FILE))


################################################################################
##                                                                            ##
##                     TABLE 1: DEMOGRAPHICS AND CLINICAL                     ##
##                                                                            ##
################################################################################

# Education is merged into the Table 1 categories here rather than upstream,
# so the public file keeps the answers as recorded.
demDatTable <- ReadPublicDemographics() %>%
    dplyr::mutate(education = RecodeEducation(education))

# --- Row specifications for the APA table -------------------------------------
#
# Each entry describes one row of the final transposed table; section headers
# are NA-filled rows used as visual breaks. To add or remove a row, edit this
# list.
APA_ROW_SPECS <- list(
    list(label = "Age (Years)",                        type = "meanSd", column = "age"),
    
    list(label = "Sex",                                type = "sectionHeader"),
    list(label = "Male",                               type = "percent", column = "gender", category = "Male"),
    list(label = "Female",                             type = "percent", column = "gender", category = "Female"),
    
    list(label = "Race",                               type = "sectionHeader"),
    list(label = "White or Caucasian",                 type = "percent", column = "race", category = "White or Caucasian"),
    list(label = "Black or African American",          type = "percent", column = "race", category = "Black or African American"),
    list(label = "Asian",                              type = "percent", column = "race", category = "Asian"),
    list(label = "Other or More than One Race",        type = "percent", column = "race", category = "Other or More than One Race"),
    
    list(label = "Ethnicity",                          type = "sectionHeader"),
    list(label = "Hispanic or Latino",                 type = "percent", column = "ethnicity", category = "Hispanic or Latino"),
    list(label = "Not Hispanic or Latino",             type = "percent", column = "ethnicity", category = "Not Hispanic or Latino"),
    
    list(label = "Education",                          type = "sectionHeader"),
    list(label = "Primary completed",                  type = "percent", column = "education", category = "Primary complete"),
    list(label = "High school completed/GED",          type = "percent", column = "education", category = "High school completed/GED"),
    list(label = "College started/completed",          type = "percent", column = "education", category = "Some college/college completed"),
    list(label = "Graduate started/completed",         type = "percent", column = "education", category = "Some graduate/graduate completed"),
    
    list(label = "Income (Monthly)",                   type = "rangeMedian", column = "income", prefix = "$", decimals = 0),
    list(label = "Nonverbal IQ (K-BIT)",               type = "meanSd", column = "nonverbalIq"),
    list(label = "Numeracy (0-6)",                     type = "meanSd", column = "numeracy"),
    
    list(label = "Psychiatric & Substance Use",        type = "sectionHeader"),
    list(label = "Depression (BDI-II, 0-63)",          type = "meanSd", column = "bdi"),
    list(label = "Anxiety (STAI-T, 20-80)",            type = "meanSd", column = "staiT"),
    list(label = "Nicotine use (FTND)",                type = "meanSd", column = "ftnd"),
    list(label = "Alcohol use (Lifetime years)",       type = "meanSd", column = "lifetimeAlcoholUseYears"),
    list(label = "Cocaine use (Lifetime years)",       type = "meanSd", column = "lifetimeCocaineUseYears",     oudOnly = TRUE),
    list(label = "Heroin use (Lifetime years)",        type = "meanSd", column = "lifetimeHeroinUseYears",      oudOnly = TRUE),
    list(label = "Other opiate use (Lifetime years)",  type = "meanSd", column = "lifetimeOtherOpiateUseYears", oudOnly = TRUE),
    
    list(label = "Current MOUD duration (Months)",     type = "rangeMedian", column = "treatmentDurationMonths", oudOnly = TRUE),
    
    list(label = "MOUD treatment",                     type = "sectionHeader"),
    list(label = "Methadone",                          type = "percent", column = "medication", category = "Methadone",              oudOnly = TRUE),
    list(label = "Buprenorphine",                      type = "percent", column = "medication", category = "Suboxone/Buprenorphine", oudOnly = TRUE),
    list(label = "Naltrexone",                         type = "percent", column = "medication", category = "Vivitrol/Naltrexone",    oudOnly = TRUE),
    
    list(label = "Intravenous use (%)",                type = "percent", column = "historyOfIntravenousUse", category = 1, oudOnly = TRUE),
    list(label = "History of overdose (%)",            type = "percent", column = "historyOfOverdose", category = 1, oudOnly = TRUE),
    list(label = "Hepatitis A/B/C positive status (%)", type = "percent", column = "hepatitisABCPositive", category = 1, oudOnly = TRUE),
    list(label = "HIV positive status (%)",            type = "percent", column = "hivPositive",       category = 1, oudOnly = TRUE)
)

# Comparison specs: which row label gets which test, against which
# data column or categorical breakdown.
APA_COMPARISON_SPECS <- list(
    list(label = "Age (Years)",                  type = "t",      column = "age"),
    list(label = "Sex",                          type = "chisq",  column = "gender"),
    list(label = "Race",                         type = "chisq",  column = "race"),
    list(label = "Ethnicity",                    type = "chisq",  column = "ethnicity"),
    list(label = "Education",                    type = "chisq",  column = "education"),
    list(label = "Income (Monthly)",             type = "wilcox", column = "income"),
    list(label = "Nonverbal IQ (K-BIT)",         type = "t",      column = "nonverbalIq"),
    list(label = "Numeracy (0-6)",               type = "wilcox", column = "numeracy"),
    list(label = "Depression (BDI-II, 0-63)",    type = "wilcox", column = "bdi"),
    list(label = "Anxiety (STAI-T, 20-80)",      type = "wilcox", column = "staiT"),
    list(label = "Nicotine use (FTND)",          type = "wilcox", column = "ftnd"),
    list(label = "Alcohol use (Lifetime years)", type = "wilcox", column = "lifetimeAlcoholUseYears")
)

GROUP_LEVELS <- c(OUD_GROUP, CONTROL_GROUP)

# --- Build the table column by column -----------------------------------------

apaDemTable <- BuildApaDemographicTable(APA_ROW_SPECS, demDatTable,
                                        GROUP_LEVELS)

# Transpose so rows are demographics, columns are groups.
apaDemTableTr <- data.table::transpose(apaDemTable, keep.names = "vars") %>%
    janitor::row_to_names(row_number = 1) %>%
    dplyr::mutate(Comparison = NA_character_)

# --- Comparisons --------------------------------------------------------------

for (spec in APA_COMPARISON_SPECS) {
    apaDemTableTr$Comparison[apaDemTableTr$group == spec$label] <-
        FormatComparison(CompareGroups(demDatTable, spec$column, spec$type))
}

# --- Add per-group sample sizes to column headers -----------------------------

apaN <- demDatTable %>%
    dplyr::count(group) %>%
    tibble::deframe()

apaDemTableFinal <- apaDemTableTr %>%
    dplyr::rename_with(~ c(
        "Demographic",
        paste0("Opioid Use Disorder\n(N = ", apaN[OUD_GROUP],     ")"),
        paste0("Control\n(N = ",             apaN[CONTROL_GROUP], ")"),
        "Comparison"
    ))

apaDemTableFinalNice <- rempsyc::nice_table(
    apaDemTableFinal,
    note = paste(
        "Numbers represent means (and standard deviations in parentheses)",
        "unless otherwise specified. Percentages are of participants with a",
        "non-missing response."
    )
)

# Horizontal line above the "Psychiatric & Substance Use" section header,
# found by label so reordering the row specs does not move it.
psychRowIndex <- which(
    apaDemTableFinal$Demographic == "Psychiatric & Substance Use"
)
if (length(psychRowIndex) == 1) {
    apaDemTableFinalNice <- flextable::hline(
        apaDemTableFinalNice,
        i      = psychRowIndex - 1,
        border = officer::fp_border(color = "black", width = 1)
    )
}

apaDemTableFinalNice

SaveTableDocx(
    apaDemTableFinalNice,
    file.path(RESULTS_TABLES_DIR, "demographics_clinical",
              "demo_clinical_table.docx")
)

# Per-variable missing-count audit.
# Controls were not asked these items, so their NAs are not missed responses.
CONTROL_UNASKED_COLUMNS <- c(
    "usedHeroin", "lifetimeHeroinUseYears",
    "usedCocaine", "lifetimeCocaineUseYears",
    "usedOtherOpiate", "lifetimeOtherOpiateUseYears",
    "historyOfOverdose", "historyOfIntravenousUse", "hivPositive",
    "hepatitisABCPositive", "treatmentDurationMonths",
    "medication", "medicationDuration"
)

missingVars <- demDatTable %>%
    dplyr::mutate(dplyr::across(!c(participant, group), is.na)) %>%
    tidyr::pivot_longer(!c(participant, group),
                        names_to = "variable", values_to = "isMissing") %>%
    dplyr::filter(
        !(group == CONTROL_GROUP & variable %in% CONTROL_UNASKED_COLUMNS)
    ) %>%
    dplyr::summarize(nMissing = sum(isMissing), .by = c(group, variable))

print(missingVars %>% dplyr::filter(nMissing != 0), n = 100)

NA %in% demDatTable$currentSmoker


################################################################################
##                                                                            ##
##                   TABLE S3: SPECIFICITY MODEL COMPARISON                   ##
##                                                                            ##
################################################################################

# Combine model comparison results with dBIC values.
modelComparisonFinalDat <- modelComparisonDat %>%
    dplyr::mutate(
        `urgeSpecificity (dBIC)` = LabelWithBic(urgeSpecificity, dBicSpec),
        `quantityEffects (dBIC)` = LabelWithBic(quantityEffects, dBicQuant)
    ) %>%
    dplyr::select(!(urgeSpecificity:dBicQuant))

# Make the APA table.
specifModelCompTable <- rempsyc::nice_table(modelComparisonFinalDat)

# Save the table.
SaveTableDocx(specifModelCompTable,
              file.path(RESULTS_TABLES_DIR, "value_models", "model_comparison",
                        "model_comparison_table.docx"))


################################################################################
##                                                                            ##
##                             COEFFICIENT TABLES                             ##
##                                                                            ##
##  Tables S1-S2, S4-S7, S10, S12, S14, S16, S18, S19.                        ##
##                                                                            ##
################################################################################

# See coef_table_specs.R for which model and row labels go into each table. The
# models get their own environment so that SaveCoefTables() cannot pick up one
# of this script's bindings.
COEF_TABLE_MODEL_FILES <- c(FIRST_RESULTS_FILE, VALUE_MODELS_FILE,
                            DRUG_HMM_RESULTS_FILE, SWEET_HMM_RESULTS_FILE,
                            SAVORY_HMM_RESULTS_FILE, MOUD_RESULTS_FILE)

coefTableModelEnv <- new.env()
for (modelFile in COEF_TABLE_MODEL_FILES) {
    load(file.path(RESULTS_MODELS_DIR, modelFile), envir = coefTableModelEnv)
}
SaveCoefTables(COEF_TABLE_SPECS, coefTableModelEnv)


################################################################################
##                                                                            ##
##                  TABLE S8: DRUG HMM VALIDATION STATISTICS                  ##
##                                                                            ##
################################################################################

# Bias-and-coverage summary of the Monte Carlo output (`resRaw`).
TABLE_NOTE <- paste0(
    "Bias and coverage statistics for transition (top two; logit scale) and ",
    "emission (bottom four; urge on the 0-100 scale, value in dollars) ",
    "parameters. Bias is the mean estimate minus the true value, in each ",
    "parameter's units, with its Monte Carlo standard error in parentheses. ",
    "Standardized bias is bias divided by the empirical standard error of the ",
    "estimates across replicates, expressed as a percentage (Monte Carlo ",
    "standard error 4.47 for every parameter); |standardized bias| < 40% was ",
    "considered negligible (Collins et al., 2001). Relative bias is not ",
    "reported because it is unstable for parameters whose true value is close ",
    "to zero (Morris et al., 2019). Coverage is the percentage of replicates ",
    "whose 95% highest density interval contained the true value, with its ",
    "Monte Carlo standard error in parentheses. State decoding is the ",
    "balanced accuracy of the decoded states (the state with the highest ",
    "forward probability under the replicate's fitted model): the mean, ",
    "across true states, of the percentage of each state's occasions decoded ",
    "correctly, averaged across replicates, with its Monte Carlo standard ",
    "error in parentheses."
)

DECODING_COLUMN <- "State Decoding (SE) %"

simulationParamLabels <- BuildSimulationParamLabels(drugOudHmmCravingState)
decodingSummary       <- SummarizeDecodingBalancedAccuracy(decodingRaw)
tblDisplay            <- BuildBiasCoverageTibble(resRaw, simulationParamLabels,
                                                 decodingSummary)

# One model-level value repeated on every row, shown as a single cell.
ftBiasCoverage <- MakeAPAFlextable(tblDisplay, note = TABLE_NOTE) %>%
    flextable::merge_v(j = DECODING_COLUMN) %>%
    flextable::valign(j = DECODING_COLUMN, valign = "center", part = "body")

outPath <- file.path(RESULTS_TABLES_DIR, "hmm",
                     "validation_table_drug_oud.docx")

SaveTableDocx(ftBiasCoverage, outPath)


################################################################################
##                                                                            ##
##                          TABLE S9: DRUG HMM (OUD)                          ##
##                                                                            ##
##  Transition and emission probability matrices.                             ##
##                                                                            ##
################################################################################

# Drug OUD model comparison
drugOudHmmComparison

# Drug OUD model transition and emission means
HmmTransMeansHdis(drugOudHmmTwoState)
HmmEmissMeansHdis(drugOudHmmTwoState)

# Save as a formatted APA table. Unicode has no capital-M subscript, so the
# "moment" subscript is lowercase.
BuildAndSaveHmmTable(
    markovObject   = drugOudHmmTwoState,
    cravingState   = drugOudHmmCravingState,
    cravingLabel   = "Drug Craving",
    emissionLabels = c(
        momentUrge  = "Drug Urge\u2098\u2092\u2098\u2091\u2099\u209c",
        momentValue = "Drug Value\u2098\u2092\u2098\u2091\u2099\u209c"
    ),
    path           = file.path(RESULTS_TABLES_DIR, "hmm",
                               "hmm_table_drug_oud.docx")
)

# Calculate steady state probabilities
transMatrixDrugOudHmmTwoState <- BuildHmmMarkovChain(
    markovObject = drugOudHmmTwoState,
    cravingState = drugOudHmmCravingState,
    name         = "Drug HMM object")

markovchain::steadyStates(transMatrixDrugOudHmmTwoState)


################################################################################
##                                                                            ##
##                         TABLE S11: SWEET HMM (OUD)                         ##
##                                                                            ##
##  Transition and emission probability matrices.                             ##
##                                                                            ##
################################################################################

# Sweet OUD model comparison
sweetOudHmmComparison

# Sweet OUD model transition and emission means
HmmTransMeansHdis(sweetOudHmmTwoState)
HmmEmissMeansHdis(sweetOudHmmTwoState)

BuildAndSaveHmmTable(
    markovObject   = sweetOudHmmTwoState,
    cravingState   = sweetOudHmmCravingState,
    cravingLabel   = "Sweet Craving",
    emissionLabels = c(
        momentUrge  = "Sweet Urge\u2098\u2092\u2098\u2091\u2099\u209c",
        momentValue = "Sweet Value\u2098\u2092\u2098\u2091\u2099\u209c"
    ),
    path           = file.path(RESULTS_TABLES_DIR, "hmm",
                               "hmm_table_sweet_oud.docx")
)

# Calculate steady state probabilities
transMatrixSweetOudHmmTwoState <- BuildHmmMarkovChain(
    markovObject = sweetOudHmmTwoState,
    cravingState = sweetOudHmmCravingState,
    name         = "Sweet OUD HMM object")

markovchain::steadyStates(transMatrixSweetOudHmmTwoState)


################################################################################
##                                                                            ##
##                       TABLE S13: SWEET HMM (CONTROL)                       ##
##                                                                            ##
##  Transition and emission probability matrices.                             ##
##                                                                            ##
################################################################################

# Sweet CONTROL model comparison
sweetControlHmmComparison

# Sweet CONTROL transition and emission means
HmmTransMeansHdis(sweetControlHmmTwoState)
HmmEmissMeansHdis(sweetControlHmmTwoState)

BuildAndSaveHmmTable(
    markovObject   = sweetControlHmmTwoState,
    cravingState   = sweetControlHmmCravingState,
    cravingLabel   = "Sweet Craving",
    emissionLabels = c(
        momentUrge  = "Sweet Urge\u2098\u2092\u2098\u2091\u2099\u209c",
        momentValue = "Sweet Value\u2098\u2092\u2098\u2091\u2099\u209c"
    ),
    path           = file.path(RESULTS_TABLES_DIR, "hmm",
                               "hmm_table_sweet_control.docx")
)

# Calculate steady state probabilities
transMatrixSweetControlHmmTwoState <- BuildHmmMarkovChain(
    markovObject = sweetControlHmmTwoState,
    cravingState = sweetControlHmmCravingState,
    name         = "Sweet CONTROL HMM object")

markovchain::steadyStates(transMatrixSweetControlHmmTwoState)


################################################################################
##                                                                            ##
##                        TABLE S15: SAVORY HMM (OUD)                         ##
##                                                                            ##
##  Transition and emission probability matrices.                             ##
##                                                                            ##
################################################################################

# Savory OUD model comparison
savoryOudHmmComparison

# Savory OUD model transition and emission means
HmmTransMeansHdis(savoryOudHmmTwoState)
HmmEmissMeansHdis(savoryOudHmmTwoState)

BuildAndSaveHmmTable(
    markovObject   = savoryOudHmmTwoState,
    cravingState   = savoryOudHmmCravingState,
    cravingLabel   = "Savory Craving",
    emissionLabels = c(
        momentUrge  = "Savory Urge\u2098\u2092\u2098\u2091\u2099\u209c",
        momentValue = "Savory Value\u2098\u2092\u2098\u2091\u2099\u209c"
    ),
    path           = file.path(RESULTS_TABLES_DIR, "hmm",
                               "hmm_table_savory_oud.docx")
)

# Calculate steady state probabilities
transMatrixSavoryOudHmmTwoState <- BuildHmmMarkovChain(
    markovObject = savoryOudHmmTwoState,
    cravingState = savoryOudHmmCravingState,
    name         = "Savory OUD HMM object")

markovchain::steadyStates(transMatrixSavoryOudHmmTwoState)


################################################################################
##                                                                            ##
##                      TABLE S17: SAVORY HMM (CONTROL)                       ##
##                                                                            ##
##  Transition and emission probability matrices.                             ##
##                                                                            ##
################################################################################

# Savory CONTROL model comparison
savoryControlHmmComparison

# Savory CONTROL model transition and emission means
HmmTransMeansHdis(savoryControlHmmTwoState)
HmmEmissMeansHdis(savoryControlHmmTwoState)

BuildAndSaveHmmTable(
    markovObject   = savoryControlHmmTwoState,
    cravingState   = savoryControlHmmCravingState,
    cravingLabel   = "Savory Craving",
    emissionLabels = c(
        momentUrge  = "Savory Urge\u2098\u2092\u2098\u2091\u2099\u209c",
        momentValue = "Savory Value\u2098\u2092\u2098\u2091\u2099\u209c"
    ),
    path           = file.path(RESULTS_TABLES_DIR, "hmm",
                               "hmm_table_savory_control.docx")
)

# Calculate steady state probabilities
transMatrixSavoryControlHmmTwoState <- BuildHmmMarkovChain(
    markovObject = savoryControlHmmTwoState,
    cravingState = savoryControlHmmCravingState,
    name         = "Savory CONTROL HMM object")

markovchain::steadyStates(transMatrixSavoryControlHmmTwoState)