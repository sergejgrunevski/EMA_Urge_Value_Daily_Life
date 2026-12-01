################################################################################
##                                                                            ##
##                            EMA VALUE COMPARISONS                           ##
##                                                                            ##
##  Mixed-effects models predicting WTP value from urge variables, fit per    ##
##  (good x group) cell. Every selection below is made by BIC or by the       ##
##  fitted model's own p-values.                                              ##
##                                                                            ##
##    Stage 1  Functional form : additive (person + moment) vs. crossed       ##
##                               (person * moment) for the matched urge.      ##
##    Stage 2a Non-target urges: each competing urge, in the stage-1 form,    ##
##                               replaces the matched urge; keep the domains  ##
##                               with any significant term.                   ##
##    Stage 2b Specificity     : matched urge alone vs. an omnibus model of   ##
##                               the matched urge plus those domains.         ##
##                               dBicSpec is this gap; with no significant    ##
##                               non-target urge there is no omnibus model    ##
##                               and dBicSpec is NA.                          ##
##    Stage 3  Quantity effects: the stage-2b winner plus `quant` additively  ##
##                               vs. plus `quant` interacting with the urge   ##
##                               structure. If an urge interaction was        ##
##                               significant in stage 2b, `quant` crosses     ##
##                               everything; if the model holds main effects  ##
##                               only, `quant` crosses just the significant   ##
##                               ones.                                        ##
##                                                                            ##
##  Results live in `valueModelResults` (one entry per cell, holding every    ##
##  fit, every BIC table, and the winners) and are summarized in              ##
##  `modelComparisonDat`. The individual model objects (drugDrugOudWinner,    ##
##  savorySavoryControlCrossedNonadd, ...) are named programmatically from    ##
##  the cell and the selected form, and saved under those same names.         ##
##                                                                            ##
################################################################################

library(here)

# Load shared resources (packages, %nin%, themes, conflict preferences).
source(here::here("src", "core", "main_code_resources.R"))
source(file.path(SRC_ANALYSIS_DIR, "value_models.R"))


################################################################################
##                                                                            ##
##                                 CONSTANTS                                  ##
##                                                                            ##
################################################################################

# Output bundle path for fitted models + model-comparison table.
MODELS_OUTPUT_FILE <- file.path(RESULTS_MODELS_DIR, VALUE_MODELS_FILE)

# One entry per (good x group) cell. `competitors` lists the non-target urge
# domains tested in stage 2a.
CELL_SPECS <- list(
  list(group = OUD_GROUP, domain = "drug",
       competitors = c("sweet", "savory"),
       outcomeLabel = "Drug value", excludeIds = NON_HEROIN_USER_IDS),
  list(group = OUD_GROUP, domain = "sweet",
       competitors = c("drug", "savory"),
       outcomeLabel = "Sweet value", excludeIds = numeric(0)),
  list(group = OUD_GROUP, domain = "savory",
       competitors = c("sweet", "drug"),
       outcomeLabel = "Savory value", excludeIds = numeric(0)),
  list(group = CONTROL_GROUP, domain = "sweet",
       competitors = c("savory"),
       outcomeLabel = "Sweet value", excludeIds = numeric(0)),
  list(group = CONTROL_GROUP, domain = "savory",
       competitors = c("sweet"),
       outcomeLabel = "Savory value", excludeIds = numeric(0))
)


################################################################################
##                                                                            ##
##                                 ANALYSIS                                   ##
##                                                                            ##
################################################################################

# Rename the urge columns to match the model formulas and the manuscript
# wording.
wtpDat <- ReadPublicWtpData() %>%
  dplyr::rename(
    personUrgeDrug   = meanPromptUrgeHeroin,
    momentUrgeDrug   = centPromptUrgeHeroin,
    personUrgeSweet  = meanPromptUrgeSweet,
    momentUrgeSweet  = centPromptUrgeSweet,
    personUrgeSavory = meanPromptUrgeSavory,
    momentUrgeSavory = centPromptUrgeSavory
  )


################################################################################
##                                                                            ##
##                       RUN EVERY CELL THROUGH THE PIPELINE                  ##
##                                                                            ##
################################################################################

valueModelResults <- lapply(CELL_SPECS, RunValueCell, data = wtpDat)
names(valueModelResults) <- vapply(CELL_SPECS, CellName, character(1))


################################################################################
##                                                                            ##
##                       MODEL COMPARISON SUMMARY TABLE                       ##
##                                                                            ##
##  Assembled from the selection results.                                     ##
##                                                                            ##
################################################################################

modelComparisonDat <- dplyr::bind_rows(
  lapply(valueModelResults, SummarizeModelComparison)
)

print(modelComparisonDat)

# Companion table recording which functional form, which non-target urges
# entered the omnibus model, and which exact formulas won.
modelSelectionDetailDat <- dplyr::bind_rows(
  lapply(valueModelResults, SummarizeModelSelection)
)

print(modelSelectionDetailDat)


################################################################################
##                                                                            ##
##                          NAMED MODEL OBJECTS                               ##
##                                                                            ##
##  Puts each fit into its own object so the models are available under the   ##
##  same names the rest of the pipeline expects. Names are built from the     ##
##  cell and the selected form, e.g. savorySavoryControl + Crossed + Nonadd.  ##
##                                                                            ##
################################################################################

modelObjects <- do.call(c, unname(lapply(valueModelResults, CellModelObjects)))
list2env(modelObjects, envir = globalenv())


################################################################################
##                                                                            ##
##                                   SAVE                                     ##
##                                                                            ##
################################################################################

if (!dir.exists(dirname(MODELS_OUTPUT_FILE))) {
  dir.create(dirname(MODELS_OUTPUT_FILE), recursive = TRUE)
}

save(
  list = c(
      "valueModelResults",
      "modelComparisonDat",
      "modelSelectionDetailDat",
      names(modelObjects)
      ),
  file = MODELS_OUTPUT_FILE
)
