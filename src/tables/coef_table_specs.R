################################################################################
##                                                                            ##
##                       COEFFICIENT TABLE SPECS                              ##
##                                                                            ##
##  One entry per supplementary coefficient table (Tables S1-S2, S4-S7,       ##
##  S10, S12, S14, S16, S18, S19), read by SaveCoefTables() in tables.R.      ##
##                                                                            ##
##  `model` is the name of the fitted model object, not the object itself,    ##
##  so this file can be sourced without loading the models.                   ##
##                                                                            ##
##  Requires RESULTS_TABLES_DIR (main_code_resources) and HMM_TABLE_DIR /     ##
##  MOUD_TABLE_DIR (table_helpers.R).                                         ##
##                                                                            ##
################################################################################


VALUE_SPECIFICITY_TABLE_DIR <- file.path(RESULTS_TABLES_DIR, "value_models",
                                         "specificity_models")
VALUE_MECHANISM_TABLE_DIR   <- file.path(RESULTS_TABLES_DIR, "value_models",
                                         "mechanism_models")
URGE_GROUP_TABLE_DIR        <- file.path(RESULTS_TABLES_DIR,
                                         "urge_group_models")

# Both urge models share one design, simple-coded against Heroin and OUD in
# descriptives_correlations.R, so their coefficients are the same
# differences in the same order.
URGE_GROUP_MEASURE_NAMES <- c(
  "intercept", "Sweet vs. Heroin", "Savory vs. Heroin", "CONTROL vs. OUD",
  "Sweet vs. Heroin x CONTROL vs. OUD", "Savory vs. Heroin x CONTROL vs. OUD"
)

COEF_TABLE_SPECS <- list(

  # --- Tables S1-S2: urge mean and SD by good x group -------------------------
  list(model        = "urgeComp",
       measureNames = URGE_GROUP_MEASURE_NAMES,
       tableDir     = URGE_GROUP_TABLE_DIR,
       stem         = "urge_mean_group_model_table"),
  list(model        = "sdUrgeComp",
       measureNames = URGE_GROUP_MEASURE_NAMES,
       tableDir     = URGE_GROUP_TABLE_DIR,
       stem         = "urge_sd_group_model_table"),

  # --- Table S4: OUD specificity models ---------------------------------------
  list(model        = "drugDrugOudWinner",
       measureNames = c("intercept", "personUrgeDrug", "momentUrgeDrug"),
       tableDir     = VALUE_SPECIFICITY_TABLE_DIR,
       stem         = "drug_specificity_oud_model_table"),
  list(model        = "sweetSweetOudWinner",
       measureNames = c("intercept", "personUrgeSweet", "momentUrgeSweet"),
       tableDir     = VALUE_SPECIFICITY_TABLE_DIR,
       stem         = "sweet_specificity_oud_model_table"),
  list(model        = "savorySavoryOudWinner",
       measureNames = c("intercept", "personUrgeSavory", "momentUrgeSavory",
                        "personUrgeSavory x momentUrgeSavory"),
       tableDir     = VALUE_SPECIFICITY_TABLE_DIR,
       stem         = "savory_specificity_oud_model_table"),

  # --- Table S5: CONTROL specificity models -----------------------------------
  list(model        = "sweetSweetControlWinner",
       measureNames = c("intercept", "personUrgeSweet", "momentUrgeSweet"),
       tableDir     = VALUE_SPECIFICITY_TABLE_DIR,
       stem         = "sweet_specificity_control_model_table"),
  list(model        = "savorySavoryControlWinner",
       measureNames = c("intercept", "personUrgeSavory", "momentUrgeSavory",
                        "personUrgeSavory x momentUrgeSavory"),
       tableDir     = VALUE_SPECIFICITY_TABLE_DIR,
       stem         = "savory_specificity_control_model_table"),

  # --- Table S6: OUD mechanism models -----------------------------------------
  list(model        = "drugDrugOudQuantityWinner",
       measureNames = c("intercept", "personUrgeDrug", "momentUrgeDrug",
                        "quantity", "personUrgeDrug x quantity",
                        "momentUrgeDrug x quantity"),
       tableDir     = VALUE_MECHANISM_TABLE_DIR,
       stem         = "drug_quantity_oud_model_table"),
  list(model        = "sweetSweetOudQuantityWinner",
       measureNames = c("intercept", "personUrgeSweet", "momentUrgeSweet",
                        "quantity", "personUrgeSweet x quantity",
                        "momentUrgeSweet x quantity"),
       tableDir     = VALUE_MECHANISM_TABLE_DIR,
       stem         = "sweet_quantity_oud_model_table"),
  list(model        = "savorySavoryOudQuantityWinner",
       measureNames = c("intercept", "personUrgeSavory", "momentUrgeSavory",
                        "quantity", "personUrgeSavory x momentUrgeSavory"),
       tableDir     = VALUE_MECHANISM_TABLE_DIR,
       stem         = "savory_quantity_oud_model_table"),

  # --- Table S7: CONTROL mechanism models -------------------------------------
  list(model        = "sweetSweetControlQuantityWinner",
       measureNames = c("intercept", "personUrgeSweet", "momentUrgeSweet",
                        "quantity", "momentUrgeSweet x quantity"),
       tableDir     = VALUE_MECHANISM_TABLE_DIR,
       stem         = "sweet_quantity_control_model_table"),
  list(model        = "savorySavoryControlQuantityWinner",
       measureNames = c("intercept", "personUrgeSavory", "momentUrgeSavory",
                        "quantity",
                        "personUrgeSavory x momentUrgeSavory",
                        "personUrgeSavory x quantity",
                        "momentUrgeSavory x quantity",
                        "personUrgeSavory x momentUrgeSavory x quantity"),
       tableDir     = VALUE_MECHANISM_TABLE_DIR,
       stem         = "savory_quantity_control_model_table"),

  # --- Table S10: Drug HMM effects (OUD) --------------------------------------
  list(model        = "drugOudHmmUrgeModel",
       measureNames = c("intercept", "momentUrgeDrug", "momentUrgeSweet",
                        "momentUrgeSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "drug_hmm_urge_model_table"),
  list(model        = "drugOudHmmValueModel",
       measureNames = c("intercept", "momentValueDrug", "momentValueSweet",
                        "momentValueSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "drug_hmm_value_model_table"),
  list(model        = "drugOudHmmCueModel",
       measureNames = c("intercept", "personCueExposure",
                        "momentCueExposure"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "drug_hmm_cues_model_table"),
  list(model        = "drugOudHmmDrugUseModel",
       measureNames = c("intercept", "p(DrugCraving)"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "drug_hmm_drug_use_model_table"),

  # --- Table S12: Sweet HMM effects (OUD) -------------------------------------
  list(model        = "sweetOudHmmUrgeModel",
       measureNames = c("intercept", "momentUrgeDrug", "momentUrgeSweet",
                        "momentUrgeSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "sweet_hmm_oud_urge_model_table"),
  list(model        = "sweetOudHmmValueModel",
       measureNames = c("intercept", "momentValueDrug", "momentValueSweet",
                        "momentValueSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "sweet_hmm_oud_value_model_table"),
  list(model        = "sweetOudHmmCueModel",
       measureNames = c("intercept", "personCueExposure",
                        "momentCueExposure"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "sweet_hmm_oud_cues_model_table"),
  list(model        = "sweetOudHmmDrugUseModel",
       measureNames = c("intercept", "p(SweetCraving)"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "sweet_hmm_oud_drug_use_model_table"),

  # --- Table S14: Sweet HMM effects (CONTROL) ---------------------------------
  list(model        = "sweetControlHmmUrgeModel",
       measureNames = c("intercept", "momentUrgeSweet", "momentUrgeSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "sweet_hmm_control_urge_model_table"),
  list(model        = "sweetControlHmmValueModel",
       measureNames = c("intercept", "momentValueSweet",
                        "momentValueSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "sweet_hmm_control_value_model_table"),

  # --- Table S16: Savory HMM effects (OUD) ------------------------------------
  list(model        = "savoryOudHmmUrgeModel",
       measureNames = c("intercept", "momentUrgeDrug", "momentUrgeSweet",
                        "momentUrgeSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "savory_hmm_oud_urge_model_table"),
  list(model        = "savoryOudHmmValueModel",
       measureNames = c("intercept", "momentValueDrug", "momentValueSweet",
                        "momentValueSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "savory_hmm_oud_value_model_table"),
  list(model        = "savoryOudHmmCueModel",
       measureNames = c("intercept", "personCueExposure",
                        "momentCueExposure"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "savory_hmm_oud_cues_model_table"),
  list(model        = "savoryOudHmmDrugUseModel",
       measureNames = c("intercept", "p(SavoryCraving)"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "savory_hmm_oud_drug_use_model_table"),

  # --- Table S18: Savory HMM effects (CONTROL) --------------------------------
  list(model        = "savoryControlHmmUrgeModel",
       measureNames = c("intercept", "momentUrgeSweet", "momentUrgeSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "savory_hmm_control_urge_model_table"),
  list(model        = "savoryControlHmmValueModel",
       measureNames = c("intercept", "momentValueSweet",
                        "momentValueSavory"),
       tableDir     = HMM_TABLE_DIR,
       stem         = "savory_hmm_control_value_model_table"),

  # --- Table S19: MOUD effects ------------------------------------------------
  list(model        = "useMoudModel",
       measureNames = c("intercept", "moudTaken"),
       tableDir     = MOUD_TABLE_DIR,
       stem         = "moud_use_table"),
  list(model        = "drugStateMoudModel",
       measureNames = c("intercept", "moudTaken"),
       tableDir     = MOUD_TABLE_DIR,
       stem         = "moud_drug_hmm_craving_table"),
  list(model        = "useDrugStateMoudModel",
       measureNames = c("intercept", "p(Drug Craving)", "moudTaken",
                        "p(Drug Craving) x moudTaken"),
       tableDir     = MOUD_TABLE_DIR,
       stem         = "moud_drug_hmm_use_table")
)
