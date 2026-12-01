################################################################################
##                                                                            ##
##                         TEST HELPER: PROJECT SOURCES                       ##
##                                                                            ##
##  testthat loads every helper*.R file before the tests run. The project is  ##
##  not a package, so the source files under test are sourced here once.      ##
##  hmm_code_resources.R compiles its Rcpp forward pass when sourced, which   ##
##  takes a few seconds.                                                      ##
##                                                                            ##
################################################################################

source(here::here("src", "core", "main_code_resources.R"))
# table_helpers.R supplies CONFIDENCE_LEVEL to good_by_group_models.R.
source(file.path(SRC_TABLES_DIR, "table_helpers.R"))
source(file.path(SRC_FIGURES_DIR, "figure_helpers.R"))
source(file.path(SRC_HMM_DIR, "hmm_code_resources.R"))
source(file.path(SRC_HMM_DIR, "run_hmm_cell.R"))
source(file.path(SRC_HMM_DIR, "hmm_priors.R"))
source(file.path(SRC_ANALYSIS_DIR, "drug_use_summaries.R"))
source(file.path(SRC_ANALYSIS_DIR, "good_by_group_models.R"))
source(file.path(SRC_ANALYSIS_DIR, "value_models.R"))
source(file.path(SRC_ANALYSIS_DIR, "urge_correlations.R"))
