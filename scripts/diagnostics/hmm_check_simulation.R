################################################################################
##                                                                            ##
##                       HMM MONTE CARLO RESULTS CHECK                        ##
##                                                                            ##
##  Decode each simulated dataset using the corresponding refit, and compare  ##
##  recovered group-level parameters against their data-generating MAP        ##
##  values via `get_all_metrics_par()` (in hmm_code_resources.R). Decoding    ##
##  accuracy is summarized in tables.R, from the saved `decodingRaw`.         ##
##                                                                            ##
##  `gammaMap` and `emissMap` are loaded from the PPC bundle and then         ##
##  recomputed from DRUG_HMM_REFERENCE_CHAIN. The two agree only if this      ##
##  script and the PPC script read the same chain file.                       ##
##                                                                            ##
################################################################################

library(here)

source(here::here("src", "core", "main_code_resources.R"))
source(here::here("src", "hmm", "hmm_code_resources.R"))
source(here::here("src", "hmm", "hmm_simulation.R"))


################################################################################
##                                                                            ##
##                                CONSTANTS                                   ##
##                                                                            ##
################################################################################

NUM_STATES <- 2
NUM_DEPS   <- 2
NUM_TIME   <- 28

# Anchored regex, not a glob: dir() matches on a regular expression, under
# which a trailing "*" would only repeat the preceding character.
MC_FILE_PATTERN <- "^drug_hmm_num_states_2_rep_[0-9]+_monte_carlo\\.rds$"

# The fitted chain the simulated datasets were generated from. This is an
# analysis chain file, not a simulation bundle, so it stays in the
# directory the Drug script writes its chains to.
DRUG_HMM_REFERENCE_CHAIN <- file.path(RESULTS_MONTE_CARLO_DIR, "centered_urge_value_num_states_2_iteration_3_drug_prompt_level_oud.rds")

RESULTS_OUTPUT_FILE <- file.path(RESULTS_MODELS_DIR, DRUG_HMM_VALIDATION_FILE)


################################################################################
##                                                                            ##
##                                 ANALYSIS                                   ##
##                                                                            ##
################################################################################

load(file.path(RESULTS_MODELS_DIR, DRUG_HMM_RESULTS_FILE))
load(DRUG_HMM_PPC_PATH)

# get_all_metrics_par() reads m and n_dep from the global environment.
m     <- NUM_STATES
n_dep <- NUM_DEPS

# --- Decode every Monte Carlo replicate ---------------------------------------

outFiles <- dir(RESULTS_SIMULATION_DIR, pattern = MC_FILE_PATTERN)

decodingRaw <- do.call(rbind, pbmcapply::pbmclapply(
  seq_along(outFiles), DecodeMonteCarloReplicate,
  replicatePaths = file.path(RESULTS_SIMULATION_DIR, outFiles),
  numStates = NUM_STATES, numTime = NUM_TIME,
  mc.cores = AvailableCoreCount()
))

# --- MAP estimates from reference chain (data-generating values) --------------

referenceChain <- readRDS(DRUG_HMM_REFERENCE_CHAIN)

gammaMap <- ComputeGammaMap(referenceChain, m = NUM_STATES)
emissMap <- ComputeEmissMap(referenceChain, n_dep = NUM_DEPS, m = NUM_STATES)

gammaVarMap <- ComputeGammaVarMap(referenceChain, m = NUM_STATES)
gammaVarIdx <- which(colnames(referenceChain$gamma_V_int_bar) %in%
                         paste0("var_int_S", seq_len(NUM_STATES), "toS2"))

emissVarmuMap <- ComputeEmissVarMuMap(referenceChain)

rm(referenceChain)

# --- Aggregate metrics across all replicates ----------------------------------

resRaw <- get_all_metrics_par(
  out_files     = outFiles,
  path          = RESULTS_SIMULATION_DIR,
  gamma_map     = gammaMap,
  gamma_var     = gammaVarMap,
  emiss_map     = emissMap,
  emiss_var     = emissVarmuMap,
  gamma_var_idx = gammaVarIdx
)

if (!dir.exists(dirname(RESULTS_OUTPUT_FILE))) {
  dir.create(dirname(RESULTS_OUTPUT_FILE), recursive = TRUE)
}

save(resRaw, decodingRaw, file = RESULTS_OUTPUT_FILE)
