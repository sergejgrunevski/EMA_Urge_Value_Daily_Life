################################################################################
##                                                                            ##
##                    HMM POSTERIOR PREDICTIVE CHECK                          ##
##                                                                            ##
##  Generate 500 posterior predictive datasets from the fitted Drug HMM       ##
##  (chain 3) and save them as a bundle that the Monte Carlo refit script     ##
##  consumes. MAP estimates of group-level transition and emission            ##
##  parameters are computed once at the top, then used as the                 ##
##  data-generating parameters for every replicate.                           ##
##                                                                            ##
################################################################################

library(here)

# Load shared resources (packages, %nin%, themes).
source(here::here("src", "core", "main_code_resources.R"))
source(file.path(SRC_HMM_DIR, "hmm_code_resources.R"))
source(file.path(SRC_HMM_DIR, "hmm_simulation.R"))


################################################################################
##                                                                            ##
##                                CONSTANTS                                   ##
##                                                                            ##
################################################################################

# Simulation parameters tied to the empirical Drug HMM dataset.
NUM_STATES <- 2
NUM_DEPS   <- 2
NUM_SUBJ   <- 63
NUM_TIME   <- 28
NUM_REPS   <- 500

# Reference fitted-chain file used to derive MAP starting values.
DRUG_HMM_CHAIN_FILE <- file.path(RESULTS_MONTE_CARLO_DIR, "centered_urge_value_num_states_2_iteration_3_drug_prompt_level_oud.rds")

# Output bundle for the simulated data sets.
PPC_OUTPUT_DIR  <- RESULTS_PPC_DIR
PPC_OUTPUT_FILE <- DRUG_HMM_PPC_PATH


################################################################################
##                                                                            ##
##                                 ANALYSIS                                   ##
##                                                                            ##
################################################################################

load(file.path(RESULTS_MODELS_DIR, DRUG_HMM_RESULTS_FILE))

# Read reference chain and derive MAP estimates.
referenceChain <- readRDS(DRUG_HMM_CHAIN_FILE)

gammaMap      <- ComputeGammaMap(referenceChain,    m = NUM_STATES)
emissMap      <- ComputeEmissMap(referenceChain,    n_dep = NUM_DEPS, m = NUM_STATES)
gammaVarMap   <- ComputeGammaVarMap(referenceChain, m = NUM_STATES)
emissVarmuMap <- ComputeEmissVarMuMap(referenceChain)

rm(referenceChain)

ppcSimArgs <- list(
  n_t = NUM_TIME,
  n = NUM_SUBJ,
  data_distr = "continuous",
  gen = list(m = NUM_STATES, n_dep = NUM_DEPS),
  gamma = gammaMap,
  emiss_distr = emissMap,
  var_gamma = gammaVarMap,
  var_emiss = emissVarmuMap,
  return_ind_par = TRUE
)

# Generate NUM_REPS simulated datasets, one seed per dataset.
replicateSeeds <- sample.int(.Machine$integer.max, NUM_REPS)
drugOudHmmPpcOutputs <- pbmcapply::pbmclapply(replicateSeeds,
                                              SimulatePpcDataset,
                                              simArgs = ppcSimArgs,
                                              mc.cores = AvailableCoreCount(),
                                              mc.set.seed = 1L)

# Save bundle.

if (!dir.exists(PPC_OUTPUT_DIR)) {
  dir.create(PPC_OUTPUT_DIR, recursive = TRUE)
}

save(drugOudHmmPpcOutputs, gammaMap, emissMap, file = PPC_OUTPUT_FILE)
