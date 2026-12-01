################################################################################
##                                                                            ##
##                       HMM MONTE CARLO SIMULATION                           ##
##                                                                            ##
##  Refit the Drug HMM on each of the NUM_REPS posterior-predictive datasets  ##
##  produced by the PPC script. The while loop retries any datasets whose     ##
##  model fit failed transiently whose chains did not converge.               ##
##                                                                            ##
##  Each replicate is fit with NUM_CHAINS chains and is saved only once it    ##
##  has cleared the same convergence gate the analysis pipeline applies:      ##
##  the PSRF point estimate of every group-level parameter, and every         ##
##  block's multivariate PSRF, at or below PSRF_THRESHOLD.                    ##
##                                                                            ##
##  MAP and CCI estimates are computed from the chains pooled into a single   ##
##  posterior, matching how HmmTransMeansHdis()/HmmEmissMeansHdis()           ##
##  summarize the real fit, so the recovery metrics score the estimator the   ##
##  analysis actually reports.                                                ##
##                                                                            ##
################################################################################

library(here)

# Set seed for reproducibility (random integer; consistency is what matters).
set.seed(9873145)

# Penalize scientific notation.
options(scipen = 999)

source(here::here("src", "hmm", "hmm_code_resources.R"))
source(here::here("src", "hmm", "hmm_simulation.R"))


################################################################################
##                                                                            ##
##                                CONSTANTS                                   ##
##                                                                            ##
################################################################################

NUM_STATES <- 2
NUM_DEPS   <- 2
NUM_REPS   <- 500

GAMMA_PRIOR_MATRIX <- c(0.9, 0.1,
                        0.7, 0.3)
EMISS_PRIOR_DRUG_URGE  <- c(-3, 15)
EMISS_PRIOR_DRUG_VALUE <- c(-1, 5)

DRUG_HMM_PPC_PATH <- here::here("results", "ppc", "drug_hmm_two_state_ppc.RDATA")

SIMULATION_OUTPUT_DIR <- here::here("results", "simulation")

# Objects the PPC bundle must supply: the simulated datasets, plus the
# data-generating values each replicate's start values are jittered around.
REQUIRED_PPC_OBJECTS <- c("drugOudHmmPpcOutputs", "gammaMap", "emissMap")


################################################################################
##                                                                            ##
##                                   DATA                                     ##
##                                                                            ##
################################################################################

load(DRUG_HMM_PPC_PATH)

# A bundle written by an older PPC run would otherwise fail deep inside a
# parallel worker, several hundred replicates in.
missingPpcObjects <- REQUIRED_PPC_OBJECTS[!vapply(REQUIRED_PPC_OBJECTS,
                                                  exists, logical(1))]
if (length(missingPpcObjects) > 0) {
  stop("The PPC bundle at ", DRUG_HMM_PPC_PATH, " does not define: ",
       paste(missingPpcObjects, collapse = ", "),
       ". Re-run hmm_posterior_predictive_check.R to regenerate it.",
       call. = FALSE)
}

if (length(drugOudHmmPpcOutputs) != NUM_REPS) {
  stop("NUM_REPS is ", NUM_REPS, " but the PPC bundle holds ",
       length(drugOudHmmPpcOutputs), " simulated datasets. The two must agree.",
       call. = FALSE)
}


################################################################################
##                                                                            ##
##                              HYPER-PRIORS                                  ##
##                                                                            ##
################################################################################

# Built with the same helper the analysis uses, so the simulation cannot
# drift away from the Drug cell's strong-prior settings.
hyperPriors <- .BuildHyperPriors(
  numStates   = NUM_STATES,
  numVars     = NUM_DEPS,
  gammaMatrix = GAMMA_PRIOR_MATRIX,
  emissMatrix = list(matrix(EMISS_PRIOR_DRUG_URGE,  nrow = 1),
                     matrix(EMISS_PRIOR_DRUG_VALUE, nrow = 1)))


################################################################################
##                                                                            ##
##                            MONTE CARLO REFIT                               ##
##                                                                            ##
################################################################################

if (!dir.exists(SIMULATION_OUTPUT_DIR)) {
  dir.create(SIMULATION_OUTPUT_DIR, recursive = TRUE)
}

# Seeds are drawn up front, so each replicate's seed doesn't depend on which
# others are still unfitted.
refitSpec <- list(
  numStates   = NUM_STATES,
  numDeps     = NUM_DEPS,
  hyperPriors = hyperPriors,
  gammaMap    = gammaMap,
  emissMap    = emissMap,
  datasets    = drugOudHmmPpcOutputs,
  seeds       = sample.int(.Machine$integer.max, NUM_REPS),
  outputDir   = SIMULATION_OUTPUT_DIR
)

# Retry until every replicate has a saved fit.
modelsNotFitted <- UnfittedReplicates(refitSpec)
retryPass <- 1L
while (length(modelsNotFitted) > 0) {
  # mHMM occasionally segfaults, which kills the forked worker outright.
  # Without prescheduling each replicate gets its own fork, so a crash
  # loses only that replicate instead of the worker's whole chunk.
  pbmcapply::pbmclapply(modelsNotFitted, FitSimulationReplicate,
                        retryPass = retryPass, refitSpec = refitSpec,
                        mc.cores = AvailableCoreCount(),
                        mc.preschedule = FALSE,
                        mc.set.seed = 1L)

  modelsNotFitted <- UnfittedReplicates(refitSpec)
  retryPass <- retryPass + 1L
}
