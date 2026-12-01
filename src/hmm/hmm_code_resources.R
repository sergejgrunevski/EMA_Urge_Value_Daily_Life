################################################################################
##                                                                            ##
##                         HMM CODE RESOURCES                                 ##
##                                                                            ##
##  Wrappers around mHMMbayes for fitting, convergence-checking, and          ##
##  post-processing multilevel hidden-Markov models. Two naming styles        ##
##  appear here:                                                              ##
##                                                                            ##
##    - BigCamelCase functions (FitMhmm, HmmBicDiff, BuildMapEstimates, etc.) ##
##      are local wrappers we wrote for the EMA pipeline. These follow the    ##
##      Google R Style Guide.                                                 ##
##    - snake_case `_custom` functions (burn_custom, obtain_gamma_custom,     ##
##      vit_mHMM_custom) are deliberate forks of mHMMbayes internals.         ##
##      burn_custom strips burn-in iterations from a fitted chain object;     ##
##      obtain_gamma_custom and vit_mHMM_custom then operate on the           ##
##      already-burn-stripped chain (taking medians over the full chain       ##
##      rather than re-indexing with [(burn_in + 1):J, ]). Using the          ##
##      upstream mHMMbayes::obtain_gamma / vit_mHMM here would apply burn-in  ##
##      twice. For the same reason the two forks drop upstream's `burn_in`    ##
##      argument: by the time they are called there is no burn-in left for    ##
##      a caller to specify. The `_custom` suffix is kept so diffs against    ##
##      upstream remain readable; the semantic name is "operates on a         ##
##      burn-stripped chain".                                                 ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                                CONSTANTS                                   ##
##                                                                            ##
################################################################################


# Default number of MCMC chains fitted in parallel for every model.
NUM_CHAINS <- 4

# Default MCMC settings for every model this pipeline fits. They live here
# rather than alongside the other cell-config defaults in run_hmm_cell.R
# because the Monte Carlo simulation script must fit its replicates with
# the same settings as the analysis and does not source run_hmm_cell.R.
DEFAULT_NUM_ITER <- 8000
DEFAULT_NUM_BURN <- 2000

# Posterior mass of every highest-density credible interval. Shared by the
# HDIs reported for the real fits and those scoring Monte Carlo coverage, so
# the simulation evaluates the interval the analysis actually reports.
HDI_PROB <- 0.95

# EM can collapse a state onto a spike in the data -- the mass of zeros in
# the drug WTP series, for instance -- leaving a starting SD near zero.
# mHMM's forward pass then underflows to NaN on its first iteration and
# aborts. Starting SDs are floored so that no observation can sit more than
# this many SDs from any state mean, since the EM state means always fall
# inside the observed range. The floor binds only on degenerate states: a
# well-separated EM solution has SDs well above range / MAX_START_SD_Z.
MAX_START_SD_Z <- 20

# Fraction by which each chain's start values are perturbed around the
# reference solution, so the chains begin from visibly different points.
START_JITTER_FRACTION <- 0.1

# Convergence gate. A fitted model is accepted only once the point-estimate
# potential scale reduction factor of every group-level parameter, and the
# multivariate PSRF of every block that has one, is at or below this value.
PSRF_THRESHOLD <- 1.05

# How many times a model may be refit before FitMhmm gives up and errors.
MAX_FIT_ATTEMPTS <- 10

# Appended to the sample name when writing the chains of a run that never
# cleared the convergence gate, so they can be inspected without being
# mistaken for (or overwriting) a converged bundle.
FAILED_CHAIN_SUFFIX <- "_failed"

# Hyper-prior settings shared by every cell.
GAMMA_K0           <- 1
GAMMA_NU           <- 4
GAMMA_V_DIAG_VALUE <- 4
EMISS_K0           <- 1
EMISS_NU           <- 1
EMISS_V_VALUE      <- 400
EMISS_AB0          <- 0.001


################################################################################
##                                                                            ##
##                           MODEL FITTING                                    ##
##                                                                            ##
################################################################################

#' Chain fields that are not MCMC draws and must survive burn-in
#' stripping untouched. `gamma_naccept` and friends are indexed by participant,
#' not by iteration.
PRESERVED_CHAIN_FIELDS <- c("label_switch", "state_orders", "gamma_naccept",
                            "gamma_paccept", "emiss_naccept",
                            "emiss_paccept", "time")

#' Keep only the post-burn-in rows of a draw matrix, recursing into lists.
#' Anything that is not a matrix (NULL placeholders for the emission
#' families this pipeline doesn't use, character metadata) is returned
#' unchanged.
#'
#' `drop = FALSE` matters because a one-state model's blocks are
#' single-column: letting them collapse to vectors strips the parameter
#' names the diagnostics rely on and breaks the `apply(x, 2, ...)` calls in
#' BuildMapEstimates/BuildCciEstimates.
#' Internal.
#'
#' Args:
#'   element: a draw matrix, a list of them (at any depth), or neither.
#'   keepRows (int): row indices to retain.
#'
#' Returns:
#'   the same structure with every matrix reduced to `keepRows`.
.TrimDrawRows <- function(element, keepRows) {
  if (is.matrix(element)) {
    return(element[keepRows, , drop = FALSE])
  }
  if (is.list(element)) {
    return(lapply(element, .TrimDrawRows, keepRows = keepRows))
  }
  element
}

#' Drop burn-in iterations from a fitted mHMM object. Used by every
#' downstream consumer in this pipeline (obtain_gamma_custom,
#' vit_mHMM_custom, BuildMapEstimates, BuildCciEstimates,
#' .ComputeChainParticipantBic, the figure helpers, etc.): they all assume the
#' chain object they're handed has already had burn-in removed and
#' summarize the full chain rather than re-indexing. Either `FitMhmm` (main
#' fitting path) or the Monte Carlo cluster script calls this before
#' persisting the chain.
#'
#' Every draw matrix is trimmed, including the ones nested two deep inside
#' `PD_subj`. Consumers of `PD_subj$cont_emiss` and `PD_subj$log_likl` must
#' therefore not re-index by burn-in themselves.
#'
#' This is also where `burn_in` is checked against `J`. mHMM() itself does
#' not validate the pair, and upstream leaves the check to the
#' post-processing functions, which no longer see a burn_in argument here.
#'
#' Args:
#'   x (mHMM): fitted model.
#'
#' Returns:
#'   mHMM: model with burn-in iterations removed from every MCMC chain.
burn_custom <- function(x) {
  inp <- x$input
  if (inp$burn_in >= inp$J - 1) {
    stop("burn_in must be at least 2 iterations smaller than J; got ",
         "burn_in = ", inp$burn_in, " and J = ", inp$J, ".", call. = FALSE)
  }
  keep_rows <- (inp$burn_in + 1):inp$J
  x$input <- NULL
  for (idx in seq_along(x)) {
    if (names(x)[idx] %in% PRESERVED_CHAIN_FIELDS) next
    x[[idx]] <- .TrimDrawRows(x[[idx]], keep_rows)
  }
  x$input <- inp
  class(x) <- "mHMM"
  x
}

#' Has this chain had burn-in stripped from every draw matrix?
#'
#' Chains written before burn_custom() trimmed the nested `PD_subj`
#' matrices still carry all `J` rows there, so summarizing them without
#' re-indexing would silently fold burn-in draws into the estimates.
#'
#' Args:
#'   chain (mHMM): a chain loaded from disk or freshly fitted.
#'
#' Returns:
#'   logical: TRUE when `PD_subj` holds only post-burn-in draws.
IsFullyBurned <- function(chain) {
  expectedRows <- chain$input$J - chain$input$burn_in
  nrow(chain$PD_subj[[1]]$log_likl) == expectedRows
}

#' Stack the corresponding draw matrices of several chains, recursing into
#' lists and preserving their names. Anything that is not a matrix or a
#' list is taken from the first chain unchanged.
#' Internal.
#'
#' Args:
#'   elements (list): the same field, one entry per chain.
#'
#' Returns:
#'   the shared structure with every matrix row-bound across chains.
.BindChainDraws <- function(elements) {
  first <- elements[[1]]
  if (is.matrix(first)) {
    return(do.call(rbind, elements))
  }
  if (is.list(first)) {
    bound <- lapply(seq_along(first), function(idx) {
      .BindChainDraws(lapply(elements, `[[`, idx))
    })
    return(stats::setNames(bound, names(first)))
  }
  first
}

#' Combine a model's chains into one pseudo-chain holding every draw.
#'
#' `BuildMapEstimates` and `BuildCciEstimates` summarize a single chain,
#' but `HmmTransMeansHdis` and `HmmEmissMeansHdis`, the functions whose
#' numbers the analysis reports, pool all `NUM_CHAINS` chains first.
#' Pooling here lets the single-chain summarizers describe that same
#' posterior, so a simulation study scores the estimator the analysis
#' actually uses rather than a quarter of it.
#'
#' Pooling presumes the chains agree on state labeling; the convergence
#' gate in `HasConverged()` is what licenses that assumption, so pool only
#' chains that have cleared it.
#'
#' `input` and `PRESERVED_CHAIN_FIELDS` are carried over from the first
#' chain untouched: they are indexed by participant or describe the run, not
#' by iteration. `input` therefore still reports one chain's `J` and
#' `burn_in`, which is why `IsFullyBurned()` must be checked on the chains
#' before they are pooled, not after.
#'
#' Args:
#'   modelChains (list of mHMM): fitted, burn-in-stripped, converged chains.
#'
#' Returns:
#'   mHMM: one chain object whose draw matrices hold every chain's draws.
PoolChainDraws <- function(modelChains) {
  pooled <- modelChains[[1]]
  pooledFields <- setdiff(names(pooled), c(PRESERVED_CHAIN_FIELDS, "input"))
  for (field in pooledFields) {
    pooled[[field]] <- .BindChainDraws(lapply(modelChains, `[[`, field))
  }
  class(pooled) <- "mHMM"
  pooled
}

#' Perturb a set of values by +/- `START_JITTER_FRACTION`, preserving sign.
#'
#' The bounds are ordered with pmin/pmax because a negative reference value
#' puts `value * 1.1` below `value * 0.9`, which runif() rejects.
#'
#' Args:
#'   values (numeric): reference values.
#'
#' Returns:
#'   numeric: one jittered draw per input value.
JitterAroundValue <- function(values) {
  lower <- values * (1 - START_JITTER_FRACTION)
  upper <- values * (1 + START_JITTER_FRACTION)
  runif(length(values), min = pmin(lower, upper), max = pmax(lower, upper))
}

#' Perturb a transition probability matrix by jittering it on the
#' Multinomial logit intercept scale, where the sign carries meaning.
#'
#' Args:
#'   gammaProbs (matrix): numStates x numStates transition probabilities.
#'   numStates (int): number of hidden states.
#'
#' Returns:
#'   matrix: jittered numStates x numStates transition probabilities.
JitterGammaProbs <- function(gammaProbs, numStates) {
  jittered <- JitterAroundValue(
    as.numeric(mHMMbayes::prob_to_int(gammaProbs)))
  mHMMbayes::int_to_prob(matrix(jittered,
                                nrow = numStates, ncol = numStates - 1,
                                byrow = FALSE))
}

#' Build one chain's start values by jittering a reference solution.
#'
#' Args:
#'   startPoint (list): reference solution, with elements
#'     gamma (matrix): numStates x numStates transition probabilities,
#'     means (numeric): numStates * numVars emission means, ordered
#'       state-within-variable,
#'     sds (numeric): emission standard deviations in the same order.
#'   numStates (int): number of hidden states.
#'   numVars (int): number of dependent variables.
#'
#' Returns:
#'   list: start values in the layout mHMM expects, i.e. the transition
#'     matrix followed by one numStates x 2 (mean, sd) matrix per
#'     dependent variable.
BuildJitteredStartValues <- function(startPoint, numStates, numVars) {
  startGamma <- if (numStates == 1) {
    matrix(1, nrow = 1, ncol = 1)
  } else {
    JitterGammaProbs(startPoint$gamma, numStates)
  }
  startEmiss <- lapply(seq_len(numVars), function(depIndex) {
    matrix(c(JitterAroundValue(startPoint$means[[depIndex]]),
             JitterAroundValue(startPoint$sds[[depIndex]])),
           nrow = numStates, ncol = 2, byrow = FALSE)
  })
  c(list(startGamma), startEmiss)
}

#' Derive a reference solution from a depmixS4 EM fit on the pooled data.
#' Retries on failure since EM convergence is non-deterministic.
#' Internal.
#'
#' Args:
#'   dataSet (matrix): the HMM input data.
#'   numStates (int): number of hidden states.
#'   numVars (int): number of dependent variables.
#'
#' Returns:
#'   list: `gamma`, the transition probability matrix, plus `means` and
#'     `sds`, each a list holding one vector of per-state values per
#'     dependent variable.
.EmStartValues <- function(dataSet, numStates, numVars) {
  depVariables <- colnames(dataSet)[1 + seq_len(numVars)]
  depFormulas <- lapply(depVariables,
                        function(dep) stats::reformulate("1", dep))
  mod <- depmixS4::depmix(depFormulas,
                          data = as.data.frame(dataSet),
                          nstates = numStates,
                          family = list(gaussian(), gaussian(),
                                        gaussian(), gaussian())[1:numVars])
  emOut <- NULL
  while (is.null(emOut)) {
    try({emOut <- depmixS4::fit(mod, verbose = 1)})
  }

  emPars <- as.numeric(depmixS4::getpars(emOut))
  emissParRange <- (numStates + numStates ^ 2 + 1):
                     (numStates + numStates ^ 2 + numStates * numVars * 2)
  emissPars <- emPars[emissParRange]

  means <- .SplitByDependentVariable(
    emissPars[seq(1, numStates * numVars * 2, 2)], numStates, numVars)
  sds <- .SplitByDependentVariable(
    emissPars[seq(2, numStates * numVars * 2, 2)], numStates, numVars)

  list(gamma = matrix(emPars[(numStates + 1):(numStates + numStates ^ 2)],
                      nrow = numStates, byrow = TRUE),
       means = means,
       sds   = lapply(seq_len(numVars), function(depIndex) {
         .FloorStartSds(sds[[depIndex]], dataSet[, depIndex + 1])
       }))
}

#' Regroup a depmixS4 response-parameter vector by dependent variable.
#'
#' depmixS4 returns response parameters state-major and variable-minor:
#' state 1's variables, then state 2's, and so on. Every consumer here
#' wants them the other way round, one vector of per-state values per
#' variable, so the regrouping is done once instead of by positional
#' arithmetic at each call site.
#' Internal.
#'
#' Args:
#'   flatParams (numeric): one value per (state, variable) pair, in
#'     depmixS4 order.
#'   numStates (int): number of hidden states.
#'   numVars (int): number of dependent variables.
#'
#' Returns:
#'   list: `numVars` numeric vectors, each of length `numStates`.
.SplitByDependentVariable <- function(flatParams, numStates, numVars) {
  stopifnot(length(flatParams) == numStates * numVars)
  lapply(seq_len(numVars), function(depIndex) {
    flatParams[seq(depIndex, by = numVars, length.out = numStates)]
  })
}

#' Raise starting standard deviations that are too small for the data.
#'
#' A state that EM collapsed onto a spike gets an SD near zero, under which
#' most of the observed range has numerically zero density and mHMM's
#' forward pass returns NaN. The floor is expressed relative to the
#' observed range so it scales with the variable.
#' Internal.
#'
#' Args:
#'   startSds (numeric): one starting SD per state.
#'   observed (numeric): the observed values of that dependent variable.
#'
#' Returns:
#'   numeric: `startSds`, with any value below the floor raised to it.
.FloorStartSds <- function(startSds, observed) {
  observedRange <- diff(range(observed, na.rm = TRUE))
  pmax(startSds, observedRange / MAX_START_SD_Z)
}

#' Build the hyper-priors for one model. One-state models have no
#' transition prior, in which case NULL is returned for gamma, matching
#' the mHMM default.
#' Internal.
#'
#' Args:
#'   numStates (int): number of hidden states.
#'   numVars (int): number of dependent variables.
#'   gammaMatrix (numeric): vector of length numStates^2 giving the prior
#'     transition probabilities (row-major). Ignored when numStates is 1.
#'   emissMatrix (list of matrices): hyper-prior emission means.
#'
#' Returns:
#'   list: gamma and emiss hyper-prior objects.
.BuildHyperPriors <- function(numStates, numVars, gammaMatrix,
                              emissMatrix) {
  gamma_hyp_prior <- NULL
  if (numStates > 1) {
    gammaInt <- mHMMbayes::prob_to_int(matrix(gammaMatrix,
                                              nrow = numStates,
                                              ncol = numStates,
                                              byrow = TRUE))
    gamma_mu0 <- do.call(c, lapply(seq_len(numStates), function(k) {
      list(matrix(gammaInt[k, ], nrow = 1))
    }))
    gamma_hyp_prior <- mHMMbayes::prior_gamma(
      m = numStates,
      gamma_mu0 = gamma_mu0,
      gamma_K0 = GAMMA_K0,
      gamma_nu = GAMMA_NU,
      gamma_V = diag(GAMMA_V_DIAG_VALUE, numStates - 1))
  }
  emiss_hyp_prior <- mHMMbayes::prior_emiss_cont(
    gen = list(m = numStates, n_dep = numVars),
    emiss_mu0 = emissMatrix,
    emiss_K0  = rep(list(EMISS_K0), numVars),
    emiss_nu  = rep(list(EMISS_NU), numVars),
    emiss_V   = rep(list(rep(EMISS_V_VALUE, numStates)), numVars),
    emiss_a0  = rep(list(rep(EMISS_AB0, numStates)), numVars),
    emiss_b0  = rep(list(rep(EMISS_AB0, numStates)), numVars)
  )
  list(gamma = gamma_hyp_prior, emiss = emiss_hyp_prior)
}

#' Fit one chain per element of `chainStarts`, in parallel, and strip
#' burn-in from each.
#' Internal.
#'
#' Args:
#'   dataSet (matrix): the HMM input data.
#'   gen (list): m and n_dep, as mHMM expects.
#'   mcmc (list): J and burn_in, as mHMM expects.
#'   chainStarts (list): one start-value list per chain.
#'   hyperPriors (list): gamma and emiss hyper-priors.
#'
#' Returns:
#'   list of mHMM: one fitted, burn-in-trimmed model per chain.
.FitChainsInParallel <- function(dataSet, gen, mcmc, chainStarts,
                                 hyperPriors) {
  # Forked workers don't inherit the session's seed, so each chain is seeded
  # from the session stream to make the fit reproducible.
  chainSeeds <- sample.int(.Machine$integer.max, length(chainStarts))
  chains <- pbmcapply::pbmclapply(seq_along(chainStarts), function(chainIdx) {
    set.seed(chainSeeds[[chainIdx]])
    fitted <- mHMMbayes::mHMM(s_data = dataSet,
                              data_distr = "continuous",
                              gen = gen,
                              start_val = chainStarts[[chainIdx]],
                              gamma_hyp_prior = hyperPriors$gamma,
                              emiss_hyp_prior = hyperPriors$emiss,
                              mcmc = mcmc,
                              show_progress = TRUE,
                              return_path = FALSE)
    burn_custom(fitted)
  }, mc.cores = NUM_CHAINS, mc.set.seed = 1L)

  failed <- which(!vapply(chains, inherits, logical(1), what = "mHMM"))
  if (length(failed) > 0) {
    stop("mHMM failed for chain(s) ", paste(failed, collapse = ", "),
         ". First error:\n",
         paste(as.character(chains[[failed[1]]]), collapse = ""),
         call. = FALSE)
  }
  chains
}

#' Paths of the saved RDS files for one model's chains.
#'
#' Args:
#'   outputDir (str): directory holding the fitted-chain files.
#'   modelName (str): file-name prefix.
#'   sampleName (str): file-name suffix identifying the cell.
#'   numStates (int): number of hidden states.
#'
#' Returns:
#'   character: one path per chain, in chain order.
HmmChainPaths <- function(outputDir, modelName, sampleName, numStates) {
  file.path(outputDir,
            paste0(modelName, "_", numStates, "_iteration_",
                   seq_len(NUM_CHAINS), "_", sampleName, ".rds"))
}

#' Persist one RDS file per chain, using the naming scheme
#' .LoadHmmChains() reads back.
#' Internal.
.SaveHmmChains <- function(chains, outputDir, modelName, sampleName,
                           numStates) {
    # saveRDS() cannot create folders, and on a fresh checkout results/ does
    # not exist yet.
    dir.create(outputDir, recursive = TRUE, showWarnings = FALSE)
    paths <- HmmChainPaths(outputDir, modelName, sampleName, numStates)
    for (chainIdx in seq_along(chains)) {
        saveRDS(chains[[chainIdx]], paths[chainIdx])
    }
    invisible(NULL)
}

#' Fit a multilevel HMM using starting values derived from a depmixS4 EM
#' run, refitting until the chains converge.
#'
#' Wraps mHMMbayes::mHMM, runs `NUM_CHAINS` chains in parallel via
#' pbmcapply::pbmclapply, applies burn-in trimming, and checks the PSRF
#' point estimate of every group-level parameter, plus every block's
#' multivariate PSRF, against `PSRF_THRESHOLD`.
#' The whole set of chains is refit until that gate is cleared, up to
#' `MAX_FIT_ATTEMPTS` times, after which the function errors rather than
#' returning chains that have not converged.
#'
#' Starting values for the group-level transition and emission
#' distributions are jittered around the depmixS4 EM solution so that the
#' chains have visibly different initial conditions. They are redrawn on
#' every attempt, so a refit explores a different set of starting points
#' rather than repeating the previous attempt with a new sampler seed.
#'
#' Only converged chains are written to the run's own file names. When no
#' attempt clears the gate, the final attempt's chains are written under a
#' `FAILED_CHAIN_SUFFIX`-tagged sample name so they can be inspected, and
#' whatever converged bundle was on disk beforehand is left untouched.
#'
#' Args:
#'   dataSet (matrix): the HMM input data. Must have participant in column
#'     1 and `numVars` observed-variable columns thereafter.
#'   numStates (int): number of hidden states (1 or 2 in this pipeline).
#'   numVars (int): number of observed (dependent) variables.
#'   numIter (int): total MCMC iterations per chain.
#'   numBurn (int): burn-in iterations to discard.
#'   gammaMatrix (numeric): vector of length `numStates^2` giving the
#'     prior transition probabilities (row-major). Required when
#'     `numStates > 1`; ignored for 1-state models.
#'   emissMatrix (list of matrices): hyper-prior means for the emission
#'     distribution, one matrix per dependent variable.
#'   outputDir (str): directory in which to save fitted-chain RDS files.
#'   modelName (str): file-name prefix; the chain index and `sampleName`
#'     are appended.
#'   sampleName (str): file-name suffix identifying the cell (e.g.
#'     "drug_prompt_level_oud").
#'
#' Returns:
#'   list of mHMM: one fitted, burn-in-trimmed model object per chain.
FitMhmm <- function(dataSet, numStates, numVars, numIter, numBurn,
                    gammaMatrix = NULL, emissMatrix,
                    outputDir, modelName, sampleName) {

  emStart <- .EmStartValues(dataSet, numStates, numVars)
  hyperPriors <- .BuildHyperPriors(numStates, numVars, gammaMatrix,
                                   emissMatrix)

  for (attempt in seq_len(MAX_FIT_ATTEMPTS)) {
    cat("\nFitting", numStates, "state model, attempt", attempt, "of",
        MAX_FIT_ATTEMPTS, "\n")

    chainStarts <- replicate(NUM_CHAINS,
                             BuildJitteredStartValues(emStart, numStates,
                                                      numVars),
                             simplify = FALSE)

    chains <- .FitChainsInParallel(
      dataSet = dataSet,
      gen = list(m = numStates, n_dep = numVars),
      mcmc = list(J = numIter, burn_in = numBurn),
      chainStarts = chainStarts,
      hyperPriors = hyperPriors)

    diagnostics <- ModelDiagnostics(chains, numStates)
    cat("PSRF point estimates:\n")
    print(round(diagnostics$psrf, 4))
    cat("Multivariate PSRF per block:\n")
    print(round(diagnostics$mpsrf, 4))

    if (HasConverged(diagnostics)) {
      .SaveHmmChains(chains, outputDir, modelName, sampleName, numStates)
      return(chains)
    }
  }

  failedSampleName <- paste0(sampleName, FAILED_CHAIN_SUFFIX)
  .SaveHmmChains(chains, outputDir, modelName, failedSampleName, numStates)

  stop("The ", numStates, "-state model did not converge in ",
       MAX_FIT_ATTEMPTS, " attempts (every PSRF and mPSRF <= ",
       PSRF_THRESHOLD,
       "). The converged-chain files were left untouched; the final ",
       "attempt's chains were written to:\n  ",
       paste(HmmChainPaths(outputDir, modelName, failedSampleName,
                           numStates),
             collapse = "\n  "),
       "\nInspect those for label switching before raising numIter, ",
       "numBurn, or MAX_FIT_ATTEMPTS.", call. = FALSE)
}


################################################################################
##                                                                            ##
##                          CONVERGENCE CHECKING                              ##
##                                                                            ##
################################################################################

#' Gelman-Rubin diagnostic across chains for one set of MCMC draws.
#'
#' `autoburnin = FALSE` because burn_custom() has already stripped burn-in
#' by the time draws reach here; coda's default would silently discard the
#' first half of the retained draws again and diagnose a different sample
#' than the one used for inference.
#'
#' Args:
#'   drawMatrices (list of matrix): one matrix of draws per chain, all with
#'     the same columns.
#'
#' Returns:
#'   gelman.diag: object whose $psrf has one row per parameter, with
#'     columns "Point est." and "Upper C.I.", and whose $mpsrf holds the
#'     multivariate PSRF (NULL for a single-parameter block).
GelmanDiagAcrossChains <- function(drawMatrices) {
  coda::gelman.diag(coda::mcmc.list(lapply(drawMatrices, coda::mcmc)),
                    autoburnin = FALSE,
                    multivariate = TRUE)
}

#' Fail loudly when a block's draws are not a named matrix. Single-column
#' blocks that were allowed to collapse to a vector produce PSRFs labeled
#' with the wrong parameter name rather than an error, so this is checked
#' where the chain objects enter the diagnostics.
#' Internal.
.StopIfNotNamedDrawMatrix <- function(drawMatrices, blockName) {
  isNamedMatrix <- vapply(drawMatrices, function(draws) {
    is.matrix(draws) && !is.null(colnames(draws))
  }, logical(1))
  if (all(isNamedMatrix)) {
    return(invisible(NULL))
  }
  stop("Draws for block '", blockName, "' are not named matrices in ",
       "chain(s) ", paste(which(!isNamedMatrix), collapse = ", "),
       ". A single-column block has probably been dropped to a vector.",
       call. = FALSE)
}

#' Group a model's group-level draws into the blocks that are diagnosed
#' together: the transition intercepts, and each dependent variable's
#' emission means. A one-state model has no transition matrix.
#' Internal.
#'
#' Args:
#'   modelChains (list of mHMM): fitted, burn-in-stripped chains.
#'   numStates (int): number of hidden states.
#'
#' Returns:
#'   list: named blocks, each a list of one draw matrix per chain.
.ChainDrawBlocks <- function(modelChains, numStates) {
  depIndices <- seq_along(modelChains[[1]]$emiss_mu_bar)
  blocks <- lapply(depIndices, function(depIndex) {
    lapply(modelChains, function(chain) chain$emiss_mu_bar[[depIndex]])
  })
  names(blocks) <- paste0("dep", depIndices)

  if (numStates > 1) {
    gammaBlock <- lapply(modelChains, function(chain) chain$gamma_int_bar)
    blocks <- c(list(gamma = gammaBlock), blocks)
  }

  for (blockName in names(blocks)) {
    .StopIfNotNamedDrawMatrix(blocks[[blockName]], blockName)
  }
  blocks
}

#' Gelman-Rubin diagnostics for every block of a fitted model.
#' Internal.
#'
#' Args:
#'   modelChains (list of mHMM): fitted, burn-in-stripped chains.
#'   numStates (int): number of hidden states.
#'
#' Returns:
#'   list of gelman.diag: one per block, named by block.
.BlockGelmanDiags <- function(modelChains, numStates) {
  blocks <- .ChainDrawBlocks(modelChains, numStates)
  stats::setNames(lapply(blocks, GelmanDiagAcrossChains), names(blocks))
}

#' Point-estimate PSRF for every group-level parameter of a fitted model.
#' This is the quantity the convergence gate is applied to.
#'
#' Args:
#'   modelChains (list of mHMM): fitted, burn-in-stripped chains.
#'   numStates (int): number of hidden states.
#'
#' Returns:
#'   list: `psrf`, the named PSRF point estimate of every group-level
#'     parameter, and `mpsrf`, one multivariate PSRF per block (NA for a
#'     block holding a single parameter, which is the shape of every
#'     emission block in a one-state model).
ModelDiagnostics <- function(modelChains, numStates) {
  blockDiags <- .BlockGelmanDiags(modelChains, numStates)

  psrfs <- unlist(lapply(names(blockDiags), function(blockName) {
    # Names come from rownames, not from the extracted column: a block
    # holding one parameter yields a single-row psrf, and `[, "Point est."]`
    # drops to an unnamed scalar.
    blockPsrfs <- blockDiags[[blockName]]$psrf
    stats::setNames(blockPsrfs[, "Point est."],
                    paste0(blockName, "_", rownames(blockPsrfs)))
  }))

  if (any(!is.finite(psrfs))) {
    stop("PSRF is not finite for: ",
         paste(names(psrfs)[!is.finite(psrfs)], collapse = ", "),
         ". This usually means a parameter has no variance within a chain.",
         call. = FALSE)
  }

  mpsrfs <- vapply(blockDiags, function(blockDiag) {
    if (is.null(blockDiag$mpsrf)) NA_real_ else blockDiag$mpsrf
  }, numeric(1))

  list(psrf = psrfs, mpsrf = mpsrfs)
}

#' Every diagnostic the convergence gate is applied to, as one named
#' vector. Multivariate PSRFs are prefixed so they cannot be confused with
#' the per-parameter ones, and blocks whose multivariate statistic is
#' undefined are dropped rather than treated as failures. A one-state model
#' has none defined at all, and is returned early because paste0() on a
#' zero-length vector yields a length-one string rather than nothing.
#' Internal.
.GatedDiagnostics <- function(diagnostics) {
  mpsrfs <- diagnostics$mpsrf[!is.na(diagnostics$mpsrf)]
  if (length(mpsrfs) == 0) {
    return(diagnostics$psrf)
  }
  c(diagnostics$psrf, stats::setNames(mpsrfs, paste0("mpsrf_", names(mpsrfs))))
}

#' Has a model cleared the convergence gate?
#'
#' Args:
#'   diagnostics (list): output of ModelDiagnostics().
#'
#' Returns:
#'   logical: TRUE when every PSRF point estimate and every defined
#'     multivariate PSRF is at or below PSRF_THRESHOLD.
HasConverged <- function(diagnostics) {
  all(.GatedDiagnostics(diagnostics) <= PSRF_THRESHOLD)
}

#' Check chain convergence for the group-level transition probabilities.
#' Prints the Gelman-Rubin R-hat statistics for the transition intercepts.
#'
#' Args:
#'   outputObject (list of mHMM): list of fitted chains (length NUM_CHAINS).
#'
#' Returns:
#'   data.frame: long-format gamma_prob_bar samples with columns
#'     iter, chain, state, value.
HmmCheckTrans <- function(outputObject) {
  print(GelmanDiagAcrossChains(lapply(outputObject, function(chain) {
    chain$gamma_int_bar
  })))

  do.call(rbind, lapply(seq_along(outputObject), function(c) {
    outputObject[[c]]$gamma_prob_bar %>%
      as.data.frame() %>%
      dplyr::mutate(iter = dplyr::row_number(),
                    chain = paste0("chain_", c)) %>%
      tidyr::gather(state, value, -iter, -chain)
  }))
}

#' Check chain convergence for the group-level emission means. Prints the
#' Gelman-Rubin R-hat statistics per dependent variable.
#'
#' Args:
#'   outputObject (list of mHMM): list of fitted chains.
#'   numVars (int): number of dependent variables.
#'
#' Returns:
#'   data.frame: long-format emiss_mu_bar samples with columns
#'     iter, chain, dep, mu, value.
HmmCheckEmiss <- function(outputObject, numVars) {
  print(lapply(seq_len(numVars), function(q) {
    GelmanDiagAcrossChains(lapply(outputObject, function(chain) {
      chain$emiss_mu_bar[[q]]
    }))
  }))

  do.call(rbind, lapply(seq_along(outputObject), function(c) {
    do.call(rbind, lapply(seq_along(outputObject[[c]]$emiss_mu_bar), function(q) {
      outputObject[[c]]$emiss_mu_bar[[q]] %>%
        as.data.frame() %>%
        dplyr::mutate(iter = dplyr::row_number(),
                      dep = names(outputObject[[c]]$emiss_mu_bar)[q],
                      chain = paste0("chain_", c)) %>%
        tidyr::gather(mu, value, -iter, -chain, -dep)
    }))
  }))
}


################################################################################
##                                                                            ##
##                       PARAMETER SUMMARIES (HDIS)                           ##
##                                                                            ##
################################################################################

#' Compute group-level transition probability means and 95% HDIs across all
#' chains pooled.
#'
#' Args:
#'   markovObject (list of mHMM): list of fitted chains.
#'
#' Returns:
#'   tibble: one row per state-to-state transition with columns
#'     state, mean, hdiLow, hdiHigh.
HmmTransMeansHdis <- function(markovObject) {
  gamma_prob_bar <- do.call(rbind, lapply(seq_along(markovObject), function(c) {
    markovObject[[c]]$gamma_prob_bar %>%
      as.data.frame() %>%
      dplyr::mutate(iter = dplyr::row_number(),
                    chain = paste0("chain_", c)) %>%
      tidyr::gather(state, value, -iter, -chain)
  }))

  result <- gamma_prob_bar %>%
    dplyr::summarize(.by = c("state"),
                     mean = round(mean(value), 2),
                     hdiLow = round(
                       bayestestR::hdi(value, ci = HDI_PROB)[[2]], 2),
                     hdiHigh = round(
                       bayestestR::hdi(value, ci = HDI_PROB)[[3]], 2))
  print(result)
  result
}

#' Compute group-level emission means and 95% HDIs across all chains pooled.
#'
#' Args:
#'   markovObject (list of mHMM): list of fitted chains.
#'
#' Returns:
#'   tibble: one row per (dependent variable, state mean) cell with columns
#'     dep, mu, mean, hdiLow, hdiHigh.
HmmEmissMeansHdis <- function(markovObject) {
  emiss_mu_bar <- do.call(rbind, lapply(seq_along(markovObject), function(c) {
    do.call(rbind, lapply(seq_along(markovObject[[c]]$emiss_mu_bar), function(q) {
      markovObject[[c]]$emiss_mu_bar[[q]] %>%
        as.data.frame() %>%
        dplyr::mutate(iter = dplyr::row_number(),
                      dep = names(markovObject[[c]]$emiss_mu_bar)[q],
                      chain = paste0("chain_", c)) %>%
        tidyr::gather(mu, value, -iter, -chain, -dep)
    }))
  }))

  result <- emiss_mu_bar %>%
    dplyr::summarize(.by = c("dep", "mu"),
                     mean = round(mean(value), 2),
                     hdiLow = round(
                       bayestestR::hdi(value, ci = HDI_PROB)[[2]], 2),
                     hdiHigh = round(
                       bayestestR::hdi(value, ci = HDI_PROB)[[3]], 2))
  print(result)
  result
}


################################################################################
##                                                                            ##
##                          STATE IDENTIFICATION                              ##
##                                                                            ##
##  mHMM numbers its states arbitrarily: which of the two comes back as       ##
##  state 1 depends on the starting values and can flip between refits.       ##
##  Downstream code therefore asks which state is the craving state rather    ##
##  than assuming a fixed numbering.                                          ##
##                                                                            ##
##  Two criteria answer that, tried in order: the emission means, and         ##
##  failing those, state persistence. See IdentifyCravingState().             ##
##                                                                            ##
################################################################################

# State indices of a two-state model. The craving/baseline distinction is
# only defined for m = 2, which is what every substantive model here fits.
TWO_STATE_INDICES <- c(1L, 2L)

# Prefixes mHMM uses for the per-state parameter names: emission means
# arrive as `mu_<state>` and transition-matrix cells as `S<from>toS<to>`.
MU_COLUMN_PREFIX <- "mu_"
STATE_CODE_PREFIX <- "S"

# Prefix of the state-probability columns vit_mHMM_custom() writes.
STATE_PROB_PREFIX <- "pr_state_"

# Values of the `state` column once it has been labeled. Baseline is the
# first factor level, and so the reference level of any model that uses it.
STATE_NAME_BASELINE <- "baseline"
STATE_NAME_CRAVING  <- "craving"


#' The state that is not the craving state.
#' Internal.
#'
#' Args:
#'   cravingState (int): 1 or 2.
#'
#' Returns:
#'   int: the other state index.
.BaselineState <- function(cravingState) {
  setdiff(TWO_STATE_INDICES, cravingState)
}

#' Names of the self-transition cells of a two-state model, state 1 first.
#' Internal.
#'
#' Returns:
#'   character: c("S1toS1", "S2toS2").
.SelfTransitionNames <- function() {
  stateCodes <- paste0(STATE_CODE_PREFIX, TWO_STATE_INDICES)
  paste0(stateCodes, "to", stateCodes)
}

#' Emission posterior means reshaped to one row per dependent variable.
#' Internal.
#'
#' Args:
#'   emissSummary (tibble): output of HmmEmissMeansHdis().
#'
#' Returns:
#'   tibble: columns dep, first, second -- the state-1 and state-2 means.
.EmissionMeansByState <- function(emissSummary) {
  muColumns <- paste0(MU_COLUMN_PREFIX, TWO_STATE_INDICES)
  emissSummary %>%
    dplyr::select(dplyr::all_of(c("dep", "mu", "mean"))) %>%
    tidyr::pivot_wider(names_from = "mu", values_from = "mean") %>%
    dplyr::rename(first  = !!rlang::sym(muColumns[1]),
                  second = !!rlang::sym(muColumns[2]))
}

#' Posterior mean self-transition probability of each state, state 1 first.
#' Internal.
#'
#' Args:
#'   transSummary (tibble): output of HmmTransMeansHdis().
#'
#' Returns:
#'   numeric: two self-transition means, in state order.
.SelfTransitionMeans <- function(transSummary) {
  vapply(.SelfTransitionNames(),
         function(cell) transSummary$mean[transSummary$state == cell],
         numeric(1))
}

#' Reject an emission summary that IdentifyCravingState() cannot read.
#' Internal.
#'
#' Args:
#'   emissSummary (tibble): purported output of HmmEmissMeansHdis().
#'
#' Returns:
#'   NULL, invisibly. Called for the error.
.StopIfNotTwoStateEmissSummary <- function(emissSummary) {
  missingColumns <- setdiff(c("dep", "mu", "mean"), names(emissSummary))
  if (length(missingColumns) > 0) {
    stop("The emission summary is missing the column(s) ",
         paste(missingColumns, collapse = ", "),
         ". Pass the output of HmmEmissMeansHdis().", call. = FALSE)
  }
  expectedMu <- paste0(MU_COLUMN_PREFIX, TWO_STATE_INDICES)
  if (!setequal(emissSummary$mu, expectedMu)) {
    stop("The craving state is only defined for a two-state model, but the ",
         "emission summary holds the state means ",
         paste(sort(unique(emissSummary$mu)), collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(NULL)
}

#' Reject a transition summary that IdentifyCravingState() cannot read.
#' Internal.
#'
#' Args:
#'   transSummary (tibble): purported output of HmmTransMeansHdis().
#'
#' Returns:
#'   NULL, invisibly. Called for the error.
.StopIfNotTwoStateTransSummary <- function(transSummary) {
  missingColumns <- setdiff(c("state", "mean"), names(transSummary))
  if (length(missingColumns) > 0) {
    stop("The transition summary is missing the column(s) ",
         paste(missingColumns, collapse = ", "),
         ". Pass the output of HmmTransMeansHdis().", call. = FALSE)
  }
  missingCells <- setdiff(.SelfTransitionNames(), transSummary$state)
  if (length(missingCells) > 0) {
    stop("The transition summary does not hold the self-transition(s) ",
         paste(missingCells, collapse = ", "),
         ", so state persistence cannot be compared.", call. = FALSE)
  }
  invisible(NULL)
}

#' Craving state per the emission criterion: the state whose posterior mean
#' is higher on *every* emission variable.
#' Internal.
#'
#' Args:
#'   emissSummary (tibble): output of HmmEmissMeansHdis().
#'
#' Returns:
#'   int: 1 or 2, or NA_integer_ when neither state dominates the other on
#'     all variables.
.CravingStateFromEmissions <- function(emissSummary) {
  stateMeans <- .EmissionMeansByState(emissSummary)

  if (all(stateMeans$first > stateMeans$second)) {
    return(TWO_STATE_INDICES[1])
  }
  if (all(stateMeans$second > stateMeans$first)) {
    return(TWO_STATE_INDICES[2])
  }
  NA_integer_
}

#' Craving state per the persistence criterion: the less sticky state, the
#' one whose posterior mean probability of remaining in itself is lower.
#' Internal.
#'
#' Args:
#'   transSummary (tibble): output of HmmTransMeansHdis().
#'
#' Returns:
#'   int: 1 or 2, or NA_integer_ when the two self-transition means are
#'     equal.
.CravingStateFromPersistence <- function(transSummary) {
  selfTransitions <- .SelfTransitionMeans(transSummary)

  if (selfTransitions[1] < selfTransitions[2]) {
    return(TWO_STATE_INDICES[1])
  }
  if (selfTransitions[2] < selfTransitions[1]) {
    return(TWO_STATE_INDICES[2])
  }
  NA_integer_
}

#' Render both criteria's numbers for the error IdentifyCravingState()
#' raises when neither decides.
#' Internal.
#'
#' Args:
#'   emissSummary (tibble): output of HmmEmissMeansHdis().
#'   transSummary (tibble): output of HmmTransMeansHdis().
#'
#' Returns:
#'   str: one line per emission variable, then one for the self-transitions.
.FormatStateComparison <- function(emissSummary, transSummary) {
  stateMeans <- .EmissionMeansByState(emissSummary)
  selfTransitions <- .SelfTransitionMeans(transSummary)
  selfNames <- .SelfTransitionNames()

  emissionLines <- paste0("  ", stateMeans$dep, ": ",
                          MU_COLUMN_PREFIX, TWO_STATE_INDICES[1], " = ",
                          stateMeans$first, ", ",
                          MU_COLUMN_PREFIX, TWO_STATE_INDICES[2], " = ",
                          stateMeans$second,
                          collapse = "\n")
  transitionLine <- paste0("  ", selfNames[1], " = ", selfTransitions[1],
                           ", ", selfNames[2], " = ", selfTransitions[2])
  paste(emissionLines, transitionLine, sep = "\n")
}

#' Identify which state of a fitted two-state HMM is the craving state.
#'
#' Two criteria are tried in order. The emission criterion is primary: a
#' state is the craving state when its posterior mean is higher than the
#' other state's on *every* emission variable. When neither state dominates
#' the other on all of them -- higher urge but lower value, say -- the
#' persistence criterion decides instead: the craving state is the less
#' sticky of the two, the one with the lower posterior mean probability of
#' transitioning back to itself. Only when both are indecisive does this
#' error rather than pick a state.
#'
#' The emission criterion is checked first because it defines craving in
#' terms of what a craving episode *is* -- elevated urge and elevated value
#' -- where persistence only describes how a state behaves over time. So
#' the two are never weighed against each other: if the emission means
#' separate the states, persistence is not consulted at all.
#'
#' Both summaries pool all chains, which presumes they agree on state
#' labeling; the PSRF gate in HasConverged() is what licenses that, so
#' identify states only for a model that has cleared it.
#'
#' Args:
#'   emissSummary (tibble): output of HmmEmissMeansHdis(), with columns
#'     dep, mu, and mean.
#'   transSummary (tibble): output of HmmTransMeansHdis(), with columns
#'     state and mean.
#'
#' Returns:
#'   int: 1 or 2, the index of the craving state.
IdentifyCravingState <- function(emissSummary, transSummary) {
  .StopIfNotTwoStateEmissSummary(emissSummary)
  .StopIfNotTwoStateTransSummary(transSummary)

  cravingState <- .CravingStateFromEmissions(emissSummary)
  if (!is.na(cravingState)) {
    return(cravingState)
  }

  cravingState <- .CravingStateFromPersistence(transSummary)
  if (!is.na(cravingState)) {
    message("The emission means do not separate the states; the craving ",
            "state was identified by its lower self-transition ",
            "probability instead.")
    return(cravingState)
  }

  stop("Neither criterion identifies a craving state: no state has a higher ",
       "posterior mean on every emission variable, and the two ",
       "self-transition probabilities are equal.\n",
       .FormatStateComparison(emissSummary, transSummary),
       call. = FALSE)
}

#' Map each state code of a fitted model to its display label.
#'
#' Args:
#'   cravingState (int): output of IdentifyCravingState().
#'   cravingLabel (str): display label for the craving state, e.g.
#'     "Drug Craving".
#'   baselineLabel (str): display label for the baseline state.
#'
#' Returns:
#'   named character: labels named with the state codes ("S1", "S2"), the
#'     baseline state first. This is the order the table builders render.
HmmStateLabels <- function(cravingState, cravingLabel,
                           baselineLabel = "Baseline") {
  stateLabels <- c(baselineLabel, cravingLabel)
  names(stateLabels) <- paste0(STATE_CODE_PREFIX,
                               c(.BaselineState(cravingState), cravingState))
  stateLabels
}

#' Replace mHMM's arbitrary state numbering in a decoded state table with
#' the craving/baseline naming.
#'
#' Args:
#'   stateProbs (tibble): output of BindChainStateProbs(), with a `state`
#'     column and one `pr_state_<i>` column per state.
#'   cravingState (int): output of IdentifyCravingState().
#'
#' Returns:
#'   tibble: as `stateProbs`, but with the probability columns renamed to
#'     pCraving and pBaseline and `state` recoded to a factor over
#'     c(STATE_NAME_BASELINE, STATE_NAME_CRAVING).
LabelStateProbs <- function(stateProbs, cravingState) {
  cravingColumn  <- paste0(STATE_PROB_PREFIX, cravingState)
  baselineColumn <- paste0(STATE_PROB_PREFIX, .BaselineState(cravingState))

  stateProbs %>%
    dplyr::rename(pCraving  = !!rlang::sym(cravingColumn),
                  pBaseline = !!rlang::sym(baselineColumn)) %>%
    dplyr::mutate(state = factor(
      dplyr::if_else(state == cravingState,
                     STATE_NAME_CRAVING, STATE_NAME_BASELINE),
      levels = c(STATE_NAME_BASELINE, STATE_NAME_CRAVING)))
}


################################################################################
##                                                                            ##
##                         BIC MODEL COMPARISON                               ##
##                                                                            ##
################################################################################

#' Compute the per-participant BIC for a single fitted chain.
#'
#' Internal helper for HmmBicDiff.
#'
#' Args:
#'   chain (mHMM): a single fitted, burn-in-stripped chain.
#'
#' Returns:
#'   numeric: vector of length n_subj giving each participant's BIC.
.ComputeChainParticipantBic <- function(chain) {
  input <- chain$input
  logLikelihood <- vapply(seq_len(input$n_subj), function(s) {
    median(chain$PD_subj[[s]]$log_likl[, 1])
  }, numeric(1))
  nPar <- input$m * input$n_dep * 2 + (input$m - 1) * input$m
  nPar * log(input$n_vary) - 2 * logLikelihood
}

#' Compute the mean BIC difference (two-state minus one-state) per participant,
#' averaged across chains. Prints the per-model and difference summaries.
#'
#' Args:
#'   oneStateObject (list of mHMM): one-state model chains.
#'   twoStateObject (list of mHMM): two-state model chains.
#'
#' Returns:
#'   numeric: mean BIC difference across participants (two-state minus
#'     one-state).
HmmBicDiff <- function(oneStateObject, twoStateObject) {
  oneStateBicMatrix <- do.call(cbind, lapply(seq_along(oneStateObject),
                                             function(c) {
    .ComputeChainParticipantBic(oneStateObject[[c]])
  }))
  twoStateBicMatrix <- do.call(cbind, lapply(seq_along(twoStateObject),
                                             function(c) {
    .ComputeChainParticipantBic(twoStateObject[[c]])
  }))

  oneStateBic <- rowMeans(oneStateBicMatrix)
  twoStateBic <- rowMeans(twoStateBicMatrix)
  bicDiff <- twoStateBic - oneStateBic

  print(paste0("Mean BIC for 1-state model: ", round(mean(oneStateBic), 2)))
  print(paste0("Mean BIC for 2-state model: ", round(mean(twoStateBic), 2)))
  print(paste0("Mean BIC difference: ",        round(mean(bicDiff),       2)))

  mean(bicDiff)
}


################################################################################
##                                                                            ##
##                       VITERBI / STATE-PROB HELPERS                         ##
##                                                                            ##
################################################################################

#' Run Viterbi decoding on every chain of a fitted multi-chain HMM and
#' bind the resulting state-probability tables together. Each chain's
#' decoded sequence is stamped with a sequential per-participant occasion
#' counter (1, 2, 3, ...) and the chain index. Use the returned data
#' frame's `occasion` column when joining state probabilities back to
#' their study day; see RunHmmCellAnalysis() for the join.
#'
#' Args:
#'   modelChains (list of mHMM): list of fitted, burn-in-stripped chains.
#'   dataMatrix (matrix): the same input matrix used to fit the model.
#'
#' Returns:
#'   tibble: long-format state-probability table with columns participant,
#'     occasion, chain, state, pr_state_1, pr_state_2.
BindChainStateProbs <- function(modelChains, dataMatrix) {
  perChain <- lapply(seq_along(modelChains), function(c) {
    vit_mHMM_custom(modelChains[[c]],
                    s_data = dataMatrix,
                    return_state_prob = TRUE) %>%
      dplyr::mutate(.by = c("subj"),
                    occasion = 1:dplyr::n(),
                    chain = c)
  })
  dplyr::bind_rows(perChain) %>%
    dplyr::rename(participant = subj)
}


################################################################################
##                                                                            ##
##                  FORKED mHMMbayes / simHMM INTERNALS                       ##
##                                                                            ##
##  Functions below are drop-in modifications of upstream package internals.  ##
##  Their snake_case names mirror the upstream signatures so that diffs       ##
##  against the source packages remain readable. Internals untouched except   ##
##  for the n_dep generalization in BuildCciEstimates further down.           ##
##                                                                            ##
################################################################################

# Get MAP estimates of transition probabilities (needed by vit_mHMM_custom).
# Unlike upstream, this takes no `burn_in` argument: the object handed in has
# already been through burn_custom(), so there is nothing left to discard.
obtain_gamma_custom <- function(object, level = "group") {
  if (!is.mHMM(object)) {
    stop("The input object used should be from the class mHMM, obtained by using the function mHMM.")
  }
  if (level != "group" & level != "subject") {
    stop("The specification at the input variable -level- should be set to either group or subject")
  }
  input <- object$input
  n_subj <- input$n_subj
  m <- input$m
  if (m == 1) {
    stop("obtain_gamma cannot be used when the number of states m equals 1; it's obsolete (the transition probability matrix always equals 1).")
  }
  n_dep <- input$n_dep
  est <- matrix(, ncol = m, nrow = m)
  colnames(est) <- paste("To state", 1:m)
  rownames(est) <- paste("From state", 1:m)
  if (level == "group") {
    gamma_int <- matrix(apply(object$gamma_int_bar[ , ], 2, median), byrow = TRUE, ncol = m - 1,
                        nrow = m)
    est[] <- round(mHMMbayes::int_to_prob(gamma_int), 3)
    est_gamma <- est
  }
  if (level == "subject") {
    est_gamma <- rep(list(est), n_subj)
    names(est_gamma) <- paste("Subject", 1:n_subj)
    for (i in 1:n_subj) {
      gamma_int <- matrix(apply(object$gamma_int_subj[[i]][, ], 2, median), byrow = TRUE, ncol = m -
                            1, nrow = m)
      est_gamma[[i]][] <- round(mHMMbayes::int_to_prob(gamma_int),
                                3)
    }
  }
  class(est_gamma) <- append(class(est_gamma), "mHMM_gamma")
  est_gamma
}


################################################################################
##                                                                            ##
##                      FORWARD ALGORITHM (HELPERS)                           ##
##                                                                            ##
##  These four helpers are dependencies of vit_mHMM_custom.                   ##
##  The implementation is the categorical/continuous forward algorithm        ##
##  from Zucchini & MacDonald (2016), specialized to continuous emissions     ##
##  for this project. The Rcpp inner loop (`forward_alpha_cpp`) is identical  ##
##  to mHMMbayes' internal `cat_mult_fw_cpp`, named for what it computes:     ##
##  the algorithm is distribution-agnostic, and only how `allprobs` is        ##
##  computed differs by emission family.                                      ##
##                                                                            ##
################################################################################

#' Allocate an empty matrix. Used as a vapply-friendly initializer inside
#' vit_mHMM_custom.
#'
#' Args:
#'   rows (int): number of rows.
#'   cols (int): number of columns.
#'
#' Returns:
#'   matrix: numeric matrix of the requested shape, filled with NA.
dif_matrix <- function(rows, cols) {
  matrix(, ncol = cols, nrow = rows)
}

#' Predicate: is `x` an mHMM fitted-model object?
#'
#' Args:
#'   x: object to test.
#'
#' Returns:
#'   logical: TRUE if `x` inherits from "mHMM".
is.mHMM <- function(x) {
  inherits(x, "mHMM")
}

Rcpp::cppFunction('List forward_alpha_cpp(NumericMatrix allprobs, NumericMatrix gamma, int m, int n, NumericVector delta) {

            int i, t, k;
            NumericVector foo(m);
            NumericVector foo1(m);
            double sumfoo;
            NumericMatrix alpha_prob(m,n);
            double lscale;
            NumericMatrix lalpha(m, n);

            if(std::any_of(allprobs(0,_).cbegin(), allprobs(0,_).cend(), NumericVector::is_na)){
              foo = delta;
            } else {
              foo = delta * allprobs(0,_);
            }
            sumfoo = 0;
            for (i = 0; i < m; i++){
            sumfoo += foo[i];
            }
            for (i = 0; i < m; i++){
            alpha_prob(i,0) = foo[i]/sumfoo;
            }
            lscale = log(sumfoo);
            for(i = 0; i < m; i++){
            lalpha(i, 0) = log(alpha_prob(i, 0)) + lscale;
            }

            for (t = 1; t < n; t++){
            for (i = 0; i < m; i++){
            foo1[i] = 0;
            for (k = 0; k < m; k++){
            foo1[i] += alpha_prob(k, (t - 1)) * gamma(k,i);
            }
            }
            if(std::any_of(allprobs(t,_).cbegin(), allprobs(t,_).cend(), NumericVector::is_na)){
              foo = foo1;
            } else {
              foo = foo1 * allprobs(t,_);
            }
            sumfoo = 0;
            for (i = 0; i < m; i++){
            sumfoo += foo[i];
            }
            for (i = 0; i < m; i++){
            alpha_prob(i,t) = foo[i]/sumfoo;
            }
            lscale = lscale + log(sumfoo);
            for(i = 0; i < m; i++){
            lalpha(i, t) = log(alpha_prob(i, t)) + lscale;
            }
            }

            return List::create(alpha_prob, lalpha);
            }')

#' For continuous-emission HMMs, build the (n_t x m) matrix of per-state
#' emission densities. For multivariate observations, returns the product
#' across dependent variables.
#'
#' Args:
#'   x (matrix): n_t x n_dep observation matrix.
#'   emiss (list): one m x 2 matrix per dependent variable. Column 1 is
#'     the per-state mean; column 2 is the per-state variance.
#'   n_dep (int): number of dependent variables.
#'
#' Returns:
#'   matrix: n_t x m matrix of emission densities (product across deps).
BuildEmissDensityMatrix <- function(x, emiss, n_dep) {
  inp <- rep(list(NULL), n_dep)
  for (q in seq_len(n_dep)) {
    inp[[q]] <- outer(x[, q],
                      Y = emiss[[q]][, 1],
                      FUN = dnorm,
                      sd = rep(sqrt(emiss[[q]][, 2]), each = dim(x)[1]))
  }
  Reduce("*", inp)
}

#' Forward probabilities for a continuous-emission HMM. Wraps the Rcpp
#' inner loop in `forward_alpha_cpp`.
#'
#' Args:
#'   x (matrix): n_t x n_dep observation matrix.
#'   m (int): number of states.
#'   emiss (list): per-dep m x 2 emission parameter matrices.
#'   n_dep (int): number of dependent variables.
#'   gamma (matrix): m x m transition probability matrix.
#'   delta (numeric or NULL): initial-state distribution. If NULL, the
#'     stationary distribution of `gamma` is used.
#'
#' Returns:
#'   list: forward-probability output from `forward_alpha_cpp`:
#'     element 1 is the m x n alpha_prob matrix; element 2 is the
#'     scaled log-alpha matrix.
cont_mult_fw_r_to_cpp <- function(x, m, emiss, n_dep, gamma, delta = NULL) {
  if (is.null(delta)) {
    delta <- solve(t(diag(m) - gamma + 1), rep(1, m))
  }
  n <- dim(x)[1]
  allprobs <- BuildEmissDensityMatrix(x = x, emiss = emiss, n_dep = n_dep)
  forward_alpha_cpp(allprobs = allprobs, gamma = gamma,
                    m = m, n = n, delta = delta)
}

# Viterbi decoding for fitted mHMM objects. Unlike upstream, this takes no
# `burn_in` argument: the object handed in has already been through
# burn_custom(), so there is nothing left to discard.
vit_mHMM_custom <- function(object, s_data, return_state_prob = FALSE) {
  message("Please note that the output format is changed from wide to long format to facilitate aditionally returning the state probabilities, see the section 'Value' in the help file for more information.")
  if (!is.mHMM(object)) {
    stop("The input object used should be from the class mHMM, obtained by using the function mHMM.")
  }
  if (sum(objects(object$PD_subj[[1]]) %in% "log_likl") !=
      1) {
    stop("The input object is created using an earlier version of the mHMMbayes package. Please re-run the function mHMM with the current package version, or post-process the object using the earlier version of the package.")
  }
  input <- object$input
  data_distr <- input$data_distr
  id <- unique(s_data[, 1])
  n_subj <- length(id)
  if (length(object$PD_subj) != n_subj) {
    stop("s_data used should be from the same subjects used for creating the object in mHMM.\n         The number of subjects in the datasets are not the same.")
  }
  n_vary <- input$n_vary
  state_seq <- lapply(n_vary, dif_matrix, cols = 2)
  probs <- vector(mode = "list", length = n_subj)
  n_dep <- input$n_dep
  m <- input$m
  if (m == 1) {
    stop("The viterbi algorithm is redundant for models with only 1 state")
  }
  if (data_distr != "continuous") {
    stop("This pipeline only supports continuous emissions; got data_distr = '",
         data_distr, "'.")
  }
  est_emiss <- rep(list(rep(list(matrix(NA_real_, nrow = m,
                                        ncol = 2)), n_dep)), n_subj)
  for (s in 1:n_subj) {
    for (q in 1:n_dep) {
      est_emiss[[s]][[q]][] <- matrix(round(c(apply(object$PD_subj[[s]]$cont_emiss[, ((q - 1) * m + 1):(q * m)], 2, median),
                                              apply(object$PD_subj[[s]]$cont_emiss[, (n_dep * m + (q - 1) * m + 1):(n_dep * m + q * m)], 2, median)), 3), ncol = 2,
                                      nrow = m)
    }
  }
  est_gamma <- obtain_gamma_custom(object, level = "subject")
  for (s in 1:n_subj) {
    emiss <- est_emiss[[s]]
    gamma <- est_gamma[[s]]
    probs[[s]] <- cont_mult_fw_r_to_cpp(x = as.matrix(s_data[s_data[,
                                                                    1] == id[s], ][, -1], ncol = n_dep), m = m,
                                        emiss = emiss, n_dep = n_dep, gamma = gamma)[[1]]
    state_seq[[s]][, 1] <- id[s]
    state_seq[[s]][, 2] <- apply(probs[[s]], 2, which.max)
  }
  state_seq_m <- do.call(rbind, state_seq)
  colnames(state_seq_m) <- c("subj", "state")
  if (return_state_prob == TRUE) {
    probs <- sapply(probs, t, simplify = FALSE)
    probs <- do.call(rbind, probs)
    colnames(probs) <- paste0("pr_state_", 1:m)
    state_seq_m <- cbind(state_seq_m, probs)
  }
  as.data.frame(state_seq_m)
}


################################################################################
##                                                                            ##
##                          MAP / CCI POST-PROCESSING                         ##
##                                                                            ##
################################################################################

#' Attach a `$median` slot to one entry of an mHMM-output list, treating
#' bare matrices as if they were a list with a `$data` element so the
#' median-extraction logic is uniform.
#'
#' Internal helper.
.AttachMedian <- function(x) {
  if (!is.list(x)) {
    x <- list(data = x)
  }
  x$median <- apply(x$data, 2, median, na.rm = TRUE)
  x
}

#' Compute MAP (median-of-posterior) estimates for every parameter family
#' in a fitted mHMM object and attach them under `modelOutput$map`.
#'
#' Args:
#'   modelOutput (mHMM): a single fitted chain.
#'
#' Returns:
#'   list: the contents of `modelOutput$map` after MAP attachment.
BuildMapEstimates <- function(modelOutput) {
  modelOutput$map$gamma_prob_bar$median <- apply(modelOutput$gamma_prob_bar,
                                                 2, median, na.rm = TRUE)
  modelOutput$map$gamma_int_bar$median <- apply(modelOutput$gamma_int_bar,
                                                2, median, na.rm = TRUE)
  modelOutput$map$gamma_V_int_bar$median <- apply(modelOutput$gamma_V_int_bar,
                                                  2, median, na.rm = TRUE)

  modelOutput$map$emiss_prob_bar  <- lapply(modelOutput$emiss_mu_bar,    .AttachMedian)
  modelOutput$map$emiss_mu_bar    <- lapply(modelOutput$emiss_mu_bar,    .AttachMedian)
  modelOutput$map$emiss_varmu_bar <- lapply(modelOutput$emiss_varmu_bar, .AttachMedian)

  modelOutput$map$PD_subj <- lapply(modelOutput$PD_subj, function(x) {
    x$median <- apply(x$cont_emiss, 2, median, na.rm = TRUE)
    x
  })

  modelOutput$map$gamma_int_subj <- lapply(modelOutput$gamma_int_subj, .AttachMedian)

  modelOutput$map
}

#' Compute 95% highest-density credible-interval bounds for every parameter
#' family in a fitted mHMM object, for any number of dependent variables.
#'
#' Args:
#'   modelOutput (mHMM): a single fitted chain.
#'
#' Returns:
#'   list: the contents of `modelOutput$cci` after CCI attachment. Each
#'     `CCI_95` matrix has the HDI lower bound in row 1 and the upper bound
#'     in row 2.
BuildCciEstimates <- function(modelOutput) {
  ColCci <- function(matrixParam) {
    apply(matrixParam, 2, function(x) {
      # hdi() drops NA draws itself, as quantile(na.rm = TRUE) did before.
      interval <- bayestestR::hdi(x, ci = HDI_PROB)
      c(interval$CI_low, interval$CI_high)
    })
  }

  modelOutput$cci$gamma_prob_bar$CCI_95  <- ColCci(modelOutput$gamma_prob_bar)
  modelOutput$cci$gamma_int_bar$CCI_95   <- ColCci(modelOutput$gamma_int_bar)
  modelOutput$cci$gamma_V_int_bar$CCI_95 <- ColCci(modelOutput$gamma_V_int_bar)

  observationNames <- paste0("observation ",
                             seq_along(modelOutput$emiss_mu_bar))

  modelOutput$cci$emiss_prob_bar$CCI_95 <- lapply(seq_along(modelOutput$emiss_mu_bar),
                                                  function(x) ColCci(modelOutput$emiss_mu_bar[[x]]))
  names(modelOutput$cci$emiss_prob_bar$CCI_95) <- observationNames

  modelOutput$cci$emiss_mu_bar$CCI_95 <- lapply(seq_along(modelOutput$emiss_mu_bar),
                                                function(x) ColCci(modelOutput$emiss_mu_bar[[x]]))
  names(modelOutput$cci$emiss_mu_bar$CCI_95) <- observationNames

  modelOutput$cci$emiss_varmu_bar$CCI_95 <- lapply(seq_along(modelOutput$emiss_varmu_bar),
                                                   function(x) ColCci(modelOutput$emiss_varmu_bar[[x]]))
  names(modelOutput$cci$emiss_varmu_bar$CCI_95) <- observationNames

  modelOutput$cci$PD_subj$CCI_95 <- lapply(seq_along(modelOutput$PD_subj),
                                           function(x) ColCci(modelOutput$PD_subj[[x]]$cont_emiss))

  modelOutput$cci$gamma_int_subj$CCI_95 <- lapply(seq_along(modelOutput$gamma_int_subj),
                                                  function(x) ColCci(modelOutput$gamma_int_subj[[x]]))

  modelOutput$cci
}


################################################################################
##                                                                            ##
##                  SIMULATION-EVALUATION METRICS                             ##
##                                                                            ##
################################################################################

#' Aggregate group-level evaluation metrics (bias, RMSE, coverage, etc.)
#' across all per-replicate Monte Carlo `.rds` files.
#'
#' Adapted from get_all_metrics() in https://github.com/smildiner/bipolar
#' (MIT License, Copyright (c) 2023 Sebastian Mildiner Moraga); see
#' THIRD_PARTY_LICENSES.md. Changed to read replicate files in parallel.
#'
#' Used by `hmm_check_simulation.R` to compare recovered parameter
#' estimates against the known data-generating values. Reads each
#' replicate's bundle, extracts the relevant MAP and CCI entries, and
#' calls `simHMM::summarize_simulation_scenario` on each parameter.
#'
#' Args:
#'   outFiles (chr): vector of file names within `path`.
#'   path (str): directory prefix; defaults to the working directory.
#'   model: unused.
#'   gammaMap (matrix): m x m true transition matrix.
#'   gamma_var (matrix): true between-participant variance for gamma.
#'   emissMap (list): true per-dep emission means and variances.
#'   emiss_var (list): true between-participant variance for emissions.
#'   gammaVarIdx (int): indexer into the diagonal of gamma_V_int_bar.
#'
#' Note: also reads `m` and `n_dep` from the calling environment
#'   (hmm_check_simulation.R defines them at the top level).
#'
#' Returns:
#'   data.frame: one row per parameter with bias, relative bias,
#'   empirical SE, MSE, and coverage columns.
get_all_metrics_par <- function(out_files,
                                path = NULL,
                                model = NULL,
                                gamma_map = NULL,
                                gamma_var = NULL,
                                emiss_map = NULL,
                                emiss_var = NULL,
                                gamma_var_idx = NULL) {

  if (is.null(path)) {
    path <- paste0(getwd(), "/")
  }

  # True values
  true_gamma_int_bar   <- as.numeric(t(mHMMbayes::prob_to_int(gamma_map)))
  true_gamma_prob_bar  <- as.numeric(t(gamma_map))
  true_gamma_V_int_bar <- as.numeric(t(gamma_var))
  true_emiss_mu_bar    <- emiss_map
  true_emiss_varmu_bar <- emiss_var

  # MAP estimates pulled from each replicate file in parallel.
  gamma_int_bar <- do.call(rbind, pbmcapply::pbmclapply(out_files, function(out_file) readRDS(file.path(path, out_file))$map$gamma_int_bar[["median"]], mc.cores = parallel::detectCores() - 1))
  gamma_prob_bar <- do.call(rbind, pbmcapply::pbmclapply(out_files, function(out_file) readRDS(file.path(path, out_file))$map$gamma_prob_bar[["median"]], mc.cores = parallel::detectCores() - 1))
  gamma_V_int_bar <- do.call(rbind, pbmcapply::pbmclapply(out_files, function(out_file) readRDS(file.path(path, out_file))$map$gamma_V_int_bar[["median"]][gamma_var_idx], mc.cores = parallel::detectCores() - 1))

  # 95% credible intervals.
  gamma_int_bar_cci_lwr <- do.call(rbind, pbmcapply::pbmclapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$gamma_int_bar[["CCI_95"]][1, 1:2], mc.cores = parallel::detectCores() - 1))
  gamma_int_bar_cci_upr <- do.call(rbind, pbmcapply::pbmclapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$gamma_int_bar[["CCI_95"]][2, 1:2], mc.cores = parallel::detectCores() - 1))

  gamma_prob_bar_cci_lwr <- do.call(rbind, pbmcapply::pbmclapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$gamma_prob_bar[["CCI_95"]][seq(1, 2 * (m * m), 2)], mc.cores = parallel::detectCores() - 1))
  gamma_prob_bar_cci_upr <- do.call(rbind, pbmcapply::pbmclapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$gamma_prob_bar[["CCI_95"]][seq(2, 2 * (m * m), 2)], mc.cores = parallel::detectCores() - 1))

  gamma_V_int_bar_cci_lwr <- do.call(rbind, pbmcapply::pbmclapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$gamma_V_int_bar[["CCI_95"]][seq(1, length(readRDS(file.path(path, out_file))$cci$gamma_V_int_bar[["CCI_95"]]), 2)][gamma_var_idx], mc.cores = parallel::detectCores() - 1))
  gamma_V_int_bar_cci_upr <- do.call(rbind, pbmcapply::pbmclapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$gamma_V_int_bar[["CCI_95"]][seq(2, length(readRDS(file.path(path, out_file))$cci$gamma_V_int_bar[["CCI_95"]]), 2)][gamma_var_idx], mc.cores = parallel::detectCores() - 1))

  # Lists indexed by dependent variable.
  emiss_mu_bar    <- pbmcapply::pbmclapply(1:n_dep, function(ndep) do.call(rbind, lapply(out_files, function(out_file) readRDS(file.path(path, out_file))$map$emiss_mu_bar[[ndep]][["median"]])), mc.cores = parallel::detectCores() - 1)
  emiss_varmu_bar <- pbmcapply::pbmclapply(1:n_dep, function(ndep) do.call(rbind, lapply(out_files, function(out_file) readRDS(file.path(path, out_file))$map$emiss_varmu_bar[[ndep]][["median"]])), mc.cores = parallel::detectCores() - 1)

  emiss_mu_bar_cci_lwr <- pbmcapply::pbmclapply(1:n_dep, function(ndep) do.call(rbind, lapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$emiss_mu_bar[["CCI_95"]][[ndep]][1, 1:2])), mc.cores = parallel::detectCores() - 1)
  emiss_mu_bar_cci_upr <- pbmcapply::pbmclapply(1:n_dep, function(ndep) do.call(rbind, lapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$emiss_mu_bar[["CCI_95"]][[ndep]][2, 1:2])), mc.cores = parallel::detectCores() - 1)

  emiss_varmu_bar_cci_lwr <- pbmcapply::pbmclapply(1:n_dep, function(ndep) do.call(rbind, lapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$emiss_varmu_bar[["CCI_95"]][[ndep]][1, 1:2])), mc.cores = parallel::detectCores() - 1)
  emiss_varmu_bar_cci_upr <- pbmcapply::pbmclapply(1:n_dep, function(ndep) do.call(rbind, lapply(out_files, function(out_file) readRDS(file.path(path, out_file))$cci$emiss_varmu_bar[["CCI_95"]][[ndep]][2, 1:2])), mc.cores = parallel::detectCores() - 1)

  # Compute evaluation metrics per parameter row.
  gamma_int_bar_metrics     <- cbind(parameter = paste0("int_S", rep(1:m, each = m - 1), "toS", 2:m), do.call(rbind, lapply(1:(m * (m - 1)), function(i) simHMM::summarize_simulation_scenario(true_values = true_gamma_int_bar[i], simulated_values = gamma_int_bar[, i], lower_cci = gamma_int_bar_cci_lwr[, i], upper_cci = gamma_int_bar_cci_upr[, i]))))
  gamma_prob_bar_metrics    <- cbind(parameter = paste0("S", rep(1:m, each = m), "toS", 1:m), do.call(rbind, lapply(1:(m * m), function(i) simHMM::summarize_simulation_scenario(true_values = true_gamma_prob_bar[i], simulated_values = gamma_prob_bar[, i], lower_cci = gamma_prob_bar_cci_lwr[, i], upper_cci = gamma_prob_bar_cci_upr[, i]))))
  gamma_var_int_bar_metrics <- cbind(parameter = paste0("var_S", rep(1:m, each = m - 1), "toS", 2:m), do.call(rbind, lapply(1:(m * (m - 1)), function(i) simHMM::summarize_simulation_scenario(true_values = true_gamma_V_int_bar[i], simulated_values = gamma_V_int_bar[, i], lower_cci = gamma_V_int_bar_cci_lwr[, i], upper_cci = gamma_V_int_bar_cci_upr[, i]))))
  emiss_mu_bar_metrics      <- do.call(rbind, lapply(1:n_dep, function(ndep) cbind(parameter = paste0("dep", ndep, "_mu", 1:m), do.call(rbind, lapply(1:m, function(s) simHMM::summarize_simulation_scenario(true_values = true_emiss_mu_bar[[ndep]][s], simulated_values = emiss_mu_bar[[ndep]][, s], lower_cci = emiss_mu_bar_cci_lwr[[ndep]][, s], upper_cci = emiss_mu_bar_cci_upr[[ndep]][, s]))))))
  emiss_var_bar_metrics     <- do.call(rbind, lapply(1:n_dep, function(ndep) cbind(parameter = paste0("dep", ndep, "_var", 1:m), do.call(rbind, lapply(1:m, function(s) simHMM::summarize_simulation_scenario(true_values = true_emiss_varmu_bar[[ndep]][s], simulated_values = emiss_varmu_bar[[ndep]][, s], lower_cci = emiss_varmu_bar_cci_lwr[[ndep]][, s], upper_cci = emiss_varmu_bar_cci_upr[[ndep]][, s]))))))

  dplyr::bind_rows(gamma_int_bar_metrics, gamma_prob_bar_metrics, gamma_var_int_bar_metrics, emiss_mu_bar_metrics, emiss_var_bar_metrics)
}
