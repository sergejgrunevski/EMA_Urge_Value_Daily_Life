################################################################################
##                                                                            ##
##                         HMM SIMULATION STUDY                               ##
##                                                                            ##
##  Functions behind the Drug HMM simulation study: MAP estimates of the      ##
##  data-generating parameters (hmm_posterior_predictive_check.R), the        ##
##  Monte Carlo refit of every simulated dataset                              ##
##  (hmm_monte_carlo_simulation.R), decoding of the refits                    ##
##  (hmm_check_simulation.R), and the decoding-accuracy summary (tables.R).   ##
##  Builds on hmm_code_resources.R.                                           ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                     DATA-GENERATING MAP ESTIMATES                          ##
##                                                                            ##
################################################################################

#' Compute MAP transition probabilities from a fitted chain. Forces each
#' row to sum to 1 by topping up the diagonal.
#'
#' Args:
#'   chain (mHMM): fitted HMM chain.
#'   m (int): number of states.
#'
#' Returns:
#'   matrix: m x m transition probability matrix.
ComputeGammaMap <- function(chain, m) {
    gammaMap <- mHMMbayes::int_to_prob(
        matrix(apply(chain$gamma_int_bar, 2, median),
               nrow = m, ncol = m - 1, byrow = TRUE))
    diag(gammaMap) <- diag(gammaMap) + (1 - rowSums(gammaMap))
    gammaMap
}

#' Compute MAP emission means and SDs from a fitted chain, one matrix
#' per dependent variable (m x 2: column 1 = mean, column 2 = SD).
#'
#' Args:
#'   chain (mHMM): fitted HMM chain.
#'   n_dep (int): number of dependent variables.
#'   m (int): number of states.
#'
#' Returns:
#'   list of matrices.
ComputeEmissMap <- function(chain, n_dep, m) {
    lapply(seq_len(n_dep), function(q) {
        matrix(c(apply(chain$emiss_mu_bar[[q]], 2, median),
                 apply(chain$emiss_sd_bar[[q]], 2, median)),
               nrow = m, ncol = 2, byrow = FALSE)
    })
}

#' Compute MAP between-participant variance for transition intercepts. Selects
#' the var_int_S*toS2 columns from gamma_V_int_bar.
ComputeGammaVarMap <- function(chain, m) {
    selected <- chain$gamma_V_int_bar %>%
        as.data.frame() %>%
        dplyr::select(paste0("var_int_S", seq_len(m), "toS2")) %>%
        na.omit()
    matrix(as.numeric(apply(selected, 2, median)),
           nrow = m, ncol = m - 1, byrow = TRUE)
}

#' Compute MAP between-participant variance for emission means.
ComputeEmissVarMuMap <- function(chain) {
    lapply(chain$emiss_varmu_bar, function(emiss) {
        emiss %>%
            as.data.frame() %>%
            na.omit() %>%
            dplyr::summarize(dplyr::across(dplyr::everything(), median)) %>%
            tidyr::gather(mu, value) %>%
            dplyr::select(value) %>%
            as.matrix()
    })
}


################################################################################
##                                                                            ##
##                       POSTERIOR PREDICTIVE DATASETS                        ##
##                                                                            ##
################################################################################

#' Simulate one posterior predictive dataset, retrying until mHMMbayes
#' returns one.
#'
#' sim_mHMM() occasionally fails on numerical issues with specific draws, so
#' a failed draw is retried from the same seed stream. Forked workers don't
#' inherit the session's seed; seeding each dataset makes the draws
#' reproducible and independent of the core count.
#'
#' Args:
#'   seed (int): seed for this dataset.
#'   simArgs (list): arguments passed to mHMMbayes::sim_mHMM().
#'
#' Returns:
#'   list: the sim_mHMM() output.
SimulatePpcDataset <- function(seed, simArgs) {
    set.seed(seed)
    simData <- NULL
    while (is.null(simData)) {
        try({
            simData <- do.call(mHMMbayes::sim_mHMM, simArgs)
        })
    }
    simData
}


################################################################################
##                                                                            ##
##                            MONTE CARLO REFIT                               ##
##                                                                            ##
##  The refit functions share one `refitSpec` list, built by the Monte        ##
##  Carlo script, with fields:                                                ##
##    numStates, numDeps (int): model shape.                                  ##
##    hyperPriors (list): output of .BuildHyperPriors().                      ##
##    gammaMap, emissMap: data-generating MAP estimates the chain start       ##
##      values are jittered around.                                           ##
##    datasets (list): the simulated datasets, one per replicate.             ##
##    seeds (int): one seed per replicate.                                    ##
##    outputDir (str): where replicate bundles are saved.                     ##
##                                                                            ##
################################################################################

#' How many worker processes this job may start.
#'
#' detectCores() reports every core on the compute node, but SLURM hands a
#' job only the cores it asked for, so using it directly oversubscribes a
#' shared node. Falls back to detectCores() when the variable is unset,
#' which is the case outside a SLURM allocation.
#'
#' Returns:
#'   int: number of cores to parallelize replicates across.
AvailableCoreCount <- function() {
    slurmCpus <- Sys.getenv("SLURM_CPUS_PER_TASK")
    if (nzchar(slurmCpus)) {
        return(as.integer(slurmCpus))
    }
    parallel::detectCores()
}

#' Where one replicate's saved bundle lives. The "_monte_carlo" suffix is
#' what hmm_check_simulation.R's file pattern matches on.
#'
#' Args:
#'   repIdx (int): replicate index.
#'   refitSpec (list): see the section header.
#'
#' Returns:
#'   str: path to that replicate's .rds file.
SimulationReplicatePath <- function(repIdx, refitSpec) {
    file.path(refitSpec$outputDir,
              paste0("drug_hmm_num_states_", refitSpec$numStates, "_rep_",
                     repIdx, "_monte_carlo.rds"))
}

#' Replicates without a saved fit. Also used to seed the retry loop, so a
#' restarted or requeued job resumes instead of refitting finished work.
#'
#' Args:
#'   refitSpec (list): see the section header.
#'
#' Returns:
#'   int: replicate indices that have no saved .rds file.
UnfittedReplicates <- function(refitSpec) {
    replicatePaths <- vapply(seq_along(refitSpec$datasets),
                             SimulationReplicatePath, character(1),
                             refitSpec = refitSpec)
    which(!file.exists(replicatePaths))
}

#' Build one start-value set per chain by jittering the data-generating MAP
#' solution, so the chains of a replicate begin from different points.
#' Drawn once per replicate and reused across attempts.
#' Internal.
#'
#' Args:
#'   refitSpec (list): see the section header.
#'
#' Returns:
#'   list: NUM_CHAINS start-value lists, in the layout mHMM expects.
.ReplicateChainStarts <- function(refitSpec) {
    # BuildJitteredStartValues() indexes `means` and `sds` per dependent
    # variable and expects one per-state vector each, matching what
    # .EmStartValues() returns. Flattening them here would hand it a scalar
    # per dependent variable, which recycles into identical start values for
    # every state without warning.
    startPoint <- list(
        gamma = refitSpec$gammaMap,
        means = lapply(refitSpec$emissMap, function(dep) dep[, 1]),
        sds   = lapply(refitSpec$emissMap, function(dep) dep[, 2])
    )
    replicate(NUM_CHAINS,
              BuildJitteredStartValues(startPoint, refitSpec$numStates,
                                       refitSpec$numDeps),
              simplify = FALSE)
}

#' Fit one chain per start-value set, sequentially. The replicates
#' themselves are what is parallelized, so nesting a parallel map here
#' would oversubscribe the node.
#'
#' Returns NULL if any chain failed, which sends the whole replicate back
#' to the outer retry loop. The failure is reported first: a chain that
#' fails on every attempt is a modeling problem, not a transient one, and
#' silent retries would hide it.
#' Internal.
#'
#' Args:
#'   obs (matrix): one replicate's simulated observations.
#'   chainStarts (list): output of .ReplicateChainStarts().
#'   repIdx (int): replicate index, used to label failures.
#'   refitSpec (list): see the section header.
#'
#' Returns:
#'   list of mHMM, or NULL when any chain failed.
.FitReplicateChains <- function(obs, chainStarts, repIdx, refitSpec) {
    chains <- lapply(chainStarts, function(start_val) {
        tryCatch({
            fitted <- mHMMbayes::mHMM(s_data = obs,
                                      data_distr = "continuous",
                                      gen = list(m = refitSpec$numStates,
                                                 n_dep = refitSpec$numDeps),
                                      start_val = start_val,
                                      gamma_hyp_prior = refitSpec$hyperPriors$gamma,
                                      emiss_hyp_prior = refitSpec$hyperPriors$emiss,
                                      mcmc = list(J = DEFAULT_NUM_ITER,
                                                  burn_in = DEFAULT_NUM_BURN),
                                      return_path = FALSE,
                                      show_progress = TRUE)
            burn_custom(fitted)
        }, error = function(e) {
            message("Replicate ", repIdx, ": mHMM failed -- ",
                    conditionMessage(e))
            NULL
        })
    })
    
    if (any(vapply(chains, is.null, logical(1)))) NULL else chains
}

#' Fail loudly when a chain still carries burn-in draws in PD_subj, which
#' would fold burn-in into that replicate's MAP and CCI estimates.
#' burn_custom() runs on every chain in .FitReplicateChains(), so this
#' firing means the chain object's structure changed, not that a run went
#' wrong.
#' Internal.
.StopIfChainsNotBurned <- function(chains, repIdx) {
    stale <- which(!vapply(chains, IsFullyBurned, logical(1)))
    if (length(stale) == 0) {
        return(invisible(NULL))
    }
    stop("Replicate ", repIdx, " chain(s) ", paste(stale, collapse = ", "),
         " still contain burn-in draws in PD_subj, so their MAP and CCI ",
         "estimates would be wrong.", call. = FALSE)
}

#' Seed a replicate's worker from its seed and the retry pass.
#'
#' Forked workers don't inherit the session's seed. Including the pass makes
#' a replicate whose worker crashed retry with fresh draws, rather than
#' repeating a crash that depends on the draws, while the run as a whole
#' stays reproducible.
#' Internal.
#'
#' Args:
#'   replicateSeed (int): the replicate's seed.
#'   retryPass (int): pass of the outer retry loop, 1 on the first pass.
.SetReplicateSeed <- function(replicateSeed, retryPass) {
    # Summed as doubles: integer addition would overflow to NA near the maximum.
    seed <- (as.numeric(replicateSeed) + retryPass) %% .Machine$integer.max
    set.seed(seed)
}

#' Fit a single replicate, refitting until it clears the convergence gate.
#' The bundle is saved to disk rather than returned, because pbmclapply
#' holds every worker's return value in the parent until the call ends.
#' When the replicate failed or did not converge within MAX_FIT_ATTEMPTS,
#' nothing is saved and the outer while loop retries this replicate index
#' on the next pass.
#'
#' Args:
#'   repIdx (int): replicate index.
#'   retryPass (int): pass of the outer retry loop, 1 on the first pass.
#'   refitSpec (list): see the section header.
#'
#' Returns:
#'   bool: TRUE once the bundle is saved, FALSE when it did not converge.
FitSimulationReplicate <- function(repIdx, retryPass, refitSpec) {
    .SetReplicateSeed(refitSpec$seeds[[repIdx]], retryPass)
    obs <- as.matrix(refitSpec$datasets[[repIdx]]$obs)
    stateList <- refitSpec$datasets[[repIdx]]$states
    chainStarts <- .ReplicateChainStarts(refitSpec)
    
    for (attempt in seq_len(MAX_FIT_ATTEMPTS)) {
        chains <- .FitReplicateChains(obs, chainStarts, repIdx, refitSpec)
        if (is.null(chains)) next
        
        diagnostics <- ModelDiagnostics(chains, refitSpec$numStates)
        if (!HasConverged(diagnostics)) next
        
        # Checked before pooling: the pooled object keeps one chain's J and
        # burn_in, so IsFullyBurned() is only meaningful on the chains.
        .StopIfChainsNotBurned(chains, repIdx)
        pooledChain <- PoolChainDraws(chains)
        
        caseOut <- list(
            model       = pooledChain,
            diagnostics = diagnostics,
            truth       = obs,
            states      = stateList,
            map         = BuildMapEstimates(pooledChain),
            cci         = BuildCciEstimates(pooledChain)
        )
        
        saveRDS(caseOut, SimulationReplicatePath(repIdx, refitSpec))
        return(TRUE)
    }
    
    FALSE
}


################################################################################
##                                                                            ##
##                           REFIT DECODING                                   ##
##                                                                            ##
################################################################################

#' Score one Monte Carlo replicate: load the refit, run Viterbi via simHMM,
#' and produce a per-participant row with true vs predicted states and forward
#' probabilities.
#'
#' Args:
#'   repIdx (int): index of the replicate.
#'   replicatePaths (chr): paths of the refit bundles.
#'   numStates (int): number of hidden states.
#'   numTime (int): occasions per simulated participant.
#'
#' Returns:
#'   tibble: long-format decoded states for this replicate.
DecodeMonteCarloReplicate <- function(repIdx, replicatePaths, numStates,
                                      numTime) {
    refit <- readRDS(replicatePaths[repIdx])
    decoded <- simHMM::vit_mHMM_map(object = refit$map,
                                    s_data = refit$truth,
                                    data_distr = "continuous")
    
    perParticipant <- lapply(seq_along(decoded$state_probs), function(s) {
        probs <- as.data.frame(decoded$state_probs[[s]])
        names(probs) <- paste0("S", seq_len(numStates))
        trueStates <- refit$states[which(refit$states[, 1] == s), 2][seq_len(numTime)]
        predicted  <- apply(decoded$state_probs[[s]], 1, which.max)
        fwProbTrue <- vapply(seq_len(nrow(decoded$state_probs[[s]])), function(t) {
            decoded$state_probs[[s]][t, refit$states[which(refit$states[, 1] == s), 2][t]]
        }, numeric(1))
        
        dplyr::bind_cols("id" = s,
                         "true" = trueStates,
                         "predicted" = predicted,
                         "fwProbTrue" = fwProbTrue,
                         probs)
    })
    dplyr::bind_cols("rep" = repIdx, do.call(dplyr::bind_rows, perParticipant))
}

#' Mean, across true states, of the proportion of each state's occasions
#' decoded correctly.
#'
#' Unlike plain accuracy, this is not inflated by always predicting the more
#' frequent state. Computed with yardstick, as in the codebase the HMM
#' simulation code was adapted from.
#'
#' A single true state leaves balanced accuracy undefined, and yardstick then
#' returns NA, which would make the mean across replicates NA without saying
#' which replicate caused it. That case therefore errors here instead.
#'
#' Args:
#'   trueStates (int): true simulated states.
#'   predictedStates (int): decoded states, aligned with `trueStates`.
#'
#' Returns:
#'   numeric: balanced accuracy, as a proportion.
#'
#' Raises:
#'   Errors if `trueStates` holds fewer than two distinct states.
DecodingBalancedAccuracy <- function(trueStates, predictedStates) {
    observedStates <- sort(unique(trueStates))
    if (length(observedStates) < 2) {
        stop("Balanced accuracy needs at least two true states; got ",
             paste(observedStates, collapse = ", "), ".", call. = FALSE)
    }
    # Both factors need identical levels, or yardstick refuses them.
    stateLevels <- sort(unique(c(trueStates, predictedStates)))
    yardstick::bal_accuracy_vec(
        truth    = factor(trueStates,      levels = stateLevels),
        estimate = factor(predictedStates, levels = stateLevels)
    )
}

#' Summarize state-decoding balanced accuracy across Monte Carlo replicates.
#'
#' Balanced accuracy is computed per replicate, pooling its participants and
#' occasions, so that the spread across replicates gives a Monte Carlo
#' standard error, as for the bias and coverage metrics. Participant indices
#' are not matched across replicates, because each replicate simulates new
#' participants, so averaging within participant index first has no meaning.
#'
#' Args:
#'   decodingRaw (data.frame): bound output of DecodeMonteCarloReplicate(),
#'     with columns rep, true, and predicted.
#'
#' Returns:
#'   tibble: one row with estimate (proportion) and mcse.
#'
#' Raises:
#'   Errors if any true or predicted state is missing.
SummarizeDecodingBalancedAccuracy <- function(decodingRaw) {
    if (anyNA(decodingRaw$true) || anyNA(decodingRaw$predicted)) {
        stop("decodingRaw has missing true or predicted states.", call. = FALSE)
    }
    replicateScores <- decodingRaw %>%
        dplyr::summarize(.by = "rep",
                         score = DecodingBalancedAccuracy(true, predicted))
    
    tibble::tibble(
        estimate = mean(replicateScores$score),
        mcse     = stats::sd(replicateScores$score) /
            sqrt(nrow(replicateScores))
    )
}