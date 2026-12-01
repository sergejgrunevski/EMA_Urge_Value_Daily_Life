################################################################################
##                                                                            ##
##                    TESTS: BURN-IN STRIPPING AND POOLING                    ##
##                                                                            ##
##  burn_custom(), IsFullyBurned(), and PoolChainDraws() from                 ##
##  hmm_code_resources.R. Every posterior summary downstream assumes the      ##
##  chains they receive hold post-burn-in draws only, so the tests run on     ##
##  fake chains whose every draw is tagged with its chain and iteration.      ##
##                                                                            ##
##  The fake chains mirror the structure mHMMbayes::mHMM() returns for        ##
##  continuous data (mHMMbayes R/mHMM.R): draw matrices at the top level,     ##
##  nested per participant in PD_subj (with NULL slots for the emission       ##
##  families not fitted), character placeholders for blocks that do not       ##
##  apply, and gamma_naccept indexed by participant.                          ##
##                                                                            ##
################################################################################


TEST_SEED  <- 20261130
NUM_TRIALS <- 30

MIN_ITERATIONS <- 10L
MAX_ITERATIONS <- 40L
MAX_CHAINS <- 4L

# Fewer participants than iterations, so that trimming gamma_naccept as if it
# were a draw matrix would change it.
FAKE_NUM_SUBJECTS <- 3L
FAKE_DEP_LABELS <- c("momentUrge", "momentValue")
FAKE_MAX_ACCEPTANCES <- 50L

# Every draw equals chainId * CHAIN_TAG + its iteration, so the iterations and
# chains a matrix holds can be read off its first column.
CHAIN_TAG <- 1e6

# mHMM stores a string, not a matrix, in blocks that do not apply to the fit.
NOT_APPLICABLE_PLACEHOLDER <- "No covariates were used"

# Chain fields that are not MCMC draws.
NON_DRAW_FIELDS <- c("input", "gamma_naccept")


################################################################################
##                                                                            ##
##                               GENERATORS                                   ##
##                                                                            ##
################################################################################

#' A draw matrix of a fake chain.
#'
#' Args:
#'   numIterations (int): number of rows.
#'   columnNames (chr): parameter names.
#'   chainId (int): chain index written into every draw.
#'
#' Returns:
#'   matrix: entry [i, ] equals chainId * CHAIN_TAG + i.
DrawMatrix <- function(numIterations, columnNames, chainId) {
  matrix(chainId * CHAIN_TAG + seq_len(numIterations),
         nrow = numIterations, ncol = length(columnNames),
         dimnames = list(NULL, columnNames))
}

#' Per-participant draws of a fake chain, as in mHMM's PD_subj.
#'
#' Returns:
#'   list: trans_prob, cat_emiss (NULL), cont_emiss, count_emiss (NULL),
#'     log_likl.
FakeParticipantDraws <- function(numIterations, numStates, chainId) {
  stateCodes <- paste0("S", seq_len(numStates))
  emissionNames <- c(paste0("dep", rep(seq_along(FAKE_DEP_LABELS),
                                       each = numStates), "_",
                            stateCodes, "_mu"),
                     paste0("dep", rep(seq_along(FAKE_DEP_LABELS),
                                       each = numStates), "_",
                            stateCodes, "_sd"))
  list(trans_prob  = DrawMatrix(numIterations,
                                paste0(rep(stateCodes, each = numStates),
                                       "to", stateCodes),
                                chainId),
       cat_emiss   = NULL,
       cont_emiss  = DrawMatrix(numIterations, emissionNames, chainId),
       count_emiss = NULL,
       log_likl    = DrawMatrix(numIterations, "LL", chainId))
}

#' One draw matrix per dependent variable, with one column per state.
FakeEmissionDraws <- function(numIterations, numStates, prefix, chainId) {
  draws <- lapply(FAKE_DEP_LABELS, function(depLabel) {
    DrawMatrix(numIterations, paste0(prefix, seq_len(numStates)), chainId)
  })
  stats::setNames(draws, FAKE_DEP_LABELS)
}

#' Transition-intercept draws, or mHMM's placeholder string for a one-state
#' model, which has no transition intercepts.
FakeInterceptDraws <- function(numIterations, numStates, prefix, chainId) {
  if (numStates == 1) {
    return("With 1 state, this output object is obsolete")
  }
  columnNames <- paste0(prefix, "S", rep(seq_len(numStates),
                                         each = numStates - 1),
                        "toS", 2:numStates)
  DrawMatrix(numIterations, columnNames, chainId)
}

#' A fake fitted chain in the shape mHMM() returns for continuous data.
#'
#' Args:
#'   numIterations (int): J, the number of draws held.
#'   burnIn (int): burn-in recorded in `input`.
#'   numStates (int): 1 or 2.
#'   chainId (int): chain index written into every draw.
#'
#' Returns:
#'   mHMM: the fake chain.
MakeFakeChain <- function(numIterations, burnIn, numStates, chainId = 1L) {
  stateCodes <- paste0("S", seq_len(numStates))
  interceptDraws <- FakeInterceptDraws(numIterations, numStates, "int_",
                                       chainId)
  chain <- list(
    input = list(data_distr = "continuous", m = numStates,
                 n_dep = length(FAKE_DEP_LABELS), J = numIterations,
                 burn_in = burnIn, n_subj = FAKE_NUM_SUBJECTS,
                 n_vary = rep(numIterations, FAKE_NUM_SUBJECTS),
                 dep_labels = FAKE_DEP_LABELS),
    PD_subj = replicate(FAKE_NUM_SUBJECTS,
                        FakeParticipantDraws(numIterations, numStates,
                                             chainId),
                        simplify = FALSE),
    gamma_int_subj = if (is.matrix(interceptDraws)) {
      rep(list(interceptDraws), FAKE_NUM_SUBJECTS)
    } else {
      interceptDraws
    },
    gamma_int_bar = interceptDraws,
    gamma_cov_bar = NOT_APPLICABLE_PLACEHOLDER,
    gamma_V_int_bar = FakeInterceptDraws(numIterations, numStates, "var_int_",
                                         chainId),
    emiss_cov_bar = NOT_APPLICABLE_PLACEHOLDER,
    gamma_prob_bar = DrawMatrix(numIterations,
                                paste0(rep(stateCodes, each = numStates),
                                       "to", stateCodes),
                                chainId),
    emiss_mu_bar = FakeEmissionDraws(numIterations, numStates, "mu_",
                                     chainId),
    gamma_naccept = matrix(sample(FAKE_MAX_ACCEPTANCES,
                                  FAKE_NUM_SUBJECTS * numStates,
                                  replace = TRUE),
                           nrow = FAKE_NUM_SUBJECTS, ncol = numStates),
    emiss_varmu_bar = FakeEmissionDraws(numIterations, numStates, "varmu_",
                                        chainId),
    emiss_sd_bar = FakeEmissionDraws(numIterations, numStates, "sd_", chainId))
  class(chain) <- c("list", "mHMM", "cont")
  chain
}

#' Every draw matrix of a chain, at any depth, in a fixed walk order.
#'
#' Args:
#'   chain (mHMM): a real or fake chain.
#'
#' Returns:
#'   list of matrix: the draw matrices; NON_DRAW_FIELDS are left out.
CollectDrawMatrices <- function(chain) {
  Walk <- function(element) {
    if (is.matrix(element)) {
      return(list(element))
    }
    if (is.list(element)) {
      return(do.call(c, unname(lapply(element, Walk))))
    }
    list()
  }
  chainFields <- unclass(chain)
  Walk(chainFields[setdiff(names(chainFields), NON_DRAW_FIELDS)])
}

#' The iterations a fake draw matrix holds, read off its first column.
IterationsHeld <- function(draws, chainId = 1L) {
  draws[, 1] - chainId * CHAIN_TAG
}

#' A random chain length and a burn-in that leaves at least two draws.
RandomRun <- function() {
  numIterations <- sample(MIN_ITERATIONS:MAX_ITERATIONS, 1)
  list(numIterations = numIterations,
       burnIn = sample(0:(numIterations - 2L), 1))
}


################################################################################
##                                                                            ##
##                              burn_custom()                                 ##
##                                                                            ##
################################################################################

test_that("every draw matrix, including those nested per participant, keeps exactly the post-burn-in iterations", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    run <- RandomRun()
    chain <- MakeFakeChain(run$numIterations, run$burnIn,
                           numStates = sample(2, 1))

    drawsBefore <- CollectDrawMatrices(chain)
    drawsAfter <- CollectDrawMatrices(burn_custom(chain))

    expect_length(drawsAfter, length(drawsBefore))
    for (draws in drawsAfter) {
      expect_equal(IterationsHeld(draws),
                   (run$burnIn + 1):run$numIterations,
                   info = paste("trial", trial))
    }
  }
})

test_that("single-column draw blocks stay named matrices", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    run <- RandomRun()
    # A one-state model's emission and transition blocks are single-column.
    chain <- MakeFakeChain(run$numIterations, run$burnIn, numStates = 1)

    burned <- burn_custom(chain)

    expect_identical(lapply(CollectDrawMatrices(burned), colnames),
                     lapply(CollectDrawMatrices(chain), colnames),
                     info = paste("trial", trial))
  }
})

test_that("input and the per-participant acceptance counts are left untouched", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    run <- RandomRun()
    chain <- MakeFakeChain(run$numIterations, run$burnIn,
                           numStates = sample(2, 1))

    burned <- burn_custom(chain)

    expect_identical(unclass(burned)[NON_DRAW_FIELDS],
                     unclass(chain)[NON_DRAW_FIELDS],
                     info = paste("trial", trial))
  }
})

test_that("a burn-in leaving fewer than two draws is rejected", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numIterations <- sample(MIN_ITERATIONS:MAX_ITERATIONS, 1)
    burnIn <- numIterations - sample(0:1, 1)
    chain <- MakeFakeChain(numIterations, burnIn, numStates = 2)

    expect_error(burn_custom(chain), "burn_in must be at least 2",
                 info = paste("trial", trial))
  }
})


################################################################################
##                                                                            ##
##                             IsFullyBurned()                                ##
##                                                                            ##
################################################################################

test_that("a chain is recognized as fully burned only once burn-in has been stripped", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    numIterations <- sample(MIN_ITERATIONS:MAX_ITERATIONS, 1)
    burnIn <- sample(seq_len(numIterations - 2L), 1)
    chain <- MakeFakeChain(numIterations, burnIn, numStates = 2)

    expect_false(IsFullyBurned(chain), info = paste("trial", trial))
    expect_true(IsFullyBurned(burn_custom(chain)),
                info = paste("trial", trial))
  }
})


################################################################################
##                                                                            ##
##                            PoolChainDraws()                                ##
##                                                                            ##
################################################################################

#' Fake burned chains of one model, one per chain index.
MakeFakeChains <- function(numChains, numIterations, numStates) {
  lapply(seq_len(numChains), function(chainId) {
    MakeFakeChain(numIterations, burnIn = 0L, numStates = numStates,
                  chainId = chainId)
  })
}

test_that("every pooled draw matrix stacks the chains' draws in chain order", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    chains <- MakeFakeChains(numChains = sample(MAX_CHAINS, 1),
                             numIterations = sample(MIN_ITERATIONS:
                                                      MAX_ITERATIONS, 1),
                             numStates = sample(2, 1))
    drawsPerChain <- lapply(chains, CollectDrawMatrices)
    expected <- lapply(seq_along(drawsPerChain[[1]]), function(block) {
      do.call(rbind, lapply(drawsPerChain, `[[`, block))
    })

    pooled <- PoolChainDraws(chains)

    expect_identical(CollectDrawMatrices(pooled), expected,
                     info = paste("trial", trial))
  }
})

test_that("input and the per-participant acceptance counts come from the first chain", {
  withr::local_seed(TEST_SEED)
  for (trial in seq_len(NUM_TRIALS)) {
    chains <- MakeFakeChains(numChains = sample(2:MAX_CHAINS, 1),
                             numIterations = sample(MIN_ITERATIONS:
                                                      MAX_ITERATIONS, 1),
                             numStates = sample(2, 1))

    pooled <- PoolChainDraws(chains)

    expect_identical(unclass(pooled)[NON_DRAW_FIELDS],
                     unclass(chains[[1]])[NON_DRAW_FIELDS],
                     info = paste("trial", trial))
  }
})
