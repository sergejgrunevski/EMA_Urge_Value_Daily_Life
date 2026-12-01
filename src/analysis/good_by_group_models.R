################################################################################
##                                                                            ##
##                         GOOD BY GROUP MIXED MODELS                         ##
##                                                                            ##
##  Random-intercept mixed models of person-level urge means and SDs, with    ##
##  good within and group between participants: fit, partial eta squared      ##
##  per term, and Holm-adjusted pairwise group contrasts with Cohen's d.      ##
##  Defaults use CONFIDENCE_LEVEL from table_helpers.R.                       ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                                 CONSTANTS                                  ##
##                                                                            ##
################################################################################

# Partial eta squared gets a one-sided interval. The F test behind it is
# one-tailed, so it is the one-sided 95% interval whose lower bound excludes
# zero exactly when the term is significant at p < .05; a two-sided 95%
# interval could touch zero next to a significant F. The upper bound is pinned
# at 1.
ETA_SQUARED_CI_ALTERNATIVE <- "greater"

# Denominator df for the mixed-model F tests and contrasts. Named once so both
# use the same method; emmeans would otherwise default to Kenward-Roger when
# pbkrtest is installed.
DENOMINATOR_DF_METHOD <- "Satterthwaite"

# Name of the between-person term in the urge mixed models' ANOVA table.
GROUP_TERM <- "group"

# Correction applied across the group contrasts of one model: few,
# confirmatory, and individually reported.
P_ADJUST_METHOD <- "holm"

# Reference levels of the centered (simple) coding in the urge mixed models:
# each coefficient is a level's difference from its reference.
GROUP_REFERENCE_LEVEL <- OUD_GROUP
GOOD_REFERENCE_LEVEL  <- "Heroin"


################################################################################
##                                                                            ##
##                                 FUNCTIONS                                  ##
##                                                                            ##
################################################################################

#' Turn a vector into a factor carrying simple (centered treatment) contrasts.
#'
#' Each contrast column compares one level with `referenceLevel`, so its
#' coefficient is that difference, and the columns are centered so that the
#' intercept is the unweighted mean of the level means rather than the
#' reference level's mean. With two levels this is the -0.5 / 0.5 coding.
#'
#' Args:
#'   values (factor or chr): the variable to code. A factor keeps its level
#'     order; unused levels are dropped.
#'   referenceLevel (str): the level every other level is compared with.
#'
#' Returns:
#'   factor: `values` with a contrast matrix whose columns are named by the
#'     non-reference levels.
SimpleCodedFactor <- function(values, referenceLevel) {
  coded <- factor(values)
  if (!referenceLevel %in% levels(coded)) {
    stop(sprintf("Reference level '%s' is not among the levels: %s.",
                 referenceLevel, paste(levels(coded), collapse = ", ")),
         call. = FALSE)
  }
  treatment <- stats::contr.treatment(
    levels(coded), base = match(referenceLevel, levels(coded))
  )
  stats::contrasts(coded) <- treatment - 1 / nlevels(coded)
  coded
}

#' Fit a linear mixed model with good as the within-person factor, group as the
#' between-person factor, and a random intercept per participant.
#'
#' Each participant contributes one row per good, so the random intercept is
#' what keeps a participant's rows from being treated as independent.
#' Participants missing a good stay in the model with the goods they have.
#' Both factors are simple-coded against GROUP_REFERENCE_LEVEL and
#' GOOD_REFERENCE_LEVEL, so the coefficients are differences from those levels
#' and the lower-order terms are evaluated at the average of the other factor.
#'
#' Args:
#'   data (tibble): one row per participant x good, with `participant`,
#'     `good`, `group`, and the response column.
#'   responseCol (str): name of the response variable.
#'
#' Returns:
#'   lmerModLmerTest: the fitted model.
FitGoodByGroupLmm <- function(data, responseCol) {
  rowsPerCell <- dplyr::count(data, participant, good)$n
  # A duplicate row would silently double-weight a participant's good.
  if (any(rowsPerCell != 1)) {
    stop("Expected exactly one row per participant x good.", call. = FALSE)
  }
  codedData <- dplyr::mutate(
    data,
    group = SimpleCodedFactor(group, GROUP_REFERENCE_LEVEL),
    good  = SimpleCodedFactor(good, GOOD_REFERENCE_LEVEL)
  )
  formula <- stats::as.formula(
    paste(responseCol, "~ good * group + (1 | participant)")
  )
  lmerTest::lmer(formula, data = codedData, REML = FALSE)
}

#' Partial eta squared, with a confidence interval, for every fixed-effect term
#' of a fitted mixed model.
#'
#' Computed from each term's F and Satterthwaite df, which is an approximation
#' for a mixed model rather than a variance-component ratio. The interval is
#' the noncentral-F one `effectsize` inverts rather than a Wald interval: eta
#' squared is a variance ratio bounded at zero, so a symmetric interval around
#' the point estimate is not defined for it. Inverting it on the same df as
#' the reported F test keeps its lower bound excluding zero exactly when that
#' test is significant. The interval is one-sided (see
#' ETA_SQUARED_CI_ALTERNATIVE), so partialEtaSqHigh is always 1.
#'
#' Args:
#'   model (lmerModLmerTest): a fitted mixed model.
#'   ciLevel (num): confidence level for the interval.
#'
#' Returns:
#'   tibble: term, df, dfResidual, statistic (F), p, partialEtaSq,
#'     partialEtaSqLow, partialEtaSqHigh. dfResidual is Satterthwaite and so
#'     need not be a whole number.
TermEffectSizes <- function(model, ciLevel = CONFIDENCE_LEVEL) {
  anovaTable <- stats::anova(model, ddf = DENOMINATOR_DF_METHOD)
  termTests <- tibble::tibble(
    term       = rownames(anovaTable),
    df         = anovaTable[["NumDF"]],
    dfResidual = anovaTable[["DenDF"]],
    statistic  = anovaTable[["F value"]],
    p          = anovaTable[["Pr(>F)"]]
  )
  etaSquaredTable <- effectsize::F_to_eta2(
    f           = termTests$statistic,
    df          = termTests$df,
    df_error    = termTests$dfResidual,
    ci          = ciLevel,
    alternative = ETA_SQUARED_CI_ALTERNATIVE
  )

  dplyr::mutate(
    termTests,
    partialEtaSq     = etaSquaredTable$Eta2_partial,
    partialEtaSqLow  = etaSquaredTable$CI_low,
    partialEtaSqHigh = etaSquaredTable$CI_high
  )
}

#' Total standard deviation of a random-intercept mixed model.
#'
#' Args:
#'   model (merMod): a fitted mixed model.
#'
#' Returns:
#'   numeric(1): square root of the summed variance components, random
#'     intercept and residual together.
TotalSd <- function(model) {
  sqrt(sum(as.data.frame(lme4::VarCorr(model))$vcov))
}

#' Satterthwaite denominator df of the group term's F test.
#'
#' This is the df of the between-person comparison, and so the one that
#' reflects how well the between-person SD is estimated.
#'
#' Args:
#'   model (lmerModLmerTest): a fitted `good * group` mixed model.
#'
#' Returns:
#'   numeric(1): the denominator df, not necessarily a whole number.
GroupDenominatorDf <- function(model) {
  anovaTable <- stats::anova(model, ddf = DENOMINATOR_DF_METHOD)
  # Indexing a data.frame by a missing row name returns NA rather than failing.
  if (!GROUP_TERM %in% rownames(anovaTable)) {
    stop(sprintf("Term '%s' is not in the model's ANOVA table.", GROUP_TERM),
         call. = FALSE)
  }
  anovaTable[GROUP_TERM, "DenDF"]
}

#' Cohen's d, with a confidence interval, for each pairwise group contrast
#' within a good.
#'
#' `emmeans::eff_size()` widens the interval for the uncertainty in the SD it
#' standardizes by, using `edf` as that SD's degrees of freedom.
#'
#' Args:
#'   model (lmerModLmerTest): the model behind `groupMeans`.
#'   groupMeans (emmGrid): group means within each good.
#'   ciLevel (num): two-sided confidence level, e.g. 0.95.
#'
#' Returns:
#'   tibble: good, contrast, effect.size, SE, df, lower.CL, upper.CL.
GroupCohensD <- function(model, groupMeans, ciLevel) {
  effectSizes <- emmeans::eff_size(
    groupMeans, sigma = TotalSd(model), edf = GroupDenominatorDf(model)
  )
  tibble::as_tibble(
    summary(effectSizes, infer = c(TRUE, FALSE), level = ciLevel)
  )
}

#' Pairwise group contrasts within each good, with Holm-adjusted p-values and
#' analytic intervals for each difference and its Cohen's d.
#'
#' The Holm family is every contrast of this one model. It is applied with
#' `p.adjust()` rather than through `emmeans`, whose `adjust` would open a
#' separate family per good and under-correct. The intervals are unadjusted:
#' the difference gets the Satterthwaite t interval, d the one from
#' GroupCohensD().
#'
#' Cohen's d standardizes by the total SD, random-intercept and residual
#' variance together, because a between-group difference spans both.
#'
#' Args:
#'   model (lmerModLmerTest): a fitted `good * group` mixed model.
#'   ciLevel (num): confidence level for both intervals.
#'
#' Returns:
#'   tibble: good, contrast, estimate, ciLow, ciHigh, SE, df, statistic (t), p,
#'     pHolm, cohensD, cohensDLow, cohensDHigh.
PairwiseGroupContrasts <- function(model, ciLevel = CONFIDENCE_LEVEL) {
  groupMeans <- emmeans::emmeans(
    model, ~ group | good, lmer.df = DENOMINATOR_DF_METHOD
  )
  contrastTests <- tibble::as_tibble(summary(
    emmeans::contrast(groupMeans, method = "pairwise"),
    infer = c(TRUE, TRUE), level = ciLevel
  ))
  cohensDEstimate <- GroupCohensD(model, groupMeans, ciLevel)
  # The effect sizes are matched to the contrast rows by position, so they
  # must rescale to those rows' estimates in the same order.
  if (!isTRUE(all.equal(cohensDEstimate$effect.size * TotalSd(model),
                        contrastTests$estimate))) {
    stop("Cohen's d rows do not line up with the contrast rows.",
         call. = FALSE)
  }

  contrastTests %>%
    dplyr::transmute(
      good, contrast, estimate,
      ciLow  = lower.CL,
      ciHigh = upper.CL,
      SE, df,
      statistic = t.ratio,
      p = p.value,
      pHolm = stats::p.adjust(p.value, method = P_ADJUST_METHOD),
      cohensD     = cohensDEstimate$effect.size,
      cohensDLow  = cohensDEstimate$lower.CL,
      cohensDHigh = cohensDEstimate$upper.CL
    )
}

#' Run a good (within) x group (between) random-intercept mixed model and
#' return the model with the statistics reported for it. Each call also prints
#' all three for interactive runs.
#'
#' Args:
#'   data (tibble): one row per participant x good, with `participant`,
#'     `good`, `group`, and the response column.
#'   responseCol (str): name of the response variable.
#'   ciLevel (num): confidence level for the contrast and partial eta
#'     squared intervals.
#'
#' Returns:
#'   list: model (lmerModLmerTest), effectSizes (tibble, one row per term),
#'     contrasts (tibble, one row per group comparison within a good).
RunGoodByGroupLmm <- function(data, responseCol,
                              ciLevel = CONFIDENCE_LEVEL) {
  model <- FitGoodByGroupLmm(data, responseCol)
  effectSizes   <- TermEffectSizes(model, ciLevel)
  contrastTable <- PairwiseGroupContrasts(model, ciLevel)

  print(summary(model))
  print(effectSizes)
  print(contrastTable)

  list(model = model, effectSizes = effectSizes, contrasts = contrastTable)
}
