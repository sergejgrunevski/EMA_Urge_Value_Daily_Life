################################################################################
##                                                                            ##
##                              WTP VALUE MODELS                              ##
##                                                                            ##
##  Per-cell BIC model selection for the value models in                      ##
##  scripts/analysis/value_models.R: functional form, urge specificity, and   ##
##  quantity effects.                                                         ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                                 CONSTANTS                                  ##
##                                                                            ##
################################################################################

# Map each urge domain onto the good it is matched to, its two predictors, and
# the label used in the comparison table.
DOMAIN_GOODS <- c(drug = "heroin", sweet = "snickers", savory = "doritos")

DOMAIN_URGE_VARS <- list(
  drug   = c(person = "personUrgeDrug",   moment = "momentUrgeDrug"),
  sweet  = c(person = "personUrgeSweet",  moment = "momentUrgeSweet"),
  savory = c(person = "personUrgeSavory", moment = "momentUrgeSavory")
)

DOMAIN_LABELS <- c(drug = "Drug", sweet = "Sweet", savory = "Savory")

# Alpha for the two significance screens. Stage 2a: a non-target urge enters
# the omnibus model only if one of its terms is significant at this level when
# it replaces the matched urge. Stage 3: an urge term is interacted with
# `quant` only if it was significant at this level in the stage-2b winning
# model, so a model can cross some urge terms with quantity and not others
# (e.g. moment-level urge crossed with quantity, person-level not).
SIGNIFICANCE_ALPHA <- 0.05

# Suffix of a stage-3 fit's object name, by quantity candidate.
QUANT_NAME_SUFFIX <- c(additive = "Add", nonadditive = "Nonadd")


################################################################################
##                                                                            ##
##                                 FUNCTIONS                                  ##
##                                                                            ##
################################################################################

#' Fit a `lmer` model predicting WTP `value` with a participant random
#' intercept.
#'
#' Shared by every value model: filters by good and group, optionally drops a
#' list of excluded participants, assembles the fixed-effects formula, and
#' calls `lmer` with REML disabled (so BIC comparisons are valid) and the
#' bobyqa optimizer.
#'
#' Args:
#'   rhsFormula (str): right-hand side of the fixed effects, without the
#'     `value ~` prefix or random-effects term.
#'   data (tibble): the WTP data set; must contain `value`, `good`, `group`,
#'     `participant`, and any predictor referenced in `rhsFormula`.
#'   goodValue (str): the level of `good` to fit on (e.g. "heroin").
#'   groupValue (str): the level of `group` to fit on (e.g. "OUD").
#'   excludeIds (num): participant IDs to drop before fitting. Default: none.
#'
#' Returns:
#'   merMod: the fitted lme4 model.
FitWtpValueModel <- function(rhsFormula, data, goodValue, groupValue,
                          excludeIds = numeric(0)) {
  fitData <- data %>%
    dplyr::filter(good == goodValue, group == groupValue)
  if (length(excludeIds) > 0) {
    fitData <- fitData %>% dplyr::filter(participant %nin% excludeIds)
  }
  formula <- stats::as.formula(
    paste("value ~", rhsFormula, "+ (1 | participant)")
  )
  lmerTest::lmer(
    formula, data = fitData,
    REML = FALSE,
    control = lme4::lmerControl(optimizer = "bobyqa")
  )
}

#' Compute the BIC evidence for the best-fitting model relative to its closest
#' competitor. Returns a non-positive number whose magnitude is the BIC gap
#' between the best and second-best models; NA when only one model is present.
ComputeBicEvidence <- function(bicTable) {
  if (nrow(bicTable) < 2) return(NA_real_)
  sortedBics <- sort(bicTable$BIC)
  sortedBics[1] - sortedBics[2]
}

#' Select the lowest-BIC model from a named list of fits.
#'
#' Every model selection goes through this function. Ties resolve to the
#' minimum-BIC model as found by `which.min`.
#'
#' Args:
#'   models (list): named list of fitted model objects (length >= 1).
#'   label (str): optional heading printed above the BIC table.
#'
#' Returns:
#'   list with $best (winning model), $bestName, $bicTable (sorted, with a
#'   dBic column giving each model's distance from the winner), and $evidence
#'   (best minus second-best BIC, NA if only one model was supplied).
SelectBestBic <- function(models, label = NULL) {
  if (!is.list(models) || length(models) < 1 ||
      is.null(names(models)) || any(names(models) == "")) {
    stop("SelectBestBic requires a non-empty, fully named list of models.",
         call. = FALSE)
  }
  bicValues <- vapply(models, stats::BIC, numeric(1))
  winnerIdx <- which.min(bicValues)
  bicTable <- data.frame(
    model = names(models),
    BIC   = unname(bicValues),
    dBic  = unname(bicValues) - min(bicValues),
    row.names = NULL,
    stringsAsFactors = FALSE
  ) %>%
    dplyr::arrange(BIC)

  if (!is.null(label)) cat("\n--", label, "--\n")
  print(bicTable)

  list(
    best     = models[[winnerIdx]],
    bestName = names(models)[winnerIdx],
    bicTable = bicTable,
    evidence = ComputeBicEvidence(bicTable)
  )
}

#' Build the fixed-effects term for one urge domain.
#'
#' Args:
#'   domain (str): "drug", "sweet", or "savory".
#'   form (str): "simple" (person + moment) or "crossed" (person * moment).
#'
#' Returns:
#'   str: e.g. "personUrgeSavory * momentUrgeSavory".
UrgeTerm <- function(domain, form = c("simple", "crossed")) {
  form <- match.arg(form)
  vars <- DOMAIN_URGE_VARS[[domain]]
  paste(vars[["person"]], vars[["moment"]],
        sep = if (form == "crossed") " * " else " + ")
}

#' Fixed-effect terms that reached significance in a fitted model, excluding
#' the intercept. Used to screen non-target urges in stage 2a and to decide
#' which terms are interacted with quantity in stage 3.
#'
#' Note: all predictors here are numeric, so coefficient names and term labels
#' coincide. A factor predictor would need name mapping before reuse.
SignificantFixedTerms <- function(model, alpha = SIGNIFICANCE_ALPHA) {
  coefs <- summary(model)$coefficients
  pCol <- grep("^Pr\\(", colnames(coefs), value = TRUE)
  if (length(pCol) == 0) {
    stop("No p-value column on the fit; lmerTest::lmer is required.",
         call. = FALSE)
  }
  termNames <- rownames(coefs)
  pValues   <- coefs[, pCol[1], drop = TRUE]
  termNames[termNames != "(Intercept)" & !is.na(pValues) & pValues < alpha]
}

#' Fixed effects of the stage-2b omnibus model: the matched urge plus every
#' significant non-target urge, all in the stage-1 functional form.
#'
#' Args:
#'   domain (str): the matched urge domain.
#'   competitors (chr): significant non-target domains, at least one.
#'   form (str): "simple" or "crossed".
#'
#' Returns:
#'   str: e.g. "personUrgeDrug + momentUrgeDrug + personUrgeSweet +
#'     momentUrgeSweet".
OmnibusRhs <- function(domain, competitors, form) {
  urgeTerms <- vapply(c(domain, competitors), UrgeTerm, character(1),
                      form = form)
  paste(urgeTerms, collapse = " + ")
}

#' Enumerate the stage-3 quantity candidates.
#'
#'   additive    : `quant` shifts value but modulates no urge effect.
#'   nonadditive : how `quant` enters depends on the stage-2b model:
#'                 - a significant person x moment urge interaction carries the
#'                   whole urge structure through, so `quant` crosses every main
#'                   effect and the interaction, i.e. "(rhs) * quant". Main
#'                   effects are not screened individually in this case.
#'                 - otherwise (main effects only, or an interaction that did
#'                   not reach alpha) `quant` crosses only those main effects
#'                   that were significant.
#'
#' When nothing is significant the two candidates would coincide, so only the
#' additive model is returned and stage 3 reports Additive with no contrast.
#'
#' Returns:
#'   named list of RHS strings.
BuildQuantityCandidates <- function(rhs, model, alpha = SIGNIFICANCE_ALPHA) {
  candidates <- list(additive = paste(rhs, "+ quant"))
  sigTerms        <- SignificantFixedTerms(model, alpha)
  sigInteractions <- grep(":", sigTerms, fixed = TRUE, value = TRUE)

  if (length(sigInteractions) > 0) {
    candidates$nonadditive <- paste0("(", rhs, ") * quant")
  } else if (length(sigTerms) > 0) {
    candidates$nonadditive <- paste(
      c(rhs, "quant", paste0(sigTerms, ":quant")), collapse = " + "
    )
  }
  candidates
}

#' Turn the winning stage-2b key into the table label, e.g. "Drug-specific"
#' or "Nonspecific (Drug + Sweet)".
FormatSpecificityLabel <- function(bestName, domain) {
  if (identical(bestName, domain)) {
    return(paste0(DOMAIN_LABELS[[domain]], "-specific"))
  }
  parts <- strsplit(bestName, "+", fixed = TRUE)[[1]]
  paste0("Nonspecific (", paste(DOMAIN_LABELS[parts], collapse = " + "), ")")
}

#' Turn the winning stage-3 key into the table label.
FormatQuantityLabel <- function(bestName) {
  switch(bestName, additive = "Additive", nonadditive = "Nonadditive", bestName)
}

#' Object-name stem for a cell, e.g. "savorySavoryControl".
ModelNamePrefix <- function(spec) {
  # Group labels are upper case ("OUD"); title-casing them keeps the object
  # names camelCase.
  groupWord <- paste0(substr(spec$group, 1, 1),
                      tolower(substring(spec$group, 2)))
  paste0(spec$domain, DOMAIN_LABELS[[spec$domain]], groupWord)
}

#' Run the full pipeline for one (good x group) cell.
#'
#' Args:
#'   spec (list): one element of CELL_SPECS.
#'   data (tibble): the WTP data set.
#'
#' Returns:
#'   list holding every fit, every BIC table, the selected models, and the
#'   derived labels / evidence values for the summary table.
RunValueCell <- function(spec, data) {
  goodValue <- DOMAIN_GOODS[[spec$domain]]
  Fit <- function(rhs) {
    FitWtpValueModel(rhs, data, goodValue, spec$group, spec$excludeIds)
  }

  cat("\n\n================================================================\n")
  cat("  ", spec$group, " | ", spec$outcomeLabel,
      "  (good = ", goodValue, ")\n", sep = "")
  cat("================================================================\n")

  # --- Stage 1: functional form of the matched urge ---------------------------
  formFits  <- list(
    simple  = Fit(UrgeTerm(spec$domain, "simple")),
    crossed = Fit(UrgeTerm(spec$domain, "crossed"))
  )
  formSel <- SelectBestBic(formFits, label = "Stage 1: functional form")
  form <- formSel$bestName
  matchedRhs <- UrgeTerm(spec$domain, form)
  cat("Selected form:", form, "\n")

  # --- Stage 2a: non-target urges in place of the matched urge ----------------
  replacementFits <- lapply(
    stats::setNames(spec$competitors, spec$competitors),
    function(competitor) Fit(UrgeTerm(competitor, form))
  )
  termsByCompetitor <- lapply(replacementFits, SignificantFixedTerms)
  cat("\n-- Stage 2a: non-target urges replacing the matched urge --\n")
  for (competitor in names(termsByCompetitor)) {
    competitorTerms <- termsByCompetitor[[competitor]]
    cat("  ", competitor, ": significant at alpha =", SIGNIFICANCE_ALPHA, ":",
        if (length(competitorTerms)) paste(competitorTerms, collapse = ", ")
        else "none", "\n")
  }
  significantCompetitors <- names(termsByCompetitor)[
    lengths(termsByCompetitor) > 0
  ]

  # --- Stage 2b: specificity, matched urge vs. the omnibus model --------------
  specRhs  <- stats::setNames(list(matchedRhs), spec$domain)
  specFits <- stats::setNames(list(formSel$best), spec$domain)
  if (length(significantCompetitors) > 0) {
    omnibusKey <- paste(c(spec$domain, significantCompetitors), collapse = "+")
    specRhs[[omnibusKey]] <- OmnibusRhs(spec$domain, significantCompetitors,
                                        form)
    specFits[[omnibusKey]] <- Fit(specRhs[[omnibusKey]])
  }
  specSel   <- SelectBestBic(specFits, label = "Stage 2b: urge specificity")
  specLabel <- FormatSpecificityLabel(specSel$bestName, spec$domain)
  cat("Selected specificity:", specSel$bestName, "->", specLabel, "\n")
  print(summary(specSel$best))

  # --- Stage 3: quantity effects, built on the stage-2b winner ----------------
  sigTerms <- SignificantFixedTerms(specSel$best)
  cat("Significant at alpha =", SIGNIFICANCE_ALPHA, ":",
      if (length(sigTerms)) paste(sigTerms, collapse = ", ") else "none", "\n")
  cat("Quantity rule:",
      if (any(grepl(":", sigTerms, fixed = TRUE))) {
        "significant urge interaction -> quant crosses the full urge structure"
      } else if (length(sigTerms)) {
        "main effects only -> quant crosses the significant ones"
      } else {
        "nothing significant -> additive model only"
      }, "\n")

  quantRhs  <- BuildQuantityCandidates(specRhs[[specSel$bestName]],
                                       specSel$best, SIGNIFICANCE_ALPHA)
  for (key in names(quantRhs)) {
    cat("   ", key, ": value ~", quantRhs[[key]], "\n")
  }
  quantFits <- lapply(quantRhs, Fit)
  quantSel  <- SelectBestBic(quantFits, label = "Stage 3: quantity effects")
  quantLabel <- FormatQuantityLabel(quantSel$bestName)
  cat("Selected quantity effects:", quantSel$bestName, "->", quantLabel, "\n")
  print(summary(quantSel$best))

  list(
    group        = spec$group,
    domain       = spec$domain,
    good         = goodValue,
    outcomeLabel = spec$outcomeLabel,
    namePrefix = ModelNamePrefix(spec),

    form     = form,
    formFits = formFits,
    formBic  = formSel$bicTable,

    replacementFits        = replacementFits,
    significantCompetitors = significantCompetitors,

    specificityRhs      = specRhs,
    specificityFits     = specFits,
    specificityBic      = specSel$bicTable,
    specificityWinner   = specSel$best,
    specificityKey      = specSel$bestName,
    specificityLabel    = specLabel,
    specificityEvidence = specSel$evidence,

    significantTerms = sigTerms,

    quantityRhs      = quantRhs,
    quantityFits     = quantFits,
    quantityBic      = quantSel$bicTable,
    quantityWinner   = quantSel$best,
    quantityKey      = quantSel$bestName,
    quantityLabel    = quantLabel,
    quantityEvidence = quantSel$evidence
  )
}

#' Name of a cell's results entry, e.g. "controlSavory".
CellName <- function(spec) {
  paste0(tolower(spec$group), DOMAIN_LABELS[[spec$domain]])
}

#' One row of the model comparison table for a cell.
#'
#' Args:
#'   res (list): one RunValueCell() result.
#'
#' Returns:
#'   tibble: group, outcomeVariable, urgeSpecificity, dBicSpec,
#'     quantityEffects, dBicQuant.
SummarizeModelComparison <- function(res) {
  tibble::tibble(
    group           = res$group,
    outcomeVariable = res$outcomeLabel,
    urgeSpecificity = res$specificityLabel,
    dBicSpec        = round(res$specificityEvidence, 2),
    quantityEffects = res$quantityLabel,
    dBicQuant       = round(res$quantityEvidence, 2)
  )
}

#' One row of the model selection detail table for a cell: the functional
#' form, the non-target urges that entered the omnibus model, and the exact
#' formulas that won.
#'
#' Args:
#'   res (list): one RunValueCell() result.
#'
#' Returns:
#'   tibble: group, outcomeVariable, urgeForm, significantCompetitors,
#'     specificityModel, significantTerms, quantityModel.
SummarizeModelSelection <- function(res) {
  tibble::tibble(
    group                  = res$group,
    outcomeVariable        = res$outcomeLabel,
    urgeForm               = res$form,
    significantCompetitors = if (length(res$significantCompetitors)) {
      paste(res$significantCompetitors, collapse = ", ")
    } else {
      "none"
    },
    specificityModel = res$specificityRhs[[res$specificityKey]],
    significantTerms = paste(res$significantTerms, collapse = ", "),
    quantityModel    = res$quantityRhs[[res$quantityKey]]
  )
}

#' A cell's fits, named by the objects they are saved as, e.g.
#' "savorySavoryControlCrossedNonadd".
#'
#' Args:
#'   res (list): one RunValueCell() result.
#'
#' Returns:
#'   list: the stage-1 form fits, both BIC winners, and the stage-3 fits of
#'     the selected form.
CellModelObjects <- function(res) {
  formStem <- if (res$form == "crossed") "Crossed" else "Simple"
  quantityFits <- res$quantityFits
  names(quantityFits) <- paste0(formStem,
                                QUANT_NAME_SUFFIX[names(quantityFits)])
  fits <- c(list(Simple         = res$formFits$simple,
                 Crossed        = res$formFits$crossed,
                 Winner         = res$specificityWinner,
                 QuantityWinner = res$quantityWinner),
            quantityFits)
  names(fits) <- paste0(res$namePrefix, names(fits))
  fits
}
