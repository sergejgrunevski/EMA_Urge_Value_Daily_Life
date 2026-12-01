################################################################################
##                                                                            ##
##                            TABLE HELPERS                                   ##
##                                                                            ##
##  Helpers for the manuscript supplementary tables. The main entry point is  ##
##  BuildCoefTable() which formats the coefficients of either an lmer or a    ##
##  glmer model into a publication-ready data.frame, with profile-likelihood  ##
##  confidence intervals, an odds-ratio column for glmer models, and a        ##
##  scientific-notation fallback for very small estimates / SEs / p-values.   ##
##  Use SaveCoefTable() to drop the formatted table to a .docx file via       ##
##  flextable; SaveCoefTables() builds and saves every entry of               ##
##  COEF_TABLE_SPECS (coef_table_specs.R).                                    ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                              CONSTANTS                                     ##
##                                                                            ##
################################################################################


# Threshold below which numbers (estimates, SEs) are formatted in
# scientific-2-digit notation rather than rounded to 2 decimals.
SCIENTIFIC_NOTATION_THRESHOLD <- 0.01

# Confidence level for every reported interval: the coefficient tables, the
# group comparisons, the mixed-model contrasts and their Cohen's d, partial
# eta squared, and the urge correlations.
CONFIDENCE_LEVEL <- 0.95

# Relative deviance mismatch tolerated when profiling. lme4 compares the fit's
# deviance with the deviance it re-derives while profiling and aborts on any
# mismatch above its 1e-5 default; glmer optimizer noise alone can exceed that,
# whereas a mismatch that signals a missed optimum is larger by orders of
# magnitude.
PROFILE_DEV_MATCH_TOLERANCE <- 1e-4

# Standard significance-stars footnote.
SIGNIFICANCE_NOTE <- "* p < .05, ** p < .01, *** p < .001"

# Output directory for HMM regression tables.
HMM_TABLE_DIR <- file.path(RESULTS_TABLES_DIR, "hmm_regressions")

# Output directory for specificity / mechanism tables.
SPEC_TABLE_DIR <- file.path(RESULTS_TABLES_DIR, "specificity")
MECH_TABLE_DIR <- file.path(RESULTS_TABLES_DIR, "mechanism")

# Output directory for MOUD regression tables.
MOUD_TABLE_DIR <- file.path(RESULTS_TABLES_DIR, "moud_regressions")


################################################################################
##                                                                            ##
##                        COEFFICIENT TABLE BUILDER                           ##
##                                                                            ##
################################################################################

# Unicode mathematical-italic characters for inline statistical notation.
# These render as italic in any font with math symbols (Calibri, Arial,
# Times, etc.) without needing flextable-side post-processing.
ITALIC_T       <- "\U0001D461"  # MATHEMATICAL ITALIC SMALL T
ITALIC_P       <- "\U0001D45D"  # MATHEMATICAL ITALIC SMALL P
ITALIC_W       <- "\U0001D44A"  # MATHEMATICAL ITALIC CAPITAL W
ITALIC_CHI_SQ  <- "\U0001D712\U00B2"  # MATHEMATICAL ITALIC SMALL CHI + SUPERSCRIPT 2
ITALIC_D       <- "\U0001D451"  # MATHEMATICAL ITALIC SMALL D
ITALIC_R       <- "\U0001D45F"  # MATHEMATICAL ITALIC SMALL R
ITALIC_PHI     <- "\U0001D711"  # MATHEMATICAL ITALIC SMALL PHI
ITALIC_V       <- "\U0001D449"  # MATHEMATICAL ITALIC CAPITAL V
# Rank-biserial correlation. Unicode has no subscript b, so "rb" follows the
# italic r inline rather than as a true subscript.
RANK_BISERIAL_SYMBOL <- paste0(ITALIC_R, "rb")
TIMES_SIGN     <- "\U00D7"

# Helper: convert an integer (positive or negative) to a string of Unicode
# superscript digits and a superscript minus.
.ToUnicodeSuperscript <- function(n) {
    digits <- c("\U2070", "\U00B9", "\U00B2", "\U00B3", "\U2074",
                "\U2075", "\U2076", "\U2077", "\U2078", "\U2079")
    minus <- "\U207B"
    text <- as.character(abs(n))
    out <- paste0(digits[as.integer(strsplit(text, "")[[1]]) + 1L],
                  collapse = "")
    if (n < 0) paste0(minus, out) else out
}

#' Unified helper to format any number in Unicode scientific notation.
#' Handles negative numbers correctly for estimates.
.FormatUnicodeScientific <- function(value, decimals = 2) {
    if (is.na(value)) return(NA_character_)
    if (value == 0) return(format(0, nsmall = decimals))
    
    # Use abs() for log10 so negative estimates don't throw NaN
    exponent <- floor(log10(abs(value)))
    mantissa <- value / (10 ^ exponent)
    
    paste0(format(round(mantissa, decimals), nsmall = decimals),
           TIMES_SIGN,
           "10",
           .ToUnicodeSuperscript(exponent))
}

#' Format a numeric value using scientific notation if below
#' SCIENTIFIC_NOTATION_THRESHOLD, otherwise rounded to 2 decimals.
#'
#' Internal.
.FormatSmallOrRound <- function(values, withStars = FALSE) {
    vapply(values, function(x) {
        if (is.na(x)) {
            NA_character_
        } else if (abs(x) < SCIENTIFIC_NOTATION_THRESHOLD) {
            .FormatUnicodeScientific(x, decimals = 2)
        } else {
            format(round(x, 2), nsmall = 2)
        }
    }, character(1))
}


#' Format a vector of p-values: scientific notation with stars below the
#' threshold, otherwise 2-decimal rounding with stars.
#'
#' Internal.
.FormatPValues <- function(pValues) {
    vapply(pValues, function(p) {
        if (is.na(p)) return(NA_character_)
        
        # Calculate significance stars
        stars <- ""
        if (p < .001) stars <- "***"
        else if (p < .01) stars <- "**"
        else if (p < .05) stars <- "*"
        
        if (p < SCIENTIFIC_NOTATION_THRESHOLD) {
            paste0(.FormatUnicodeScientific(p, decimals = 2), stars)
        } else {
            paste0(format(round(p, 2), nsmall = 2), stars)
        }
    }, character(1))
}


#' Reorder confidence-interval rows to match the coefficient order of the
#' model summary, erroring if any coefficient is missing or its bounds are NA.
#'
#' A missing or NA bound means no interval could be computed for that
#' coefficient. Erroring keeps a silently blank cell out of a manuscript
#' table.
#'
#' Args:
#'   intervals (matrix): two-column interval matrix whose rows are named by
#'     coefficient, as returned by stats::confint().
#'   coefNames (chr): coefficient names, in the required output order.
#'
#' Returns:
#'   matrix: `intervals` restricted and reordered to `coefNames`.
#'
#' Internal.
.AlignIntervalRows <- function(intervals, coefNames) {
    missingIntervals <- setdiff(coefNames, rownames(intervals))
    if (length(missingIntervals) > 0) {
        stop(sprintf(
            "BuildCoefTable: no confidence interval returned for coefficient(s) %s",
            paste(missingIntervals, collapse = ", ")
        ), call. = FALSE)
    }
    
    aligned <- intervals[coefNames, , drop = FALSE]
    unbounded <- coefNames[!stats::complete.cases(aligned)]
    if (length(unbounded) > 0) {
        stop(sprintf(
            "BuildCoefTable: confidence interval bounds are NA for coefficient(s) %s",
            paste(unbounded, collapse = ", ")
        ), call. = FALSE)
    }
    
    aligned
}


#' Compute profile-likelihood confidence intervals for a mixed model's fixed
#' effects.
#'
#' Profiling aborts when it finds a deviance below the fit's own, which means
#' the optimizer stopped short of the maximum likelihood; that error is left to
#' propagate rather than falling back to another interval type.
#'
#' Args:
#'   model (lmerMod or glmerMod): fitted model.
#'   coefNames (chr): coefficient names, in the required output order.
#'
#' Returns:
#'   matrix: one row per name in `coefNames`, lower bound then upper.
#'
#' Internal.
.ProfileConfidenceIntervals <- function(model, coefNames) {
    intervals <- stats::confint(model, parm = "beta_", method = "profile",
                                level = CONFIDENCE_LEVEL,
                                devmatchtol = PROFILE_DEV_MATCH_TOLERANCE)
    .AlignIntervalRows(intervals, coefNames)
}


#' Format interval bounds as "[lower,upper]", reusing the scientific-notation
#' fallback applied to estimates and standard errors.
#'
#' Args:
#'   lowerBounds (numeric): lower interval bounds.
#'   upperBounds (numeric): upper interval bounds.
#'
#' Returns:
#'   character: one formatted interval per bound pair.
#'
#' Internal.
.FormatIntervals <- function(lowerBounds, upperBounds) {
    paste0("[", .FormatSmallOrRound(lowerBounds), ",",
           .FormatSmallOrRound(upperBounds), "]")
}


#' Build a publication-ready coefficient table from an lmer or glmer model.
#'
#' Auto-detects which by inspecting `summary(model)$coefficients`. lmer
#' (with lmerTest) returns 5 columns (Estimate, SE, df, t, p); glmer
#' returns 4 (Estimate, SE, z, p). The output column set adapts:
#' lmer tables include `df` and `t`; glmer tables include only `t` (which
#' actually holds z values).
#'
#' `ci95` holds the profile-likelihood interval for the fixed effect, on the
#' same scale as `beta` (log-odds for glmer). glmer tables lead with
#' `oR`, the odds ratio exp(beta); note that `ci95` stays on the log-odds
#' scale and so does not bracket `oR`.
#'
#' Args:
#'   model (lmerMod or glmerMod): fitted model.
#'   measureNames (chr): row labels for each coefficient, in order.
#'
#' Returns:
#'   data.frame with columns: measure, [oR,] beta, ci95, standardError,
#'   [df,] t, pFormatted.
BuildCoefTable <- function(model, measureNames) {
    coefMatrix <- summary(model)$coefficients
    
    if (nrow(coefMatrix) != length(measureNames)) {
        stop(sprintf(
            "BuildCoefTable: model has %d coefficients but %d measureNames provided",
            nrow(coefMatrix), length(measureNames)
        ), call. = FALSE)
    }
    
    isLmer <- ncol(coefMatrix) == 5
    isGlmer <- ncol(coefMatrix) == 4
    if (!isLmer && !isGlmer) {
        stop(sprintf(
            "BuildCoefTable: expected 4 (glmer) or 5 (lmer) coefficient columns, got %d",
            ncol(coefMatrix)
        ), call. = FALSE)
    }
    
    if (isLmer) {
        estimates <- coefMatrix[, 1]
        stdErrs   <- coefMatrix[, 2]
        dfVals    <- coefMatrix[, 3]
        tVals     <- coefMatrix[, 4]
        pValues   <- coefMatrix[, 5]
    } else {
        estimates <- coefMatrix[, 1]
        stdErrs   <- coefMatrix[, 2]
        dfVals    <- NA
        tVals     <- coefMatrix[, 3]
        pValues   <- coefMatrix[, 4]
    }
    
    intervals <- .ProfileConfidenceIntervals(model, rownames(coefMatrix))
    
    out <- data.frame(
        row.names     = NULL,
        measure       = measureNames,
        beta          = .FormatSmallOrRound(estimates),
        ci95          = .FormatIntervals(intervals[, 1], intervals[, 2]),
        standardError = .FormatSmallOrRound(stdErrs),
        t             = round(tVals, 2),
        pFormatted    = .FormatPValues(pValues),
        stringsAsFactors = FALSE
    )
    
    if (isLmer) {
        out <- cbind(out["measure"],
                     out[c("beta", "ci95", "standardError")],
                     df = round(dfVals, 2),
                     out[c("t", "pFormatted")])
    } else {
        out <- cbind(out["measure"],
                     oR = .FormatSmallOrRound(exp(estimates)),
                     out[c("beta", "ci95", "standardError", "t", "pFormatted")])
    }
    
    out
}


#' Save a flextable as .docx, creating its directory first.
#'
#' flextable::save_as_docx() errors when the target directory is missing, so
#' a fresh results/ tree or a new table folder would otherwise need creating
#' by hand.
#'
#' Args:
#'   table (flextable): the table to save.
#'   outputPath (str): full path including filename and .docx extension.
#'
#' Returns:
#'   NULL, invisibly.
SaveTableDocx <- function(table, outputPath) {
    dir.create(dirname(outputPath), recursive = TRUE, showWarnings = FALSE)
    flextable::save_as_docx(table, path = outputPath)
    invisible(NULL)
}


#' Convert a coefficient table to a flextable using rempsyc::nice_table()
#' and save as .docx. Wrapper that adds the standard significance footnote.
#'
#' Args:
#'   coefTable (data.frame): output of BuildCoefTable().
#'   outputPath (str): full path including filename and .docx extension.
#'   note (str): footnote text; defaults to SIGNIFICANCE_NOTE.
#'
#' Returns:
#'   flextable, invisibly.
SaveCoefTable <- function(coefTable, outputPath,
                          note = SIGNIFICANCE_NOTE) {
    ft <- rempsyc::nice_table(coefTable, note = note)
    SaveTableDocx(ft, outputPath)
    invisible(ft)
}


#' Build and save every coefficient table as {tableDir}/{stem}.docx.
#'
#' Models are looked up in `modelEnv` without inheritance, so a spec naming
#' the wrong object errors instead of picking up a stray binding.
#'
#' Args:
#'   specs (list): COEF_TABLE_SPECS.
#'   modelEnv (environment): holds the fitted model named by each spec.
#'
#' Returns:
#'   NULL, invisibly.
SaveCoefTables <- function(specs, modelEnv) {
    for (spec in specs) {
        # A failure inside profiling does not name its model; this line does.
        message("Building ", spec$stem)
        model <- get(spec$model, envir = modelEnv, inherits = FALSE)
        outputPath <- file.path(spec$tableDir, paste0(spec$stem, ".docx"))
        SaveCoefTable(BuildCoefTable(model, spec$measureNames), outputPath)
    }
    invisible(NULL)
}


################################################################################
##                                                                            ##
##                  APA DEMOGRAPHIC / CLINICAL TABLE BUILDERS                 ##
##                                                                            ##
##  Helpers that build one cell of the Table-1 demographics summary at a      ##
##  time. Each takes a vector and returns a single formatted string.          ##
##  BuildApaDemographicTable() assembles the table from the row-spec list     ##
##  APA_ROW_SPECS in tables.R.                                                ##
##                                                                            ##
################################################################################


OUD_ONLY_PLACEHOLDER <- "/"

# Education answers merged into a combined Table 1 category, as answer =
# category. Other answers are kept as they are.
EDUCATION_RECODES <- c(
    "Some college"      = "Some college/college completed",
    "College complete"  = "Some college/college completed",
    "Some graduate"     = "Some graduate/graduate completed",
    "Graduate complete" = "Some graduate/graduate completed"
)

# Phi and V get a one-sided noncentral chi-square interval. The chi-square
# test is one-tailed, so this is the interval whose lower bound excludes zero
# exactly when p < .05, as for partial eta squared in
# descriptives_correlations.R. The upper bound is pinned at 1.
NOMINAL_EFFECT_SIZE_CI_ALTERNATIVE <- "greater"

# Column in which effectsize reports the estimate for each comparison type.
EFFECT_SIZE_ESTIMATE_COLUMNS <- c(t = "Cohens_d", wilcox = "r_rank_biserial")


#' Merge education answers into their combined Table 1 categories.
#'
#' Args:
#'   answers (chr): Education answers. NA stays NA.
#'
#' Returns:
#'   chr: The EDUCATION_RECODES category for listed answers, otherwise the
#'     answer itself.
RecodeEducation <- function(answers) {
    isRecoded <- answers %in% names(EDUCATION_RECODES)
    recodedAnswers <- unname(EDUCATION_RECODES[answers])
    dplyr::if_else(isRecoded, recodedAnswers, answers)
}


#' Null-coalescing operator used by the cell builders.
`%||%` <- function(x, y) if (is.null(x)) y else x


#' Format a number to a fixed number of decimal places with a thousands
#' separator. Used as the single number-formatter for every cell in the
#' demographics table so that 1,234.56 and 12.34 both look right.
#'
#' Args:
#'   value (numeric): scalar to format.
#'   prefix (str): optional prefix (e.g. "$" for monetary values).
#'   decimals (int): number of decimal places. Default 2 to match
#'     APA-style two-decimal reporting; pass 0 for integer-looking
#'     output like dollar amounts.
#'
#' Returns:
#'   character(1): formatted number.
FormatNumber <- function(value, prefix = "", decimals = 2) {
    paste0(prefix,
           format(round(value, decimals), big.mark = ",", scientific = FALSE,
                  trim = TRUE, nsmall = decimals))
}


#' Format a p-value. Switches to Unicode-superscript scientific notation
#' (e.g. "2.61×10⁻⁴") when the value would round to 0 at two decimal
#' places. Otherwise prints to two decimals.
#'
#' Args:
#'   value (numeric): scalar p-value.
#'
#' Returns:
#'   character(1): formatted p-value, no "p=" prefix.
FormatPValue <- function(value) {
    if (is.na(value)) return(NA_character_)
    if (round(value, 2) == 0) {
        .FormatUnicodeScientific(value, decimals = 2)
    } else {
        format(round(value, 2), nsmall = 2)
    }
}


#' Format a numeric vector as "mean (sd)" with comma-thousands separation.
#' NA inputs are skipped.
FormatMeanSd <- function(values) {
    paste0(FormatNumber(mean(values, na.rm = TRUE)),
           " (", FormatNumber(sd(values, na.rm = TRUE)), ")")
}


#' Format the share of a vector matching `category` as a percentage string.
#'
#' The denominator counts only non-missing values, so percentages describe the
#' same participants as the complete-case chi-square comparisons.
#'
#' Args:
#'   values (vector): one group's values of a categorical column.
#'   category (str or num): the value whose share is reported.
#'
#' Returns:
#'   character(1): the percentage, e.g. "42.50%".
#'
#' Raises:
#'   Errors if every value is missing, since no share can be computed.
FormatPercent <- function(values, category) {
    nNonMissing <- sum(!is.na(values))
    if (nNonMissing == 0) {
        stop("Cannot compute a percentage: every value is missing.", call. = FALSE)
    }
    nMatching <- sum(values == category, na.rm = TRUE)
    paste0(FormatNumber(100 * nMatching / nNonMissing), "%")
}


#' Format a numeric vector as "min-max Median=med".
#'
#' Args:
#'   values (numeric): vector to summarize.
#'   prefix (str): per-number prefix (e.g. "$").
#'   decimals (int): decimal places passed through to FormatNumber.
FormatRangeMedian <- function(values, prefix = "", decimals = 2) {
    paste0(FormatNumber(min(values, na.rm = TRUE),    prefix = prefix,
                        decimals = decimals),
           "-",
           FormatNumber(max(values, na.rm = TRUE),    prefix = prefix,
                        decimals = decimals),
           " Median=",
           FormatNumber(median(values, na.rm = TRUE), prefix = prefix,
                        decimals = decimals))
}


#' Format the median of a numeric vector, used for MOUD-dose cells.
FormatMedian <- function(values, decimals = 2) {
    FormatNumber(median(values, na.rm = TRUE), decimals = decimals)
}


#' Compute a single APA-table cell for one row spec and one group.
#'
#' Args:
#'   rowSpec (list): one element of the demographics row config. Must
#'     contain `type`, may contain `column`, `category`,
#'     `subsetColumn`, `subsetValue`, `oudOnly`, `prefix`,
#'     `decimals`.
#'   data (data.frame): the demographics tibble filtered to a single
#'     group (CONTROL or OUD).
#'   groupValue (str): the group value, used to apply OUD-only logic.
#'
#' Returns:
#'   character(1): the formatted cell string.
ComputeApaDemographicCell <- function(rowSpec, data, groupValue) {
    if (isTRUE(rowSpec$oudOnly) && groupValue != OUD_GROUP) {
        return(OUD_ONLY_PLACEHOLDER)
    }
    switch(rowSpec$type,
           meanSd       = FormatMeanSd(data[[rowSpec$column]]),
           percent      = FormatPercent(data[[rowSpec$column]], rowSpec$category),
           rangeMedian  = FormatRangeMedian(data[[rowSpec$column]],
                                            prefix   = rowSpec$prefix   %||% "",
                                            decimals = rowSpec$decimals %||% 2),
           subsetMedian = FormatMedian(
               data[[rowSpec$column]][data[[rowSpec$subsetColumn]] == rowSpec$subsetValue]
           ),
           sectionHeader = NA_character_,
           stop("Unknown rowSpec$type: ", rowSpec$type, call. = FALSE)
    )
}


#' Build the Table 1 cells: one row per group, one column per row spec.
#'
#' Args:
#'   rowSpecs (list): row specifications, see ComputeApaDemographicCell().
#'   data (data.frame): the demographics table, with a `group` column.
#'   groupLevels (chr): groups, in row order.
#'
#' Returns:
#'   tibble: `group` plus one character column per row spec label.
BuildApaDemographicTable <- function(rowSpecs, data, groupLevels) {
    apaTable <- tibble::tibble(group = groupLevels)
    for (spec in rowSpecs) {
        apaTable[[spec$label]] <- vapply(groupLevels, function(groupValue) {
            ComputeApaDemographicCell(
                rowSpec    = spec,
                data       = data[data$group == groupValue, ],
                groupValue = groupValue
            )
        }, character(1))
    }
    apaTable
}


#' Format a test statistic or effect size to two decimals, falling back to
#' Unicode scientific notation when that rounding would print a non-zero
#' value as "0.00".
#'
#' `FormatNumber()` alone would collapse a small-but-real chi-square or phi
#' to zero and read as a null result. The threshold is "would display as
#' zero" rather than SCIENTIFIC_NOTATION_THRESHOLD, matching FormatPValue()
#' and keeping legible values like 0.01 in decimal form. A value that is
#' exactly zero stays "0.00", which is already exact.
#'
#' Args:
#'   value (numeric): scalar statistic or effect size.
#'
#' Returns:
#'   character(1): formatted value.
#'
#' Internal.
.FormatComparisonValue <- function(value) {
    value <- as.numeric(value)
    if (value != 0 && round(value, 2) == 0) {
        .FormatUnicodeScientific(value)
    } else {
        FormatNumber(value)
    }
}


#' Values of one column for a single group, NAs dropped.
#'
#' Dropping NAs here means every effect size is built from the same
#' observations that `t.test()`, `wilcox.test()`, and `table()` keep
#' internally.
#'
#' Args:
#'   data (data.frame): one row per participant, with a `group` column.
#'   column (str): name of the column to extract.
#'   groupValue (str): the group whose values to return.
#'
#' Returns:
#'   vector: that group's non-missing values of `column`.
#'
#' Internal.
.GroupValues <- function(data, column, groupValue) {
    values <- data[[column]][data$group == groupValue]
    values[!is.na(values)]
}


#' Group-by-category contingency table for a chi-square comparison.
#'
#' Categories are taken as character so that only those observed become
#' columns. An unused factor level would otherwise stay as an empty column,
#' whose zero expected counts make the chi-square undefined.
#'
#' Args:
#'   controlValues (vector): the control group's categories, NAs removed.
#'   oudValues (vector): the OUD group's categories, NAs removed.
#'
#' Returns:
#'   table: 2 x k counts, rows the two groups, columns the observed categories.
#'
#' Internal.
.GroupContingencyTable <- function(controlValues, oudValues) {
    group <- rep(c(CONTROL_GROUP, OUD_GROUP),
                 times = c(length(controlValues), length(oudValues)))
    table(group, as.character(c(controlValues, oudValues)))
}


#' Run the significance test behind one group comparison.
#'
#' Args:
#'   type (str): "t" (Welch), "wilcox", or "chisq".
#'   controlValues (vector): the control group's values, NAs removed.
#'   oudValues (vector): the OUD group's values, NAs removed.
#'
#' Returns:
#'   htest: the test result.
#'
#' Internal.
.RunGroupTest <- function(type, controlValues, oudValues) {
    switch(type,
           t      = stats::t.test(controlValues, oudValues),
           wilcox = stats::wilcox.test(controlValues, oudValues),
           chisq  = stats::chisq.test(
               .GroupContingencyTable(controlValues, oudValues), correct = FALSE
           ),
           stop("Unknown comparison type: ", type, call. = FALSE)
    )
}


#' Cohen's d or the rank-biserial correlation with its analytic interval.
#'
#' d uses the pooled standard deviation, the classical definition, even though
#' the accompanying test is Welch's t; its interval inverts the noncentral t.
#' The rank-biserial correlation is Kerby's (2014) simple difference, which a
#' reader can verify from the reported W as 2 * W / (n_control * n_oud) - 1;
#' its interval is the Fisher-z one. Both are signed control minus OUD, so
#' they match the sign of the reported statistic.
#'
#' Args:
#'   type (str): "t" or "wilcox".
#'   controlValues (numeric): the control group's values, NAs removed.
#'   oudValues (numeric): the OUD group's values, NAs removed.
#'   ciLevel (num): two-sided confidence level, e.g. 0.95.
#'
#' Returns:
#'   list: estimate (num), interval (num, length 2).
#'
#' Internal.
.AnalyticEffectSize <- function(type, controlValues, oudValues, ciLevel) {
    effectSizeTable <- switch(type,
                              t      = effectsize::cohens_d(controlValues, oudValues,
                                                            pooled_sd = TRUE, ci = ciLevel),
                              wilcox = effectsize::rank_biserial(controlValues, oudValues,
                                                                 ci = ciLevel),
                              stop("Unknown comparison type: ", type, call. = FALSE)
    )
    list(
        estimate = effectSizeTable[[EFFECT_SIZE_ESTIMATE_COLUMNS[[type]]]],
        interval = c(effectSizeTable$CI_low, effectSizeTable$CI_high)
    )
}


#' Phi or Cramer's V with a one-sided noncentral chi-square interval.
#'
#' Both measures share the formula sqrt(chi-square / (N * min(rows, cols) - 1)),
#' which reduces to sqrt(chi-square / N) whenever one margin has two levels.
#' Every table here is grouped by group, so phi and Cramer's V coincide
#' numerically and only the reported symbol differs. The estimate and interval
#' come from the reported (uncorrected) chi-square, so a reader can verify
#' them from the statistic printed beside them. `adjust = FALSE` keeps the
#' unadjusted V, which effectsize would otherwise bias-correct by default.
#'
#' Args:
#'   testObject (htest): output of `chisq.test()` on a two-way table.
#'   ciLevel (num): one-sided confidence level, e.g. 0.95.
#'
#' Returns:
#'   list: estimate (num), interval (num, length 2; the upper bound is 1).
#'
#' Internal.
.NoncentralCramersV <- function(testObject, ciLevel) {
    tableDimensions <- dim(testObject$observed)
    effectSizeTable <- effectsize::chisq_to_cramers_v(
        chisq       = unname(testObject$statistic),
        n           = sum(testObject$observed),
        nrow        = tableDimensions[1],
        ncol        = tableDimensions[2],
        adjust      = FALSE,
        ci          = ciLevel,
        alternative = NOMINAL_EFFECT_SIZE_CI_ALTERNATIVE
    )
    list(
        estimate = effectSizeTable$Cramers_v,
        interval = c(effectSizeTable$CI_low, effectSizeTable$CI_high)
    )
}


#' Compare CONTROL with OUD on one column: significance test, effect size, and
#' a confidence interval for the effect size.
#'
#' The effect size depends on the test: Cohen's d for Welch's t and the
#' rank-biserial correlation for Wilcoxon, each with a two-sided analytic
#' interval (see .AnalyticEffectSize()), and phi or Cramer's V for chi-square,
#' with a one-sided noncentral chi-square interval (see
#' NOMINAL_EFFECT_SIZE_CI_ALTERNATIVE).
#'
#' Args:
#'   data (data.frame): one row per participant, with a `group` column holding
#'     CONTROL_GROUP and OUD_GROUP.
#'   column (str): the column to compare.
#'   type (str): "t", "wilcox", or "chisq".
#'   ciLevel (num): confidence level of the interval.
#'
#' Returns:
#'   list: type (str), test (htest), effectSize (num), effectSizeCi (num,
#'     length 2), ciLevel (num).
CompareGroups <- function(data, column, type, ciLevel = CONFIDENCE_LEVEL) {
    if (!column %in% names(data)) {
        stop(sprintf("Column '%s' is not in the data.", column), call. = FALSE)
    }
    # Control first, so signed statistics read as control minus OUD.
    controlValues <- .GroupValues(data, column, CONTROL_GROUP)
    oudValues     <- .GroupValues(data, column, OUD_GROUP)
    testObject <- .RunGroupTest(type, controlValues, oudValues)
    effectSize <- if (type == "chisq") {
        .NoncentralCramersV(testObject, ciLevel)
    } else {
        .AnalyticEffectSize(type, controlValues, oudValues, ciLevel)
    }
    
    list(
        type         = type,
        test         = testObject,
        effectSize   = effectSize$estimate,
        effectSizeCi = effectSize$interval,
        ciLevel      = ciLevel
    )
}


#' Format the test statistic with its degrees of freedom, e.g.
#' "t(58.21)=1.23".
#'
#' Args:
#'   testObject (htest): output of t.test / chisq.test / wilcox.test.
#'   type (str): "t", "chisq", or "wilcox".
#'
#' Returns:
#'   character(1): symbol, df where the test has one, and value.
#'
#' Internal.
.FormatTestStatistic <- function(testObject, type) {
    statisticText <- .FormatComparisonValue(testObject$statistic)
    switch(type,
           # Welch's t df is fractional, so it keeps the default two decimals.
           t      = paste0(ITALIC_T, "(", FormatNumber(testObject$parameter), ")=",
                           statisticText),
           chisq  = paste0(ITALIC_CHI_SQ, "(",
                           FormatNumber(testObject$parameter, decimals = 0), ")=",
                           statisticText),
           # The rank-sum W has no degrees of freedom to report.
           wilcox = paste0(ITALIC_W, "=", statisticText),
           stop("Unknown comparison type: ", type, call. = FALSE)
    )
}


#' Italic symbol of the effect size reported for one comparison.
#'
#' Args:
#'   testObject (htest): output of t.test / chisq.test / wilcox.test.
#'   type (str): "t", "chisq", or "wilcox".
#'
#' Returns:
#'   character(1): d, rank-biserial r, phi (2 x 2 chi-square), or V (larger
#'     chi-square).
#'
#' Internal.
.EffectSizeSymbol <- function(testObject, type) {
    switch(type,
           t      = ITALIC_D,
           wilcox = RANK_BISERIAL_SYMBOL,
           chisq  = if (all(dim(testObject$observed) == 2)) ITALIC_PHI else ITALIC_V,
           stop("Unknown comparison type: ", type, call. = FALSE)
    )
}


#' Format a confidence interval as e.g. "95% CI [0.12, 0.85]".
#'
#' Args:
#'   interval (numeric): length-2 vector of lower and upper bounds.
#'   ciLevel (num): confidence level, e.g. 0.95.
#'
#' Returns:
#'   character(1): formatted interval.
#'
#' Internal.
.FormatConfidenceInterval <- function(interval, ciLevel) {
    paste0(FormatNumber(100 * ciLevel, decimals = 0), "% CI [",
           .FormatComparisonValue(interval[1]), ", ",
           .FormatComparisonValue(interval[2]), "]")
}


#' Format one group comparison as
#' "statistic(df)=value, p=value, effect size=value, 95% CI [low, high]".
#'
#' Statistic, p, and effect-size symbols are rendered with Unicode mathematical
#' italics so they appear italic in Word and PDF without flextable-side
#' post-processing.
#'
#' Args:
#'   comparison (list): output of CompareGroups().
#'
#' Returns:
#'   character(1): formatted comparison string.
FormatComparison <- function(comparison) {
    testObject <- comparison$test
    paste0(
        .FormatTestStatistic(testObject, comparison$type), ", ",
        ITALIC_P, "=", FormatPValue(testObject$p.value), ", ",
        .EffectSizeSymbol(testObject, comparison$type), "=",
        .FormatComparisonValue(comparison$effectSize), ", ",
        .FormatConfidenceInterval(comparison$effectSizeCi, comparison$ciLevel)
    )
}


################################################################################
##                                                                            ##
##                  HMM TRANSITION / EMISSION TABLE BUILDERS                  ##
##                                                                            ##
##  Render a fitted m=2 HMM's transition and emission posterior summaries     ##
##  as a single APA-style Word table (one row per FROM-state on the           ##
##  transition half, one row per state on the emission half).                 ##
##                                                                            ##
##  The chain object is the four-chain list produced by FitMhmm() and         ##
##  consumed by HmmTransMeansHdis() / HmmEmissMeansHdis(), which are          ##
##  defined in hmm_code_resources.R.                                          ##
##                                                                            ##
################################################################################


#' Format a posterior summary as "mean (low, high)" using FormatNumber for
#' the comma-thousands / decimal-places behavior shared with Table 1.
.FormatPosteriorCell <- function(meanValue, lowValue, highValue) {
    paste0(FormatNumber(meanValue), " (",
           FormatNumber(lowValue),  ", ",
           FormatNumber(highValue), ")")
}


#' Build the transition half of an HMM summary table.
#'
#' Reshapes the long-format output of HmmTransMeansHdis() into an m x m
#' tibble whose rows are FROM states, columns are TO states, and cells
#' are "mean (low, high)" strings.
#'
#' Args:
#'   markovObject (list of mHMM): four-chain fitted-model list.
#'   stateLabels (named chr): mapping from state code (e.g. "S1",
#'     "S2") to display label (e.g. "Baseline", "Sweet Craving"). The
#'     **order** of entries determines the row/column order in the
#'     output: put the state you want first (typically "Baseline")
#'     first in the vector.
#'
#' Returns:
#'   tibble: (m + 1) x (m + 1). Row 1 is the column header row (label
#'   = "FROM \\ TO"). Subsequent rows are FROM states.
BuildHmmTransitionTable <- function(markovObject, stateLabels) {
    if (length(stateLabels) != 2L) {
        stop("BuildHmmTransitionTable currently assumes m = 2; got ",
             length(stateLabels), " state labels.", call. = FALSE)
    }
    raw <- HmmTransMeansHdis(markovObject)
    orderedCodes <- names(stateLabels)
    cells <- matrix(NA_character_, nrow = 2, ncol = 2,
                    dimnames = list(orderedCodes, orderedCodes))
    for (from in orderedCodes) {
        for (to in orderedCodes) {
            row <- raw[raw$state == paste0(from, "to", to), ]
            cells[from, to] <- .FormatPosteriorCell(row$mean, row$hdiLow,
                                                    row$hdiHigh)
        }
    }
    out <- as.data.frame(cells, stringsAsFactors = FALSE)
    colnames(out) <- stateLabels
    out <- tibble::rownames_to_column(out, var = "FROM")
    out$FROM <- stateLabels[out$FROM]
    out
}


#' Build the emission half of an HMM summary table.
#'
#' Reshapes the long-format output of HmmEmissMeansHdis() into an m x q
#' tibble whose rows are states and columns are dependent variables.
#'
#' Args:
#'   markovObject: as above.
#'   stateLabels: as above.
#'   emissionLabels (named chr): mapping from dep-var name in the
#'     model (e.g. "momentUrge", "momentValue") to display label. May contain
#'     Unicode subscript characters for APA-style labels like
#'     "Sweet Urge\\u2098\\u2092\\u2098\\u2091\\u2099\\u209c"
#'     (subscript "Moment").
#'
#' Returns:
#'   tibble: one row per state, columns are the emission labels.
BuildHmmEmissionTable <- function(markovObject, stateLabels,
                                  emissionLabels) {
    raw <- HmmEmissMeansHdis(markovObject)
    orderedCodes <- names(stateLabels)
    orderedVars  <- names(emissionLabels)
    cells <- matrix(NA_character_, nrow = length(orderedCodes),
                    ncol = length(orderedVars),
                    dimnames = list(orderedCodes, orderedVars))
    for (stateCode in orderedCodes) {
        # mu_1 corresponds to S1, mu_2 to S2, etc.
        muName <- paste0("mu_", which(c("S1", "S2") == stateCode))
        for (varName in orderedVars) {
            row <- raw[raw$dep == varName & raw$mu == muName, ]
            cells[stateCode, varName] <- .FormatPosteriorCell(row$mean,
                                                              row$hdiLow,
                                                              row$hdiHigh)
        }
    }
    out <- as.data.frame(cells, stringsAsFactors = FALSE)
    colnames(out) <- emissionLabels
    out <- tibble::rownames_to_column(out, var = "state")
    out$state <- stateLabels[out$state]
    out
}


#' Build a fitted model's group-level transition matrix as a `markovchain`
#' object, ready for markovchain::steadyStates().
#'
#' The rows and columns are ordered baseline first, and named for what the
#' states mean rather than for the numbering mHMM happened to return, so
#' the steady-state probabilities cannot come back attached to the wrong
#' state after a refit.
#'
#' Args:
#'   markovObject (list of mHMM): four-chain fitted-model list.
#'   cravingState (int): output of IdentifyCravingState().
#'   name (str): name carried on the `markovchain` object.
#'
#' Returns:
#'   markovchain: 2 x 2 transition matrix over
#'     c(STATE_NAME_BASELINE, STATE_NAME_CRAVING).
BuildHmmMarkovChain <- function(markovObject, cravingState, name) {
    stateLabels <- HmmStateLabels(cravingState,
                                  cravingLabel  = STATE_NAME_CRAVING,
                                  baselineLabel = STATE_NAME_BASELINE)
    orderedCodes <- names(stateLabels)
    raw <- HmmTransMeansHdis(markovObject)
    
    probs <- matrix(NA_real_,
                    nrow = length(stateLabels), ncol = length(stateLabels),
                    dimnames = list(unname(stateLabels),
                                    unname(stateLabels)))
    for (from in orderedCodes) {
        for (to in orderedCodes) {
            probs[stateLabels[from], stateLabels[to]] <-
                raw$mean[raw$state == paste0(from, "to", to)]
        }
    }
    
    methods::new("markovchain", states = unname(stateLabels),
                 transitionMatrix = probs, name = name)
}


#' Build a combined HMM summary flextable and write it to a .docx.
#'
#' Composes the transition and emission halves into the single layout
#' shown in the project's APA reference image: a transition-probability
#' block above an emission-probability block, sharing the same two
#' state-column headers.
#'
#' Args:
#'   markovObject (list of mHMM): four-chain fitted-model list.
#'   cravingState (int): output of IdentifyCravingState(), saved with the
#'     model bundle. Decides which state code each display label attaches
#'     to, so a refit that returns the states in the opposite order does
#'     not silently mislabel the table.
#'   cravingLabel (str): display label for the craving state, e.g.
#'     "Drug Craving".
#'   emissionLabels (named chr): named with model dep-var names
#'     ("momentUrge", "momentValue"), in display order. Use Unicode
#'     subscripts for APA subscript notation.
#'   path (str): full file path for the .docx output.
#'   baselineLabel (str): display label for the baseline state.
#'
#' Returns:
#'   flextable: the rendered table (invisibly).
BuildAndSaveHmmTable <- function(markovObject, cravingState, cravingLabel,
                                 emissionLabels, path,
                                 baselineLabel = "Baseline") {
    stateLabels <- HmmStateLabels(cravingState, cravingLabel, baselineLabel)
    
    trans <- BuildHmmTransitionTable(markovObject, stateLabels)
    emiss <- BuildHmmEmissionTable(markovObject, stateLabels,
                                   emissionLabels)
    
    stateDisplay <- unname(stateLabels)
    emissDisplay <- unname(emissionLabels)
    
    # Assemble a single data frame with consistent column count (4):
    # col 1 = row label, col 2 = sub-row label (only used for FROM states),
    # col 3 = first state column, col 4 = second state column.
    # Section-header rows use NAs that flextable later merges across.
    combined <- tibble::tibble(
        section = c("TRANSITION PROBABILITY MATRIX",
                    "FROM", "FROM",
                    "EMISSION PROBABILITY MATRIX",
                    stateDisplay[1], stateDisplay[2]),
        subrow  = c(NA_character_,
                    stateDisplay[1], stateDisplay[2],
                    NA_character_,
                    NA_character_, NA_character_),
        colA    = c(stateDisplay[1],
                    trans[[2]][1], trans[[2]][2],
                    emissDisplay[1],
                    emiss[[2]][1], emiss[[2]][2]),
        colB    = c(stateDisplay[2],
                    trans[[3]][1], trans[[3]][2],
                    emissDisplay[2],
                    emiss[[3]][1], emiss[[3]][2])
    )
    
    ft <- flextable::flextable(combined) %>%
        flextable::delete_part(part = "header") %>%
        # Title-cell merges: TRANSITION/EMISSION span the first two columns;
        # the second-row TO-header span spans colA + colB is implicit since
        # they share the state-display labels.
        flextable::merge_at(i = 1, j = 1:2) %>%
        flextable::merge_at(i = 2:3, j = 1) %>%
        flextable::merge_at(i = 4, j = 1:2) %>%
        flextable::align(align = "center", part = "all") %>%
        flextable::valign(valign = "center", part = "all") %>%
        # Bold + underline the section headers.
        flextable::bold(i = c(1, 2, 4), j = 1, bold = TRUE) %>%
        # Add the APA note at the bottom.
        flextable::add_footer_lines(values = flextable::as_paragraph(
            flextable::as_i("Note. "),
            "Numbers represent means (with 95% highest density intervals in parentheses)."
        )) %>%
        flextable::autofit()
    
    SaveTableDocx(ft, path)
    invisible(ft)
}


################################################################################
##                                                                            ##
##                           MODEL COMPARISON TABLE                           ##
##                                                                            ##
################################################################################

#' Append a BIC difference to a model-selection label.
#'
#' A cell with only one candidate model (no significant non-target urge, or
#' no significant urge term to cross with quantity) has no BIC difference, so
#' it gets the label alone rather than "(NA)".
#'
#' Args:
#'   label (chr): selection labels, e.g. "Drug-specific".
#'   dbic (num): BIC differences aligned with `label`; NA where no comparison
#'     was made.
#'
#' Returns:
#'   chr: e.g. "Drug-specific (-14.8)", or "Drug-specific" where `dbic` is NA.
LabelWithBic <- function(label, dbic) {
    dplyr::if_else(is.na(dbic), label, paste0(label, " (", dbic, ")"))
}


################################################################################
##                                                                            ##
##                            HMM SIMULATION TABLE                            ##
##                                                                            ##
################################################################################

# Dependent variables of the Drug HMM, in the order BuildCellHmmInput()
# feeds them to mHMM: momentUrge (dep1), then momentValue (dep2).
SIMULATION_DEP_LABELS <- c("Drug Urge", "Drug Value")

# Two decimals to match the precision of every other reported statistic.
ESTIMATE_SE_FORMAT <- "%.2f (%.2f)"

# Parameters shown in the table: the two transitions into state 2 and the
# four emission means.
REPORTED_SIMULATION_PARAMETERS <- c("int_S1toS2", "int_S2toS2",
                                    "dep1_mu1", "dep1_mu2",
                                    "dep2_mu1", "dep2_mu2")

#' Map the simulation's internal parameter names to display labels.
#'
#' `dep{q}_mu{s}` is dependent variable q in state s, and `int_S{i}toS2` is
#' the logit intercept for moving from state i to state 2. Both are indexed
#' by mHMM's state numbering, so which of them describes craving depends on
#' the fit the replicates were generated from.
#'
#' Args:
#'   cravingState (int): craving state of the Drug HMM, whose MAP
#'     estimates were the data-generating values for the replicates.
#'
#' Returns:
#'   named character: internal parameter name -> display label.
BuildSimulationParamLabels <- function(cravingState) {
    stateLabels <- HmmStateLabels(cravingState,
                                  cravingLabel = "Drug Craving")
    labelsByState <- unname(
        stateLabels[paste0(STATE_CODE_PREFIX, TWO_STATE_INDICES)])
    
    transitionLabels <- paste(labelsByState, "to", labelsByState[2])
    names(transitionLabels) <- paste0("int_S", TWO_STATE_INDICES, "toS2")
    
    depIndices <- seq_along(SIMULATION_DEP_LABELS)
    emissionLabels <- paste0(rep(SIMULATION_DEP_LABELS, each = 2),
                             " (", labelsByState, ")")
    names(emissionLabels) <- paste0("dep", rep(depIndices, each = 2),
                                    "_mu", TWO_STATE_INDICES)
    
    c(transitionLabels, emissionLabels)
}


#' Reshape the Monte Carlo metrics into the display tibble.
#'
#' Raw bias is in each parameter's own units, so it is not comparable across
#' rows; standardized bias (bias divided by the empirical SE across
#' replicates) is. Relative bias is not reported because it is unstable for
#' parameters whose true value is near zero (Morris et al., 2019).
#'
#' State decoding describes the whole model rather than one parameter, so
#' every row carries the same value; tables.R merges those cells.
#'
#' Args:
#'   data (data.frame): resRaw from get_all_metrics_par().
#'   paramLabels (chr): output of BuildSimulationParamLabels().
#'   decodingSummary (tibble): output of
#'     SummarizeDecodingBalancedAccuracy().
#'
#' Returns:
#'   tibble: Parameter, `Bias (SE)`, `Standardized bias %`,
#'     `Coverage (SE) %`, `State Decoding (SE) %`.
BuildBiasCoverageTibble <- function(data, paramLabels, decodingSummary) {
    data %>%
        dplyr::filter(parameter %in% REPORTED_SIMULATION_PARAMETERS) %>%
        dplyr::mutate(
            Parameter             = dplyr::recode(parameter, !!!paramLabels),
            `Bias (SE)`           = paste0(.FormatSmallOrRound(bias), " (",
                                           .FormatSmallOrRound(bias_mcmc_se),
                                           ")"),
            `Standardized bias %` = sprintf("%.2f", 100 * bias / empirical_se),
            `Coverage (SE) %`     = sprintf(ESTIMATE_SE_FORMAT,
                                            coverage         * 100,
                                            coverage_mcmc_se * 100),
            `State Decoding (SE) %` = sprintf(ESTIMATE_SE_FORMAT,
                                              decodingSummary$estimate * 100,
                                              decodingSummary$mcse     * 100)
        ) %>%
        dplyr::select(Parameter, `Bias (SE)`, `Standardized bias %`,
                      `Coverage (SE) %`, `State Decoding (SE) %`)
}

#' Render a data frame as an APA 7-style flextable.
#'
#' Applies the standard APA table appearance: three horizontal rules
#' (above header, below header, below body), Times New Roman 12 pt,
#' no vertical borders, and an optional italicized "Note." footer.
#'
#' Args:
#'   data  (data.frame | tibble): display-ready data to tabulate.
#'   note  (chr | NULL): note text appended after "Note. "; NULL to omit.
#'
#' Returns:
#'   flextable: formatted table ready for export or embedding.
MakeAPAFlextable <- function(data, note = NULL) {
    
    thick <- officer::fp_border(color = "black", width = 1.5)
    thin  <- officer::fp_border(color = "black", width = 0.75)
    
    ft <- flextable::flextable(data) %>%
        flextable::border_remove() %>%
        flextable::hline_top(border = thick,  part = "header") %>%
        flextable::hline_bottom(border = thin, part = "header") %>%
        flextable::hline_bottom(border = thick, part = "body") %>%
        flextable::font(fontname = "Times New Roman", part = "all") %>%
        flextable::fontsize(size = 12, part = "all") %>%
        flextable::bold(bold = FALSE, part = "all") %>%
        flextable::align(align = "center", part = "all") %>%
        flextable::width(j = 1,              width = 2.5) %>%
        flextable::width(j = seq(2, ncol(data)), width = 2.0) %>%
        flextable::padding(padding.top = 3, padding.bottom = 3,
                           padding.left = 6, padding.right = 6, part = "all")
    
    if (!is.null(note)) {
        ft <- ft %>%
            flextable::add_footer_lines(
                values = flextable::as_paragraph(flextable::as_i("Note. "), note)
            ) %>%
            flextable::align(align = "left", part = "footer") %>%
            flextable::font(fontname = "Times New Roman", part = "footer") %>%
            flextable::fontsize(size = 12, part = "footer") %>%
            flextable::border(
                border.top = officer::fp_border(color = "black", width = 0),
                part       = "footer"
            )
    }
    
    ft
}