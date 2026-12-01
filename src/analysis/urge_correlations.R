################################################################################
##                                                                            ##
##                         URGE CORRELATION MATRICES                          ##
##                                                                            ##
##  Person-level Spearman and repeated-measures correlation matrices for the  ##
##  urge heat maps, each reported cell carrying an analytic interval.         ##
##  Defaults use CONFIDENCE_LEVEL and .FormatSmallOrRound() from              ##
##  table_helpers.R, and RepeatedR() from main_code_resources.R.              ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                                 CONSTANTS                                  ##
##                                                                            ##
################################################################################

# Goods correlated on the heat maps, and the group whose full correlation
# matrix seeds the upper triangle.
CORR_DOMAINS    <- c("Drug", "Sweet", "Savory")
CORR_BASE_GROUP <- OUD_GROUP

# The four cells actually reported, each with the group it is computed within.
# (Savory, Sweet) sits in the masked lower triangle and carries the CONTROL
# correlation; the other three are upper-triangle OUD cells.
CORR_CELLS <- tibble::tribble(
  ~Var1,    ~Var2,    ~group,
  "Drug",   "Sweet",  OUD_GROUP,
  "Savory", "Sweet",  CONTROL_GROUP,
  "Drug",   "Savory", OUD_GROUP,
  "Sweet",  "Savory", OUD_GROUP
)

# Significance annotations follow from each cell's p-value. Breaks ascend; the
# first one the p-value falls under supplies the label, otherwise the cell gets
# an empty string.
SIG_BREAKS <- c(0.001, 0.01, 0.05)
SIG_LABELS <- c("***", "**", "*")

# Decimals used when rendering an interval as "[low,high]" in a matrix cell,
# matching the rounding of the coefficient printed beside it on the heat maps.
CI_TEXT_DIGITS <- 2

# Mantissa decimals for a bound switched to scientific notation (e.g. "3.2e-03"),
# which happens when CI_TEXT_DIGITS would print it as zero.
CI_SCIENTIFIC_DIGITS <- 1

# Pairs lost to the Fisher-z standard error of a correlation: its variance
# scales with 1 / (n - 3), so an interval needs more pairs than this.
FISHER_Z_PAIR_OFFSET <- 3


################################################################################
##                                                                            ##
##                                 FUNCTIONS                                  ##
##                                                                            ##
################################################################################


#' Build the masked, melted Spearman correlation matrix used as a base layer
#' for the urge heat maps. The diagonal and lower triangle are set to NA before
#' melting.
#'
#' Args:
#'   data (tibble): wide-format data with one row per participant and the urge
#'     columns to correlate. Must contain `group` plus the correlate columns.
#'     Non-correlate columns are dropped before `cor()`.
#'   correlateCols (chr): names of the columns to correlate (length 3 to
#'     match downstream group annotations).
#'   groupValue (str): which group to compute the upper-triangle Spearman
#'     correlations for (typically "OUD"). The single lower-triangle cell
#'     for the other group is filled in by AnnotateCorrelationCell() afterward.
#'
#' Returns:
#'   data.frame: melted long-format correlation matrix with columns Var1,
#'     Var2, value (and NAs in the diagonal and lower triangle).
BuildSpearmanCorrelationMatrix <- function(data, correlateCols, groupValue) {
  groupData <- data %>%
    dplyr::filter(group == groupValue) %>%
    dplyr::select(dplyr::all_of(correlateCols))
  matrix <- stats::cor(groupData, method = "spearman")
  diag(matrix) <- NA
  matrix[lower.tri(matrix)] <- NA
  reshape2::melt(matrix)
}

#' Set the value of a specific cell in a melted correlation matrix by name
#' (Var1, Var2). A numeric row index would silently point at the wrong cell
#' if `melt()` row ordering or input column ordering changed.
#'
#' Args:
#'   corrMat (data.frame): melted matrix with Var1, Var2 columns.
#'   var1, var2 (str): names of the two variables identifying the cell.
#'   column (str): which column of `corrMat` to write (e.g. "value",
#'     "valSig", "sigText", "group").
#'   value: scalar to assign.
#'
#' Returns:
#'   data.frame: the input matrix with the targeted cell updated.
AnnotateCorrelationCell <- function(corrMat, var1, var2, column, value) {
  cellMask <- corrMat$Var1 == var1 & corrMat$Var2 == var2
  if (sum(cellMask) != 1) {
    stop(
      sprintf("Expected exactly 1 cell at (%s, %s); found %d.",
              var1, var2, sum(cellMask)),
      call. = FALSE
    )
  }
  corrMat[[column]][cellMask] <- value
  corrMat
}

#' Significance stars for a single p-value.
#'
#' The label follows from the p-value and the thresholds in SIG_BREAKS /
#' SIG_LABELS.
#'
#' Args:
#'   p (num): a single p-value.
#'
#' Returns:
#'   str: the matching label, "" if nothing is significant, NA if p is NA.
SignificanceStars <- function(p, breaks = SIG_BREAKS, labels = SIG_LABELS) {
  if (length(p) != 1) {
    stop("SignificanceStars expects a single p-value.", call. = FALSE)
  }
  if (is.na(p)) return(NA_character_)
  hit <- which(p < breaks)
  if (length(hit) == 0) "" else labels[hit[1]]
}

#' Fisher-z confidence interval for a Spearman correlation.
#'
#' Uses the Bonett and Wright (2000) standard error,
#' sqrt((1 + rho^2 / 2) / (n - 3)), which corrects the Pearson one for the
#' extra sampling variance of a rank correlation.
#'
#' Args:
#'   rho (num): the Spearman correlation.
#'   nPairs (int): number of complete pairs behind `rho`.
#'   ciLevel (num): two-sided confidence level, e.g. 0.95.
#'
#' Returns:
#'   num: length-2 vector of the lower and upper interval bounds.
SpearmanCi <- function(rho, nPairs, ciLevel) {
  if (nPairs <= FISHER_Z_PAIR_OFFSET) {
    stop(sprintf("A Fisher-z interval needs more than %d pairs; got %d.",
                 FISHER_Z_PAIR_OFFSET, nPairs), call. = FALSE)
  }
  standardError <- sqrt((1 + rho^2 / 2) / (nPairs - FISHER_Z_PAIR_OFFSET))
  criticalValue <- stats::qnorm((1 + ciLevel) / 2)
  tanh(atanh(rho) + c(-1, 1) * criticalValue * standardError)
}

#' Render one interval bound, falling back to scientific notation when fixed
#' notation would collapse it to zero.
#'
#' A bound printed as "0.00" is indistinguishable from a bound that is exactly
#' zero, which matters most where it matters most: an interval whose limit sits
#' just off zero. The decision is made on the formatted string rather than on
#' `round()`, so what is printed can never read as zero unless it is.
#'
#' Args:
#'   bound (num): a single interval limit.
#'   digits (int): decimals for fixed notation.
#'   mantissaDigits (int): decimals for the scientific mantissa.
#'
#' Returns:
#'   str: the formatted bound.
FormatCiBound <- function(bound, digits = CI_TEXT_DIGITS,
                          mantissaDigits = CI_SCIENTIFIC_DIGITS) {
  fixed <- formatC(bound, format = "f", digits = digits)
  if (bound != 0 && as.numeric(fixed) == 0) {
    return(formatC(bound, format = "e", digits = mantissaDigits))
  }
  fixed
}

#' Render a length-2 interval as "[low,high]" for a matrix cell.
#'
#' Args:
#'   ci (num): length-2 vector of interval bounds.
#'   digits (int): decimals to print in fixed notation.
#'
#' Returns:
#'   str: the formatted interval.
FormatCiText <- function(ci, digits = CI_TEXT_DIGITS) {
  if (length(ci) != 2) {
    stop("FormatCiText expects a length-2 interval.", call. = FALSE)
  }
  bounds <- vapply(ci, FormatCiBound, character(1), digits = digits)
  sprintf("[%s,%s]", bounds[1], bounds[2])
}

#' Spearman correlation between two columns within one group.
#'
#' Returns rho, p, df, and an interval computed on the same rows, so the
#' coefficient written into a cell, the stars that follow from its p-value, and
#' the interval reported beside it all describe the same test.
#'
#' Returns:
#'   list: r (num), p (num), df (num), ci (num, length 2).
SpearmanTest <- function(data, var1, var2, groupValue,
                         ciLevel = CONFIDENCE_LEVEL) {
  rows <- data$group == groupValue
  x <- data[[var1]][rows]
  y <- data[[var2]][rows]
  test <- stats::cor.test(x, y, method = "spearman", exact = FALSE)
  # cor.test() reports no df for Spearman; n - 2 over the complete pairs it
  # actually used is the df of the t approximation behind its p-value.
  nPairs <- sum(stats::complete.cases(x, y))
  rho <- unname(test$estimate)
  list(
    r  = rho,
    p  = test$p.value,
    df = nPairs - 2,
    ci = SpearmanCi(rho, nPairs, ciLevel)
  )
}

#' Fill every reported cell of a melted correlation matrix from a spec table.
#'
#' Walks CORR_CELLS and writes value, valSig, df, sigText, ciText, and group
#' for each cell, so adding or moving a reported correlation is a row edit.
#'
#' Args:
#'   corrMat (data.frame): melted matrix with Var1, Var2, value, valSig, df,
#'     sigText, ciText, and group columns.
#'   cells (data.frame): rows of Var1, Var2, group.
#'   estimateFn (function): called as estimateFn(var1, var2, group) and
#'     returning a list with `r`, `p`, `df`, and `ci`.
#'
#' Returns:
#'   data.frame: the matrix with all specified cells written.
AnnotateCorrelationCells <- function(corrMat, cells, estimateFn) {
  for (i in seq_len(nrow(cells))) {
    var1  <- cells$Var1[i]
    var2  <- cells$Var2[i]
    group <- cells$group[i]
    est   <- estimateFn(var1, var2, group)
    corrMat <- corrMat %>%
      AnnotateCorrelationCell(var1, var2, "value",   est$r) %>%
      AnnotateCorrelationCell(var1, var2, "valSig",  est$p) %>%
      AnnotateCorrelationCell(var1, var2, "df",      est$df) %>%
      AnnotateCorrelationCell(var1, var2, "sigText", SignificanceStars(est$p)) %>%
      AnnotateCorrelationCell(var1, var2, "ciText",  FormatCiText(est$ci)) %>%
      AnnotateCorrelationCell(var1, var2, "group",   group)
  }
  corrMat
}

#' Build the person-level and repeated-measures correlation matrices for one
#' outcome, each cell carrying an analytic confidence interval.
#'
#' Both matrices share the masked layout produced by
#' BuildSpearmanCorrelationMatrix(); the repeated-measures matrix starts from
#' the annotated person-level matrix and overwrites the reported cells.
#'
#' Args:
#'   wideData (tibble): one row per participant, with group and the CORR_DOMAINS
#'     columns, for the person-level Spearman correlations.
#'   repeatedData (tibble): repeated-observation data for RepeatedR().
#'   repeatedCols (chr): named vector mapping each domain onto its
#'     participant-centered column in `repeatedData`.
#'   ciLevel (num): confidence level for every reported interval.
#'
#' Returns:
#'   list: spearman, repeated (both melted, annotated matrices).
BuildCorrelationMatrices <- function(wideData, repeatedData, repeatedCols,
                                     cells = CORR_CELLS,
                                     domains = CORR_DOMAINS,
                                     baseGroup = CORR_BASE_GROUP,
                                     ciLevel = CONFIDENCE_LEVEL) {
  spearman <- BuildSpearmanCorrelationMatrix(wideData, domains, baseGroup)
  spearman$valSig  <- NA_real_
  spearman$df      <- NA_real_
  spearman$sigText <- NA_character_
  spearman$ciText  <- NA_character_
  spearman$group   <- ""

  spearman <- AnnotateCorrelationCells(spearman, cells, function(var1, var2, group) {
    SpearmanTest(wideData, var1, var2, group, ciLevel)
  })

  repeated <- AnnotateCorrelationCells(spearman, cells, function(var1, var2, group) {
    result <- RepeatedR(repeatedData, repeatedCols[[var1]],
                        repeatedCols[[var2]], group, ciLevel)
    list(r = result$r, p = result$p, df = result$df, ci = unname(result$CI))
  })

  list(spearman = spearman, repeated = repeated)
}

#' Long-format summary of the reported cells of one correlation matrix, for
#' printing and for the record of what each heat map shows.
#'
#' p-values below SCIENTIFIC_NOTATION_THRESHOLD switch to scientific notation
#' via the same formatter the coefficient tables use, so the two agree.
SummarizeCorrelationMatrix <- function(corrMat, outcomeLabel, methodLabel) {
  corrMat %>%
    dplyr::filter(!is.na(valSig)) %>%
    dplyr::transmute(
      outcome = outcomeLabel,
      method  = methodLabel,
      pair    = paste(Var1, Var2, sep = " - "),
      group   = group,
      r       = round(value, 3),
      ci      = ciText,
      df      = df,
      p       = .FormatSmallOrRound(valSig),
      sig     = sigText
    )
}
