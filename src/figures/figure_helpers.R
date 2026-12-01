################################################################################
##                                                                            ##
##                            FIGURE HELPERS                                  ##
##                                                                            ##
##  Plot-pattern helpers for figures.R. Each helper parameterizes one of      ##
##  the recurring figure shapes used in the manuscript: the Figure 1 context  ##
##  and drug-cue endorsement bars, HMM emission posterior densities,          ##
##  state-probability vs predictor lines, state-probability vs cue,           ##
##  state-probability vs drug use, urge-effect-on-value median splits, the    ##
##  Figure S3 posterior predictive summary, and the outward half densities    ##
##  for the Figure 2 good x group point panels.                               ##
##                                                                            ##
##  Each helper keeps its own theme details, so panels can differ in layout   ##
##  without affecting one another.                                            ##
##                                                                            ##
################################################################################


################################################################################
##                                                                            ##
##                         COLOR / STYLE CONSTANTS                            ##
##                                                                            ##
################################################################################


# Per-good colors used throughout the manuscript figures.
COLOR_DRUG   <- "#fac748"
COLOR_SWEET  <- "#8390fa"
COLOR_SAVORY <- "#1d2f6f"
GOOD_COLORS  <- c(COLOR_DRUG, COLOR_SWEET, COLOR_SAVORY)

# Endorsement-bar palette (Figure 1 panels B and C).
COLOR_ENDORSE_DARK  <- "#00422C"
COLOR_ENDORSE_LIGHT <- "#009E73"

# Item labels on the endorsement bars run over several lines; these settle
# them against their bars.
ENDORSEMENT_LABEL_VJUST      <- 0.35
ENDORSEMENT_LABEL_LINEHEIGHT <- 0.8

# "Below median / below usual" comparison color.
COLOR_BELOW_REFERENCE <- "#999999"

# State labels used in HMM emission-density plots.
STATE_LABEL_CRAVING  <- '"Craving"'
STATE_LABEL_BASELINE <- '"Baseline"'

# Significance-bracket text size used across panels.
SIG_TEXT_SIZE <- 10

# Reference probability line (50%) drawn on state-probability panels.
P_STATE_REFERENCE <- 0.5

# Decimal places used when cleaning floating-point noise from axis breaks
# before formatting (e.g. so 0.1 + 0.2 doesn't print as 0.30000000000000004).
BREAK_LABEL_ROUNDING_DIGITS <- 10

#' Format axis-break labels so whole numbers display without a decimal
#' point while fractional values keep their actual decimal places.
#'
#' Args:
#'   breaks (numeric): axis break positions, as passed by ggplot2's
#'     `labels` argument.
#'
#' Returns:
#'   chr vector of formatted labels, same length as `breaks`.
FormatMixedDecimalBreaks <- function(breaks) {
  as.character(round(breaks, BREAK_LABEL_ROUNDING_DIGITS))
}


################################################################################
##                                                                            ##
##                              PATH HELPERS                                  ##
##                                                                            ##
################################################################################


#' Build a figure path under results/figures.
#'
#' Args:
#'   figureDir (str): subdirectory like "figure_5", "figure_s5".
#'   stem (str): file-name stem like "figure_s5a1_urge_post_dens".
#'   ext (str): file extension without the leading dot.
#'
#' Returns:
#'   list with $dir and $filename, suitable for ggsave(path=, filename=).
BuildFigurePath <- function(figureDir, stem,
                            ext = "eps") {
  list(
    dir      = file.path(RESULTS_FIGURES_DIR, figureDir),
    filename = paste0(stem, ".", ext)
  )
}


#' Save a plot in both PNG and EPS using the standard versioned-filename
#' pattern. Falls back to cairo_ps for EPS to avoid alpha-blend issues.
#'
#' Args:
#'   plotObject (ggplot): the plot to save.
#'   figureDir (str): subdirectory under results/figures.
#'   stem (str): file-name stem.
#'   width, height (numeric): inches.
#'   formats (chr): subset of c("png", "eps").
SaveFigure <- function(plotObject, figureDir, stem,
                       width, height,
                       formats = c("png", "eps")) {
  for (ext in formats) {
    target <- BuildFigurePath(figureDir, stem, ext = ext)
    if (!dir.exists(target$dir)) {
      dir.create(target$dir, recursive = TRUE)
    }
    fullPath <- file.path(target$dir, target$filename)

    if (ext == "eps") {
      # cairo_ps writes to the file path verbatim. Using ggsave's
      # device = cairo_ps form caused ggsave to append a duplicate
      # ".eps" to filenames already ending in ".eps".
      grDevices::cairo_ps(filename = fullPath, width = width,
                          height = height)
      print(plotObject)
      grDevices::dev.off()
    } else {
      ggplot2::ggsave(plot = plotObject,
                      filename = fullPath,
                      width = width, height = height,
                      units = "in", dpi = 300)
    }
  }
  invisible(plotObject)
}


################################################################################
##                                                                            ##
##               FIGURE 1: CONTEXT AND DRUG-CUE ENDORSEMENT                   ##
##                                                                            ##
##  Every submitted prompt is in the denominator, so an item left blank on    ##
##  a submitted prompt counts as not endorsed.                                ##
##                                                                            ##
################################################################################


#' Add one 0/1 column per answer of the check-all-that-apply context item.
#'
#' `context` holds the ticked answers joined by commas, and several answers
#' contain commas themselves, so each answer is matched whole rather than
#' the string being split.
#'
#' Args:
#'   promptData (tibble): prompts with a `context` column.
#'   contextAnswers (named chr): full answer texts, named by the column to
#'     add for each.
#'
#' Returns:
#'   tibble: `promptData` plus one column per answer, NA where `context` is.
FlagContextAnswers <- function(promptData, contextAnswers) {
  for (label in names(contextAnswers)) {
    isTicked <- grepl(contextAnswers[[label]], promptData$context,
                      fixed = TRUE)
    promptData[[label]] <- dplyr::if_else(is.na(promptData$context),
                                          NA_real_, as.numeric(isTicked))
  }
  promptData
}

#' Percent of prompts endorsing each item: each participant's share of
#' their prompts, averaged across participants.
#' Internal.
.PromptEndorsementPercent <- function(promptData, itemColumns) {
  promptData %>%
    dplyr::summarize(.by = participant,
                     dplyr::across(dplyr::all_of(itemColumns),
                                   ~ sum(.x, na.rm = TRUE) / dplyr::n())) %>%
    tidyr::pivot_longer(dplyr::all_of(itemColumns),
                        names_to = "item", values_to = "share") %>%
    dplyr::summarize(.by = item, prompt = 100 * mean(share))
}

#' Percent of participants endorsing each item on at least one prompt.
#' Internal.
.ParticipantEndorsementPercent <- function(promptData, itemColumns) {
  promptData %>%
    dplyr::summarize(.by = participant,
                     dplyr::across(dplyr::all_of(itemColumns),
                                   ~ sum(.x, na.rm = TRUE) > 0)) %>%
    tidyr::pivot_longer(dplyr::all_of(itemColumns),
                        names_to = "item", values_to = "isEndorsed") %>%
    dplyr::summarize(.by = item, participant = 100 * mean(isEndorsed))
}

#' Prompt- and participant-level endorsement of each item, in plotting form.
#'
#' Args:
#'   promptData (tibble): submitted prompts, one row each, with `participant`
#'     and a 0/1 column per item. Its participants are the denominator of
#'     the participant-level percentages.
#'   itemColumns (chr): the item columns; their names become the bar labels.
#'
#' Returns:
#'   tibble: item (factor ordered by ascending participant-level, then
#'     prompt-level endorsement), level ("prompt" or "participant"), and
#'     percent.
BuildEndorsementData <- function(promptData, itemColumns) {
  endorsement <- dplyr::inner_join(
    .PromptEndorsementPercent(promptData, itemColumns),
    .ParticipantEndorsementPercent(promptData, itemColumns),
    by = "item", relationship = "one-to-one"
  )
  # coord_flip() draws the first level at the bottom, so ascending order
  # puts the most widely endorsed item on top.
  itemOrder <- endorsement %>%
    dplyr::arrange(participant, prompt) %>%
    dplyr::pull(item)

  endorsement %>%
    dplyr::mutate(item = factor(item, levels = itemOrder)) %>%
    tidyr::pivot_longer(c(prompt, participant),
                        names_to = "level", values_to = "percent") %>%
    dplyr::mutate(level = factor(level, levels = c("prompt", "participant")))
}

#' Bar chart of prompt- vs participant-level endorsement (Figure 1B and 1C).
#'
#' Args:
#'   endorsementData (tibble): output of BuildEndorsementData().
#'   xLab (str): axis title for the items, e.g. "Context".
#'   legendName (str): legend title.
#'
#' Returns:
#'   ggplot.
BuildEndorsementBarPlot <- function(endorsementData, xLab, legendName) {
  ggplot2::ggplot(endorsementData,
                  ggplot2::aes(x = item, y = percent, fill = level)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.93)) +
    ggplot2::scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
    ggplot2::xlab(xLab) +
    ggplot2::ylab("Frequency (%)") +
    ggplot2::scale_fill_manual(values = c(COLOR_ENDORSE_DARK,
                                          COLOR_ENDORSE_LIGHT),
                               name = legendName,
                               breaks = c("participant", "prompt")) +
    ggplot2::coord_flip() +
    ggplot2::theme_classic() +
    CustomTheme() +
    ggplot2::theme(
      legend.position        = "inside",
      legend.position.inside = c(0.75, 0.20),
      legend.text  = ggplot2::element_text(size = 20, face = "plain", vjust = 1,
                       margin = ggplot2::margin(t = 5, b = 5, r = 0, l = 5,
                                                unit = "pt")),
      plot.margin  = ggplot2::margin(t = 10, b = 10, r = 10),
      panel.border = ggplot2::element_blank(),
      axis.line.x  = ggplot2::element_line(linewidth = 0.5, linetype = "solid",
                                           color = "black"),
      axis.line.y  = ggplot2::element_line(linewidth = 0.5, linetype = "solid",
                                           color = "black"),
      axis.title.x = ggplot2::element_text(face = "plain", size = 24,
                       margin = ggplot2::margin(b = 0, t = 15)),
      axis.title.x.top = ggplot2::element_text(face = "plain", size = 24,
                           margin = ggplot2::margin(b = 15, t = 0)),
      axis.text.x  = ggplot2::element_text(size = 20, color = "black",
                                           hjust = 1,
                       margin = ggplot2::margin(t = 3)),
      axis.title.y = ggplot2::element_text(face = "plain", angle = 90,
                                           size = 24,
                       margin = ggplot2::margin(l = 15, r = 15)),
      axis.text.y  = ggplot2::element_text(size = 20, color = "black",
                                           vjust = ENDORSEMENT_LABEL_VJUST,
                                           lineheight =
                                             ENDORSEMENT_LABEL_LINEHEIGHT,
                       margin = ggplot2::margin(r = 3))
    )
}


################################################################################
##                                                                            ##
##                  FIGURE S3: POSTERIOR PREDICTIVE CHECK                     ##
##                                                                            ##
################################################################################


#' Group means of each posterior predictive dataset: the per-participant mean of
#' each observed variable, averaged across participants.
#'
#' Args:
#'   ppcOutputs (list): simulated datasets, each with an `obs` matrix holding
#'     `subj`, `observation 1` (drug urge), and `observation 2` (drug value).
#'
#' Returns:
#'   data.frame: one row per dataset, with drugUrge, drugValue, and sample.
SummarizePpcSampleMeans <- function(ppcOutputs) {
  do.call(rbind, lapply(seq_along(ppcOutputs), function(repIdx) {
    as.data.frame(ppcOutputs[[repIdx]]$obs) %>%
      dplyr::summarize(.by = "subj",
                       drugUrge  = mean(`observation 1`, na.rm = TRUE),
                       drugValue = mean(`observation 2`, na.rm = TRUE)) %>%
      dplyr::summarize(drugUrge  = mean(drugUrge,  na.rm = TRUE),
                       drugValue = mean(drugValue, na.rm = TRUE)) %>%
      dplyr::mutate(sample = repIdx)
  }))
}


################################################################################
##                                                                            ##
##          FIGURE 2: OUTWARD HALF-DENSITIES FOR DODGED POINT PANELS          ##
##                                                                            ##
##  Companion layer for the good x group point panels (urge means, urge SDs). ##
##  Points are dodged by group, so each category holds two point clouds;      ##
##  these helpers place a half density just outside each cloud, the first     ##
##  group opening to the left and the second to the right.                    ##
##                                                                            ##
################################################################################


# Point clouds are dodged by GROUP_DODGE_WIDTH and jittered inside the dodge,
# reaching at most GROUP_DODGE_WIDTH * 0.4 from the category center. The density
# baselines sit just beyond that, and the widest density stays inside the
# half-category so neighboring categories never touch.
GROUP_DODGE_WIDTH   <- 0.5
DENSITY_BASE_OFFSET <- 0.25
DENSITY_MAX_WIDTH   <- 0.20

DENSITY_DIRECTION_LEFT  <- -1
DENSITY_DIRECTION_RIGHT <- 1

# The dodge geometry above assumes exactly two groups per category.
DODGED_GROUP_COUNT <- 2

# stats::density() needs at least two values to pick a bandwidth.
MIN_OBS_FOR_DENSITY <- 2

# Appearance of the density polygons.
DENSITY_FILL_ALPHA    <- 0.25
DENSITY_OUTLINE_WIDTH <- 0.75


#' Build outward-facing half densities for a dodged good x group point panel.
#'
#' The first level of `group` is dodged to the left of the category center, so
#' its density opens further left; the second level opens right. Each density is
#' scaled to the same maximum width, so the polygons compare shapes rather than
#' sample sizes, and each spans only the range observed in its own cell.
#'
#' Args:
#'   plotData (tibble): one row per observation, with factor columns `good`
#'     and `group` and a numeric column named by `valueCol`.
#'   valueCol (str): name of the column to estimate densities for.
#'
#' Returns:
#'   data.frame with columns densityX, densityY, good, group: one closed
#'   polygon per good x group cell, ready for ggplot2::geom_polygon().
BuildOutwardHalfDensities <- function(plotData, valueCol) {
  stopifnot(
    valueCol %in% names(plotData),
    is.factor(plotData$good),
    is.factor(plotData$group),
    nlevels(plotData$group) == DODGED_GROUP_COUNT
  )

  groupLevels <- levels(plotData$group)
  cells <- dplyr::distinct(dplyr::select(plotData, good, group))

  do.call(rbind, lapply(seq_len(nrow(cells)), function(cellIndex) {
    cellGood  <- cells$good[cellIndex]
    cellGroup <- cells$group[cellIndex]
    direction <- .DensityDirection(cellGroup, groupLevels)

    polygon <- .HalfDensityPolygon(
      values    = plotData[[valueCol]][plotData$good == cellGood &
                                       plotData$group == cellGroup],
      baseX     = as.numeric(cellGood) + direction * DENSITY_BASE_OFFSET,
      direction = direction
    )
    polygon$good  <- cellGood
    polygon$group <- cellGroup
    polygon
  }))
}


#' The geom_polygon layer drawing the output of BuildOutwardHalfDensities().
#'
#' Args:
#'   densityData (data.frame): output of BuildOutwardHalfDensities().
#'
#' Returns:
#'   ggplot2 layer. The panel must declare ggplot2::scale_x_discrete()
#'   explicitly, because this layer maps numeric x positions and ggplot2 infers
#'   the scale type from the first layer it encounters. The panel also needs a
#'   fill scale on `good`; add ggplot2::guides(fill = "none") to keep the
#'   existing color/shape legend.
OutwardHalfDensityLayer <- function(densityData) {
  ggplot2::geom_polygon(
    data = densityData, inherit.aes = FALSE,
    ggplot2::aes(x = densityX, y = densityY, fill = good, color = good,
                 group = interaction(good, group)),
    alpha = DENSITY_FILL_ALPHA, linewidth = DENSITY_OUTLINE_WIDTH
  )
}


# Internal: which way a group's density opens, given the panel's group levels.
.DensityDirection <- function(groupValue, groupLevels) {
  if (identical(as.character(groupValue), groupLevels[1])) {
    return(DENSITY_DIRECTION_LEFT)
  }
  DENSITY_DIRECTION_RIGHT
}


# Internal: one closed half-density polygon anchored on the vertical line at
# `baseX`, opening in `direction` and spanning the range of `values`.
.HalfDensityPolygon <- function(values, baseX, direction) {
  observed <- values[!is.na(values)]
  if (length(observed) < MIN_OBS_FOR_DENSITY) {
    stop("Half density needs at least ", MIN_OBS_FOR_DENSITY,
         " non-missing values; got ", length(observed), ".", call. = FALSE)
  }

  observedRange <- range(observed)
  estimate <- stats::density(observed, from = observedRange[1],
                             to = observedRange[2])
  halfWidth <- DENSITY_MAX_WIDTH * estimate$y / max(estimate$y)

  data.frame(
    densityX = c(baseX, baseX + direction * halfWidth, baseX),
    densityY = c(observedRange[1], estimate$x, observedRange[2])
  )
}


################################################################################
##                                                                            ##
##                  HMM EMISSION POSTERIOR DENSITIES                          ##
##                                                                            ##
################################################################################


#' Build the long-format tibble that pools emiss_mu_bar samples across
#' chains. Internal to the HMM emission helpers but exported because the
#' shape is reused.
#'
#' Args:
#'   modelChains (list of mHMM): list of fitted chains.
#'
#' Returns:
#'   tibble with columns iter, chain, dep, mu, value.
GatherEmissionPosteriorDraws <- function(modelChains) {
  do.call(rbind, lapply(seq_along(modelChains), function(chainIdx) {
    do.call(rbind, lapply(seq_along(modelChains[[chainIdx]]$emiss_mu_bar),
                          function(qIdx) {
      modelChains[[chainIdx]]$emiss_mu_bar[[qIdx]] %>%
        as.data.frame() %>%
        dplyr::mutate(iter  = dplyr::row_number(),
                      dep   = names(modelChains[[chainIdx]]$emiss_mu_bar)[qIdx],
                      chain = paste0("chain_", chainIdx)) %>%
        tidyr::gather(mu, value, -iter, -chain, -dep)
    }))
  }))
}


#' Build a posterior-density plot for one dependent variable of an HMM.
#'
#' Args:
#'   modelChains (list of mHMM): fitted HMM chains.
#'   depFilter (str): which `dep` value to plot (e.g. "centValue",
#'     "momentUrge").
#'   cravingState (int): which state of the fitted model is the craving
#'     state, saved alongside the model by the analysis scripts. mHMM's
#'     state numbering is arbitrary, so which density gets the craving
#'     color cannot be assumed.
#'   fillColor (str): color for the "Craving" state.
#'   yLimits (numeric vec of length 2): y-axis limits.
#'   yBreaks (numeric): y-axis break positions.
#'   xLimits (numeric vec of length 2): x-axis limits.
#'   xBreaks (numeric): x-axis break positions.
#'   hideColorLegend (logical): if TRUE, hide both color and fill legends.
#'
#' Returns:
#'   ggplot.
BuildHmmEmissionDensityPlot <- function(modelChains, depFilter,
                                        cravingState, fillColor,
                                        yLimits, yBreaks,
                                        xLimits, xBreaks,
                                        hideColorLegend = FALSE) {
  cravingMu <- paste0("mu_", cravingState)
  draws <- GatherEmissionPosteriorDraws(modelChains) %>%
    dplyr::filter(dep == depFilter) %>%
    dplyr::mutate(state = dplyr::if_else(mu == cravingMu,
                                         STATE_LABEL_CRAVING,
                                         STATE_LABEL_BASELINE))

  guideSpec <- if (hideColorLegend) {
    ggplot2::guides(color = "none", fill = "none")
  } else {
    ggplot2::guides(fill = "none")
  }

  ggplot2::ggplot(draws, ggplot2::aes(x = value, fill = state)) +
    ggplot2::geom_density(alpha = 0.8) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::scale_fill_manual(values = c("gray", fillColor)) +
    ggplot2::scale_y_continuous(limits = yLimits, breaks = yBreaks,
                                labels = FormatMixedDecimalBreaks,
                                expand = c(0, 0)) +
    ggplot2::scale_x_continuous(limits = xLimits, breaks = xBreaks,
                                labels = FormatMixedDecimalBreaks) +
    ggplot2::ylab("Posterior Density") +
    ggplot2::xlab(NULL) +
    ggplot2::theme_classic() +
    CustomTheme() +
    guideSpec +
    .EmissionDensityTheme()
}


# Internal: the theme settings shared by all 10 HMM emission density panels.
.EmissionDensityTheme <- function() {
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(face = "plain", size = 48,
                     margin = ggplot2::margin(b = 0, t = 15)),
    axis.text.x  = ggplot2::element_text(size = 40, color = "black",
                                         hjust = 0.40,
                     margin = ggplot2::margin(t = 3)),
    axis.title.y = ggplot2::element_text(face = "plain", angle = 90,
                                         size = 48,
                     margin = ggplot2::margin(l = 15, r = 15)),
    axis.text.y  = ggplot2::element_text(size = 40, color = "black",
                                         vjust = 0.45,
                     margin = ggplot2::margin(r = 3)),
    legend.text  = ggplot2::element_text(size = 40, face = "plain",
                     margin = ggplot2::margin(t = 2, b = 2, r = 0, l = 0,
                                              unit = "pt")),
    legend.key.width       = ggplot2::unit(3, "cm"),
    legend.position        = "inside",
    legend.position.inside = c(0.2, 0.90),
    legend.title           = ggplot2::element_blank(),
    plot.margin            = ggplot2::margin(20, 20, 1, 1),
    panel.border           = ggplot2::element_blank(),
    axis.line              = ggplot2::element_line(color = "black",
                                                   linewidth = 0.5)
  )
}


################################################################################
##                                                                            ##
##              HMM STATE-PROBABILITY VS URGE / VALUE                         ##
##                                                                            ##
################################################################################


#' Build the long-format tibble of emmip predictions for the three urge or
#' value predictors, stacked into a single data frame ready to plot. The
#' helper assumes the model includes three predictors covering Drug, Sweet,
#' and Savory; CONTROL models that omit the heroin term should use the
#' two-predictor wrapper instead (or pass `predictorSpecs` with two rows).
#'
#' Args:
#'   model (lmerMod): fitted regression.
#'   predictorSpecs (data.frame): one row per predictor with columns
#'     `column` (column name in the model frame) and `label` (good label,
#'     e.g. "Drug").
#'   xSeq (numeric): sequence at which to evaluate emmip; defaults to
#'     `seq(-100, 100, 1)`.
#'   levelCol (str): name of the factor column added to the output, e.g.
#'     "urgeType" or "valueType".
#'   levelFactorLevels (chr): factor ordering, e.g.
#'     c("Drug", "Sweet", "Savory").
#'
#' Returns:
#'   tibble: stacked emmip $data with `xvar`, `yvar`, `SE`, levelCol.
BuildHmmStatePredictorPlotData <- function(model, predictorSpecs,
                                           xSeq = seq(-100, 100, 1),
                                           levelCol,
                                           levelFactorLevels) {
  perPredictor <- lapply(seq_len(nrow(predictorSpecs)), function(i) {
    colName <- predictorSpecs$column[i]
    atList <- list(xSeq); names(atList) <- colName
    formula <- stats::reformulate(colName)
    emmData <- emmeans::emmip(model, formula, at = atList)$data
    emmData[[levelCol]] <- predictorSpecs$label[i]
    emmData[[colName]]  <- NULL
    emmData
  })
  out <- do.call(rbind, perPredictor)
  out[[levelCol]] <- factor(out[[levelCol]], levels = levelFactorLevels)
  out
}


#' Build a state-probability vs predictor line plot (Figure 5B/C, S5B/C
#' and so on).
#'
#' Args:
#'   plotData (tibble): output of BuildHmmStatePredictorPlotData() with
#'     `xvar`, `yvar`, `SE`, and a level column equal to `levelCol`.
#'   levelCol (str): name of the factor column controlling color.
#'   ylabText (str or expr): y-axis label.
#'   xlabExpr (expr): x-axis label, typically a bquote().
#'   xCoordLim (numeric vec of length 2): coord_cartesian xlim.
#'   annotation (list or NULL): list with x, y, label; NULL for no
#'     annotation.
#'   colorPalette (chr): three-color palette in level order.
#'   levelFactorLevels (chr): used for matching palette to factor levels.
#'
#' Returns:
#'   ggplot.
BuildHmmStateProbVsPredictorPlot <- function(plotData, levelCol,
                                             ylabText, xlabExpr,
                                             xCoordLim,
                                             annotations = NULL,
                                             colorPalette = GOOD_COLORS,
                                             levelFactorLevels = c("Drug", "Sweet", "Savory")) {
  basePlot <- ggplot2::ggplot(plotData,
                              ggplot2::aes(x = xvar, y = yvar,
                                           color = .data[[levelCol]],
                                           fill  = .data[[levelCol]])) +
    ggplot2::geom_hline(yintercept = P_STATE_REFERENCE, linetype = "dashed",
                        color = "gray", linewidth = 1) +
    ggplot2::geom_line(linewidth = 2) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = yvar - SE, max = yvar + SE,
                                      color = NULL), alpha = 0.1) +
    ggplot2::scale_y_continuous(limits = c(-1, 2), breaks = seq(0, 1, 0.5),
                                labels = c("0", "0.5", "1"),
                                expand = c(0, 0)) +
    ggplot2::scale_x_continuous(limits = c(-100, 100), expand = c(0, 0)) +
    ggplot2::coord_cartesian(ylim = c(0, 1), xlim = xCoordLim) +
    ggplot2::scale_color_manual(values = colorPalette, name = "Good",
                                breaks = levelFactorLevels) +
    ggplot2::scale_fill_manual(values = colorPalette, name = "Good",
                               breaks = levelFactorLevels) +
    ggplot2::ylab(ylabText) +
    ggplot2::xlab(xlabExpr) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1),
                    fill  = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::theme_classic() +
    CustomTheme() +
    .StateProbPredictorTheme()

  for (annotation in annotations) {
    basePlot <- basePlot +
      ggplot2::annotate("text", x = annotation$x, y = annotation$y,
                        label = annotation$label, size = SIG_TEXT_SIZE)
  }

  basePlot
}

.StateProbPredictorTheme <- function() {
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(face = "plain", size = 36,
                     margin = ggplot2::margin(b = 0, t = 15)),
    axis.text.x  = ggplot2::element_text(size = 32, color = "black",
                                         hjust = 0.5,
                     margin = ggplot2::margin(t = 3)),
    axis.title.y = ggplot2::element_text(face = "plain", angle = 90,
                                         size = 36,
                     margin = ggplot2::margin(l = 15, r = 15)),
    axis.text.y  = ggplot2::element_text(size = 32, color = "black",
                                         vjust = 0.5,
                     margin = ggplot2::margin(r = 3)),
    axis.ticks   = ggplot2::element_line(linewidth = 0.75),
    legend.text  = ggplot2::element_text(size = 36, face = "plain",
                     margin = ggplot2::margin(t = 2, b = 5, r = 10, l = 5,
                                              unit = "pt")),
    legend.position        = "inside",
    legend.position.inside = c(0.5, 0.90),
    legend.title           = ggplot2::element_blank(),
    legend.margin          = ggplot2::margin(0, 0, 0, 100),
    plot.margin            = ggplot2::margin(40, 20, 1, 1),
    panel.border           = ggplot2::element_rect(fill = NA, color = "black",
                                                   linewidth = 1.5)
  )
}


################################################################################
##                                                                            ##
##                  HMM STATE-PROBABILITY VS CUE EXPOSURE                     ##
##                                                                            ##
################################################################################


#' Build the rbind'ed moment + person cue-exposure data used by both
#' panels of the cue-exposure figures.
#'
#' Args:
#'   cueModel (lmerMod): the cue-exposure model.
#'   momentSeq (numeric): sequence for moment-level emmip evaluation.
#'   personSeq (numeric): sequence for person-level emmip evaluation.
#'
#' Returns:
#'   tibble: rbind of moment and person emmip $data with a `Level` column.
BuildHmmCuePlotData <- function(cueModel,
                                momentSeq = seq(-3, 3, 0.1),
                                personSeq = seq(0, 5, 0.1)) {
  momentData <- emmeans::emmip(cueModel, ~ centPromptCueExposure,
                               at = list(centPromptCueExposure = momentSeq))$data %>%
    dplyr::mutate(Level = "Moment") %>%
    dplyr::select(-centPromptCueExposure)
  personData <- emmeans::emmip(cueModel, ~ meanPromptCueExposure,
                               at = list(meanPromptCueExposure = personSeq))$data %>%
    dplyr::mutate(Level = "Person") %>%
    dplyr::select(-meanPromptCueExposure)
  rbind(momentData, personData)
}


#' Build the moment-level cue-exposure plot.
#'
#' Args:
#'   cueData (tibble): output of BuildHmmCuePlotData().
#'   lineColor (str): plot color matching the good (drug, sweet, savory).
#'   ylabText (str): y-axis label.
#'   annotation (list or NULL): list with x, y, label.
#'
#' Returns:
#'   ggplot.
BuildHmmMomentCuePlot <- function(cueData, lineColor, ylabText,
                                  annotation = NULL) {
  basePlot <- cueData %>%
    dplyr::filter(Level == "Moment") %>%
    ggplot2::ggplot(ggplot2::aes(x = xvar, y = yvar)) +
    ggplot2::geom_hline(yintercept = P_STATE_REFERENCE, linetype = "dotted",
                        color = "gray", linewidth = 1) +
    ggplot2::geom_line(linewidth = 1.5, color = lineColor) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = yvar - SE, max = yvar + SE,
                                      color = NULL),
                         alpha = 0.1, color = lineColor, fill = lineColor) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5),
                                labels = c("0", "0.5", "1"),
                                expand = c(0, 0)) +
    ggplot2::scale_x_continuous(limits = c(-3, 3), breaks = seq(-3, 3, 1),
                                expand = c(0, 0)) +
    ggplot2::ylab(ylabText) +
    ggplot2::xlab(bquote("Drug Cues"[Moment])) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1),
                    fill  = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::theme_classic() +
    CustomTheme() +
    .CuePlotMomentTheme()

  if (!is.null(annotation)) {
    basePlot <- basePlot +
      ggplot2::annotate("text", x = annotation$x, y = annotation$y,
                        label = annotation$label, size = SIG_TEXT_SIZE)
  }
  basePlot
}


#' Build the person-level cue-exposure plot. Sizes are 3x larger because the
#' panel is rendered at 1.5x dimensions.
#'
#' Args, returns: as BuildHmmMomentCuePlot but for the person-level panel.
BuildHmmPersonCuePlot <- function(cueData, lineColor, ylabText,
                                  annotation = NULL,
                                  ylabHjust = 0.5) {
  basePlot <- cueData %>%
    dplyr::filter(Level == "Person") %>%
    ggplot2::ggplot(ggplot2::aes(x = xvar, y = yvar)) +
    ggplot2::geom_hline(yintercept = P_STATE_REFERENCE, linetype = "dotted",
                        color = "gray", linewidth = 3) +
    ggplot2::geom_line(linewidth = 4.5, color = lineColor) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = yvar - SE, max = yvar + SE,
                                      color = NULL),
                         alpha = 0.1, color = lineColor, fill = lineColor,
                         linewidth = 2) +
    ggplot2::scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5),
                                labels = c("0", "0.5", "1"),
                                expand = c(0, 0)) +
    ggplot2::scale_x_continuous(limits = c(0, 5), breaks = seq(0, 5, 1),
                                expand = c(0, 0)) +
    ggplot2::ylab(ylabText) +
    ggplot2::xlab(bquote("Drug Cues"[Person])) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1),
                    fill  = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::theme_classic() +
    CustomTheme() +
    .CuePlotPersonTheme(ylabHjust = ylabHjust)

  if (!is.null(annotation)) {
    basePlot <- basePlot +
      ggplot2::annotate("text", x = annotation$x, y = annotation$y,
                        label = annotation$label, size = 3 * SIG_TEXT_SIZE)
  }
  basePlot
}


.CuePlotMomentTheme <- function() {
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(face = "plain", size = 32,
                     margin = ggplot2::margin(b = 0, t = 15)),
    axis.text.x  = ggplot2::element_text(size = 28, color = "black",
                                         hjust = 0.40,
                     margin = ggplot2::margin(t = 3)),
    axis.title.y = ggplot2::element_text(face = "plain", angle = 90,
                                         size = 32,
                     margin = ggplot2::margin(l = 15, r = 15)),
    axis.text.y  = ggplot2::element_text(size = 28, color = "black",
                                         vjust = 0.45,
                     margin = ggplot2::margin(r = 3)),
    legend.text  = ggplot2::element_text(size = 32, face = "plain",
                     margin = ggplot2::margin(t = 2, b = 2, r = 0, l = 0,
                                              unit = "pt")),
    legend.key.width       = ggplot2::unit(3, "cm"),
    legend.position        = "inside",
    legend.position.inside = c(0.2, 0.90),
    legend.title           = ggplot2::element_blank(),
    plot.margin            = ggplot2::margin(10, 20, 1, 1)
  )
}


.CuePlotPersonTheme <- function(ylabHjust = 0.5) {
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(face = "plain", size = 96,
                     margin = ggplot2::margin(b = 0, t = 15)),
    axis.text.x  = ggplot2::element_text(size = 84, color = "black",
                                         hjust = 0.40,
                     margin = ggplot2::margin(t = 3)),
    axis.title.y = ggplot2::element_text(face = "plain", angle = 90,
                                         size = 96, hjust = ylabHjust,
                     margin = ggplot2::margin(l = 15, r = 15)),
    axis.text.y  = ggplot2::element_text(size = 84, color = "black",
                                         vjust = 0.45,
                     margin = ggplot2::margin(r = 3)),
    legend.text  = ggplot2::element_text(size = 96, face = "plain",
                     margin = ggplot2::margin(t = 2, b = 2, r = 0, l = 0,
                                              unit = "pt")),
    legend.key.width       = ggplot2::unit(3, "cm"),
    legend.position        = "inside",
    legend.position.inside = c(0.2, 0.90),
    legend.title           = ggplot2::element_blank(),
    plot.margin            = ggplot2::margin(40, 30, 10, 10)
  )
}


################################################################################
##                                                                            ##
##                  HMM STATE-PROBABILITY VS DRUG USE                         ##
##                                                                            ##
################################################################################


#' Build the drug-use vs state-probability plot.
#'
#' Args:
#'   drugUseModel (glmerMod): fitted drug-use model.
#'   lineColor (str): plot color.
#'   xlabText (str): x-axis label naming the craving state.
#'   yLimits (numeric vec of length 2): y-axis limits for log-odds.
#'   annotation (list or NULL): list with x, y, label.
#'
#' Returns:
#'   ggplot.
BuildHmmDrugUsePlot <- function(drugUseModel, lineColor, xlabText,
                                yLimits, annotation = NULL) {
  plotData <- emmeans::emmip(drugUseModel, ~ pCraving,
                             at = list(pCraving = seq(0, 1, 0.01)))$data

  basePlot <- plotData %>%
    ggplot2::ggplot(ggplot2::aes(x = xvar, y = yvar)) +
    ggplot2::geom_line(linewidth = 2, color = lineColor) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = yvar - SE, max = yvar + SE,
                                      color = NULL),
                         alpha = 0.1, color = lineColor, fill = lineColor) +
    ggplot2::scale_y_continuous(limits = yLimits, expand = c(0, 0)) +
    ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(0, 1),
                                breaks = seq(0, 1, 0.25),
                                labels = c("0", "0.25", "0.5", "0.75", "1")) +
    ggplot2::ylab("Drug Use (Log Odds)") +
    ggplot2::xlab(xlabText) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1),
                    fill  = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::theme_classic() +
    CustomTheme() +
    .DrugUsePlotTheme()

  if (!is.null(annotation)) {
    basePlot <- basePlot +
      ggplot2::annotate("text", x = annotation$x, y = annotation$y,
                        label = annotation$label, size = SIG_TEXT_SIZE)
  }
  basePlot
}


.DrugUsePlotTheme <- function() {
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(face = "plain", size = 32,
                     margin = ggplot2::margin(b = 0, t = 15)),
    axis.text.x  = ggplot2::element_text(size = 28, color = "black",
                                         hjust = 0.40,
                     margin = ggplot2::margin(t = 3)),
    axis.title.y = ggplot2::element_text(face = "plain", angle = 90,
                                         size = 32,
                     margin = ggplot2::margin(l = 15, r = 15)),
    axis.text.y  = ggplot2::element_text(size = 28, color = "black",
                                         vjust = 0.45,
                     margin = ggplot2::margin(r = 3)),
    legend.text  = ggplot2::element_text(size = 32, face = "plain",
                     margin = ggplot2::margin(t = 2, b = 2, r = 0, l = 0,
                                              unit = "pt")),
    legend.position        = "inside",
    legend.position.inside = c(0.5, 0.90),
    legend.title           = ggplot2::element_blank(),
    plot.margin            = ggplot2::margin(15, 20, 1, 1)
  )
}


################################################################################
##                                                                            ##
##              URGE EFFECT ON VALUE (MEDIAN / CENTERED SPLIT)                ##
##                                                                            ##
##  S3 / S4 panels A-F. Each panel splits participants on either median       ##
##  person-level urge or centered moment-level urge, and plots the WTP        ##
##  bid against quantity.                                                     ##
##                                                                            ##
################################################################################


#' Build a single urge-effect-on-value panel.
#'
#' Args:
#'   wtpData (tibble): full wtpDat.
#'   goodFilter (str): "heroin", "snickers", or "doritos".
#'   groupFilter (str): "OUD" or "CONTROL".
#'   urgeCol (str): name of the urge column in wtpDat.
#'   splitType (str): "median" splits at the person-level median of the
#'     urge column; "centered" splits at zero (sign of the centered col).
#'   highLabel (str): legend label for the high half (e.g. ">median",
#'     ">usual").
#'   lowLabel (str): legend label for the low half.
#'   highColor (str): plot color for the high half.
#'   plotTitle (str): ggtitle.
#'   yMax (numeric): upper limit of the y axis.
#'   yBreaks (numeric): y-axis break positions.
#'   xBreaks (numeric): x-axis break positions (quant levels).
#'   xLabels (chr): x-axis tick labels matching xBreaks.
#'   medianReference (data.frame, optional): for splitType="median",
#'     a per-group data.frame from which to compute the median; if NULL,
#'     the median is computed within wtpData filtered by group.
#'
#' Returns:
#'   ggplot.
BuildUrgeValueSplitPlot <- function(wtpData, goodFilter, groupFilter,
                                    urgeCol, splitType,
                                    highLabel, lowLabel, highColor,
                                    plotTitle, yMax, yBreaks,
                                    xBreaks, xLabels,
                                    medianReference = NULL) {
  urgeSym <- rlang::sym(urgeCol)

  if (splitType == "median") {
    medianValue <- if (is.null(medianReference)) {
      personLevel <- wtpData %>%
        dplyr::filter(group == groupFilter) %>%
        dplyr::select(participant, !!urgeSym) %>%
        dplyr::distinct()
      median(personLevel[[urgeCol]], na.rm = TRUE)
    } else {
      median(medianReference[[urgeCol]], na.rm = TRUE)
    }
    classifyExpr <- rlang::expr(
      dplyr::case_when(!!urgeSym >  !!medianValue ~ !!highLabel,
                       !!urgeSym <  !!medianValue ~ !!lowLabel,
                       TRUE ~ NA_character_)
    )
  } else if (splitType == "centered") {
    classifyExpr <- rlang::expr(
      dplyr::case_when(!!urgeSym >  0 ~ !!highLabel,
                       !!urgeSym <  0 ~ !!lowLabel,
                       TRUE ~ NA_character_)
    )
  } else {
    stop("splitType must be 'median' or 'centered'", call. = FALSE)
  }

  plotData <- wtpData %>%
    dplyr::filter(good == goodFilter, group == groupFilter) %>%
    dplyr::mutate(splitGroup = !!classifyExpr,
                  splitGroup = factor(splitGroup,
                                      levels = c(highLabel, lowLabel))) %>%
    dplyr::summarize(personMean = mean(value, na.rm = TRUE),
                     .by = c("participant", "quant", "splitGroup")) %>%
    dplyr::mutate(.by = c("quant", "splitGroup"),
                  meanVal = mean(personMean, na.rm = TRUE),
                  seVal   = stats::sd(personMean, na.rm = TRUE) /
                            sqrt(dplyr::n())) %>%
    dplyr::filter(!is.na(splitGroup)) %>%
    dplyr::select(quant, splitGroup, meanVal, seVal) %>%
    dplyr::distinct() %>%
    dplyr::mutate(minVal = meanVal - seVal,
                  maxVal = meanVal + seVal)

  ggplot2::ggplot(plotData,
                  ggplot2::aes(x = quant, y = meanVal, color = splitGroup)) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::geom_point(size = 4) +
    ggplot2::geom_linerange(data = ~ dplyr::filter(.x, splitGroup == lowLabel),
                            ggplot2::aes(x = quant, ymin = minVal,
                                         ymax = meanVal),
                            color = COLOR_BELOW_REFERENCE, linewidth = 1) +
    ggplot2::geom_linerange(data = ~ dplyr::filter(.x, splitGroup == lowLabel),
                            ggplot2::aes(y = minVal, xmin = quant - 0.1,
                                         xmax = quant + 0.1),
                            color = COLOR_BELOW_REFERENCE, linewidth = 1) +
    ggplot2::geom_linerange(data = ~ dplyr::filter(.x, splitGroup == highLabel),
                            ggplot2::aes(x = quant, ymin = meanVal,
                                         ymax = maxVal),
                            color = highColor, linewidth = 1) +
    ggplot2::geom_linerange(data = ~ dplyr::filter(.x, splitGroup == highLabel),
                            ggplot2::aes(y = maxVal, xmin = quant - 0.1,
                                         xmax = quant + 0.1),
                            color = highColor, linewidth = 1) +
    ggplot2::ylab("Subjective Value ($)") +
    ggplot2::xlab("Quantity") +
    ggplot2::ggtitle(plotTitle) +
    ggplot2::scale_color_manual(name = "Quantile",
                                values = c(highColor,
                                           COLOR_BELOW_REFERENCE),
                                labels = c(highLabel, lowLabel)) +
    ggplot2::scale_x_continuous(limits = c(0, 9), breaks = xBreaks,
                                labels = xLabels, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, yMax), breaks = yBreaks,
                                expand = c(0, 0)) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::theme_classic() +
    CustomTheme() +
    .UrgeValueSplitTheme()
}


.UrgeValueSplitTheme <- function() {
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(face = "plain", size = 18,
                     margin = ggplot2::margin(b = 0, t = 15)),
    axis.text.x  = ggplot2::element_text(size = 18, color = "black",
                                         hjust = 0.40,
                     margin = ggplot2::margin(t = 3)),
    axis.title.y = ggplot2::element_text(face = "plain", angle = 90,
                                         size = 18,
                     margin = ggplot2::margin(l = 0, r = 15)),
    axis.text.y  = ggplot2::element_text(size = 18, color = "black",
                                         vjust = 0.45,
                     margin = ggplot2::margin(r = 3)),
    legend.position        = "inside",
    legend.position.inside = c(0.6, 1),
    legend.justification.inside = c(1, 1),
    legend.title           = ggplot2::element_blank(),
    legend.text  = ggplot2::element_text(size = 16, face = "plain",
                     margin = ggplot2::margin(t = 2, b = 2, r = 0, l = 0,
                                              unit = "pt")),
    legend.background      = ggplot2::element_rect(fill = "transparent"),
    legend.spacing.y       = ggplot2::unit(0.1, "cm"),
    plot.title  = ggplot2::element_text(color = "black", size = 20,
                                        face = "plain",
                    margin = ggplot2::margin(b = 20, t = 0), hjust = 0.5)
  )
}
