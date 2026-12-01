################################################################################
##                                                                            ##
##                              EMA FIGURES                                   ##
##                                                                            ##
##  Generates the data panels of the manuscript and supplementary figures     ##
##  (Figure 1A is a study timeline). Figure-specific                          ##
##  plot construction lives inline; recurring patterns (HMM emission          ##
##  densities, state-probability vs predictor lines, urge-effect-on-value     ##
##  median splits, etc.) are built via helpers in figure_helpers.R.           ##
##                                                                            ##
##  Saving uses SaveFigure() (helpers) which stamps each filename             ##
##  and resolves paths via here::here().                                      ##
##                                                                            ##
################################################################################

library(here)

# Load packages, custom functions, and per-figure helpers.
source(here::here("src", "core", "main_code_resources.R"))
source(file.path(SRC_FIGURES_DIR, "figure_helpers.R"))

# Load data and models.
promptLevelDat <- SelectPromptType(ReadPublicPromptData(), PROMPT_TYPE_GENERAL)
wtpDat         <- ReadPublicWtpData()
load(file.path(RESULTS_MODELS_DIR, FIRST_RESULTS_FILE))
load(file.path(RESULTS_MODELS_DIR, VALUE_MODELS_FILE))
load(file.path(RESULTS_MODELS_DIR, DRUG_HMM_RESULTS_FILE))
load(file.path(RESULTS_MODELS_DIR, SWEET_HMM_RESULTS_FILE))
load(file.path(RESULTS_MODELS_DIR, SAVORY_HMM_RESULTS_FILE))
load(DRUG_HMM_PPC_PATH)


################################################################################
##                                                                            ##
##                  FIGURE 1: CONTEXTS AND DRUG CUES                          ##
##                                                                            ##
################################################################################

# Bar label -> full answer text of the context item.
CONTEXT_ANSWERS <- c(
  "watching TV" = "Watching TV/listening to music/playing video games",
  "social media" = "Texting, using social media, or browsing the web",
  "working"      = "Working (job or school work)",
  "eating"       = "Eating",
  "other"        = "Other",
  "commuting"    = "In transit (e.g. driving, in car, on subway, etc.)",
  "resting"      = "Resting or sleeping",
  "socializing"  = "Socializing/hanging out",
  "housework"    = "Housework/chores",
  "hobby"        = "Doing a hobby (e.g. making art, doing yoga, etc.)",
  "self care"    = "Self care (e.g. showering, grooming, etc.)",
  "exercising"   = "Exercising/playing sports",
  "video chat"   = "Video chat (Google Hangout, Skype, FaceTime)"
)

# Bar label -> drug-cue item column.
CUE_ITEM_LABELS <- c(
  "saw\nopioids"                            = "cueSawOpioids",
  "offered\nopioids"                        = "cueOfferedOpioids",
  "tempted to\nuse opioids"                 = "cueTemptedToUseOpioids",
  "handled over\n$10 in cash"               = "cueHandledOver10InCash",
  "curious what\nwould happen\nif used opioids" =
    "cueCuriousWhatWouldHappenIfUsedOpioids",
  "with use\npartner"                       = "cueWithUsePartner"
)

submittedPromptDat <- promptLevelDat %>%
  dplyr::filter(responseType == SUBMISSION_RESPONSE_TYPE)

# --- Panel B: contexts, all participants --------------------------------------

contextPlot <- submittedPromptDat %>%
  FlagContextAnswers(CONTEXT_ANSWERS) %>%
  BuildEndorsementData(names(CONTEXT_ANSWERS)) %>%
  BuildEndorsementBarPlot(xLab = "Context",
                          legendName = "level of context\nendorsement")

# --- Panel C: drug cues, OUD participants -------------------------------------

cuePlot <- submittedPromptDat %>%
  dplyr::filter(group == OUD_GROUP) %>%
  dplyr::rename(dplyr::all_of(CUE_ITEM_LABELS)) %>%
  BuildEndorsementData(names(CUE_ITEM_LABELS)) %>%
  BuildEndorsementBarPlot(xLab = "Drug Cue",
                          legendName = "level of drug cue\nendorsement")

# --- Composite figure ---------------------------------------------------------

contextCompPlot <- ggpubr::ggarrange(contextPlot, cuePlot, ncol = 2) +
  ggplot2::theme(plot.margin = ggplot2::margin(r = 10))

SaveFigure(contextCompPlot, figureDir = "figure_1",
           stem = "figure_1_panels_bc", width = 16.5, height = 6)


################################################################################
##                                                                            ##
##              FIGURE 2: VARIABILITY IN STATE MEASURES                       ##
##                                                                            ##
##  Figure 2 panels are highly bespoke (annotated single-participant timelines##
##  with curved arrows, ellipses, and per-participant trait-line overlays), so##
##  they remain inline. The group-means / group-SDs comparison panels are     ##
##  also kept inline because the annotation positions and significance        ##
##  brackets are unique per panel.                                            ##
##                                                                            ##
################################################################################

# Anonymized IDs of the participants shown in the example panels.
EXAMPLE_OUD_PARTICIPANT     <- 104
EXAMPLE_CONTROL_PARTICIPANT <- 191

exampleOudPlot <- promptLevelDat %>%
  dplyr::filter(participant == EXAMPLE_OUD_PARTICIPANT,
                responseType == SUBMISSION_RESPONSE_TYPE) %>%
  dplyr::select(group, emaDay, promptNumber,
                promptUrgeHeroin:promptUrgeSavory,
                meanPromptUrgeHeroin:meanPromptUrgeSavory) %>%
  dplyr::mutate(
    actualPromptOrder = dplyr::case_match(promptNumber,
                                          1 ~ emaDay,
                                          2 ~ emaDay + 0.33,
                                          3 ~ emaDay + 0.67)
  ) %>%
  tibble::add_row(actualPromptOrder = 29) %>%
  dplyr::mutate(
    meanPromptUrgeHeroin = mean(meanPromptUrgeHeroin, na.rm = TRUE),
    meanPromptUrgeSweet  = mean(meanPromptUrgeSweet,  na.rm = TRUE),
    meanPromptUrgeSavory = mean(meanPromptUrgeSavory, na.rm = TRUE)
  ) %>%
  tidyr::pivot_longer(promptUrgeHeroin:promptUrgeSavory,
                      names_to = "good", values_to = "urge") %>%
  dplyr::mutate(
    good = gsub("promptUrge", "", good),
    good = dplyr::case_match(good,
                             "Heroin" ~ "Drug",
                             "Sweet"  ~ "Sweet",
                             "Savory" ~ "Savory"),
    good = factor(good, levels = c("Drug", "Sweet", "Savory"))
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = actualPromptOrder, y = urge)) +
  ggplot2::geom_line(ggplot2::aes(color = good), linewidth = 2, alpha = 0.4) +
  ggplot2::geom_line(ggplot2::aes(y = meanPromptUrgeHeroin),
                     color = COLOR_DRUG, linetype = "solid",
                     alpha = 1, linewidth = 2) +
  ggplot2::geom_line(ggplot2::aes(y = meanPromptUrgeSweet),
                     color = COLOR_SWEET, linetype = "solid",
                     alpha = 1, linewidth = 2) +
  ggplot2::geom_line(ggplot2::aes(y = meanPromptUrgeSavory),
                     color = COLOR_SAVORY, linetype = "solid",
                     alpha = 1, linewidth = 2) +
  ggplot2::geom_point(ggplot2::aes(color = good), size = 5, alpha = 1) +
  ggforce::geom_ellipse(ggplot2::aes(x0 = 18, y0 = 59, a = 0.5, b = 5,
                                     angle = 0),
                        color = "black", linetype = "dashed") +
  ggplot2::annotate("text", x = 18, y = 74,
                    label = '"state-like"\nmoment-level\ndrug craving',
                    size = 7, color = "black", lineheight = 0.8) +
  ggplot2::geom_curve(ggplot2::aes(x = 12, y = 50, xend = 11, yend = 28),
                      arrow = ggplot2::arrow(length = ggplot2::unit(0.03,
                                                                    "npc")),
                      color = "black") +
  ggplot2::annotate("text", x = 14, y = 56,
                    label = '"trait-like"\nperson-level\ndrug craving',
                    size = 7, color = "black", lineheight = 0.8) +
  ggplot2::scale_color_manual(values = GOOD_COLORS, name = "Urge Type") +
  ggplot2::scale_x_continuous(limits = c(1, 29), breaks = seq(1, 28, 1),
                              labels = c(1, rep("", 5), 7,
                                         rep("", 6), 14,
                                         rep("", 6), 21,
                                         rep("", 6), 28),
                              expand = c(0, 0),
                              minor_breaks = c(seq(1, 28, 1) + 0.33,
                                               seq(1, 28, 1) + 0.67)) +
  ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  ggplot2::ylab("Current Urge") +
  ggplot2::xlab("Day in Study Period") +
  ggplot2::ggtitle("Example OUD Participant") +
  ggplot2::guides(color = ggplot2::guide_legend(nrow = 1),
                  x = ggplot2::guide_axis(minor.ticks = TRUE)) +
  ggplot2::theme_classic() +
  CustomTheme() +
  ggplot2::theme(
    legend.position = "none",
    legend.title = ggplot2::element_blank(),
    legend.background = ggplot2::element_blank(),
    legend.justification = "top",
    legend.text = ggplot2::element_text(margin = ggplot2::margin(t = 5, b = 5,
                                                                 r = 10, l = 5,
                                                                 unit = "pt")),
    plot.margin = ggplot2::margin(t = 10, b = 10, r = 10, l = 10),
    axis.ticks.length = ggplot2::unit(10, "pt"),
    axis.minor.ticks.length = ggplot2::rel(0.5),
    axis.minor.ticks.x.bottom = ggplot2::element_line(color = "darkgray")
  )

exampleControlPlot <- promptLevelDat %>%
  dplyr::filter(participant == EXAMPLE_CONTROL_PARTICIPANT,
                responseType == SUBMISSION_RESPONSE_TYPE) %>%
  dplyr::select(group, emaDay, promptNumber,
                promptUrgeSweet:promptUrgeSavory,
                meanPromptUrgeSweet:meanPromptUrgeSavory) %>%
  dplyr::mutate(
    actualPromptOrder = dplyr::case_match(promptNumber,
                                          1 ~ emaDay,
                                          2 ~ emaDay + 0.33,
                                          3 ~ emaDay + 0.67)
  ) %>%
  tibble::add_row(actualPromptOrder = 29) %>%
  dplyr::mutate(
    meanPromptUrgeSweet  = mean(meanPromptUrgeSweet,  na.rm = TRUE),
    meanPromptUrgeSavory = mean(meanPromptUrgeSavory, na.rm = TRUE)
  ) %>%
  tidyr::pivot_longer(promptUrgeSweet:promptUrgeSavory,
                      names_to = "good", values_to = "urge") %>%
  dplyr::mutate(
    good = gsub("promptUrge", "", good),
    good = factor(good, levels = c("Sweet", "Savory"))
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = actualPromptOrder, y = urge)) +
  ggplot2::geom_line(ggplot2::aes(color = good), linewidth = 2, alpha = 0.4) +
  ggplot2::geom_line(ggplot2::aes(y = meanPromptUrgeSweet),
                     color = COLOR_SWEET, linetype = "solid",
                     alpha = 1, linewidth = 2) +
  ggplot2::geom_line(ggplot2::aes(y = meanPromptUrgeSavory),
                     color = COLOR_SAVORY, linetype = "solid",
                     alpha = 1, linewidth = 2) +
  ggplot2::geom_point(ggplot2::aes(color = good), size = 5, alpha = 1,
                      shape = 17) +
  ggforce::geom_ellipse(ggplot2::aes(x0 = 3, y0 = 63, a = 0.5, b = 5,
                                     angle = 0),
                        color = "black", linetype = "dashed") +
  ggplot2::annotate("text", x = 3, y = 77,
                    label = '"state-like"\nmoment-level\nsweet craving',
                    size = 7, color = "black", lineheight = 0.8) +
  ggforce::geom_ellipse(ggplot2::aes(x0 = 19.67, y0 = 71, a = 0.5, b = 5,
                                     angle = 0),
                        color = "black", linetype = "dashed") +
  ggplot2::annotate("text", x = 19.67, y = 85,
                    label = '"state-like"\nmoment-level\nsavory craving',
                    size = 7, color = "black", lineheight = 0.8) +
  ggplot2::geom_curve(ggplot2::aes(x = 9, y = 80, xend = 6, yend = 49),
                      arrow = ggplot2::arrow(length = ggplot2::unit(0.03,
                                                                    "npc")),
                      color = "black") +
  ggplot2::annotate("text", x = 10.8, y = 82,
                    label = '"trait-like"\nperson-level\nsavory craving',
                    size = 7, color = "black", lineheight = 0.8) +
  ggplot2::geom_curve(ggplot2::aes(x = 5.3, y = 6, xend = 11.8, yend = 18),
                      arrow = ggplot2::arrow(length = ggplot2::unit(0.03,
                                                                    "npc")),
                      color = "black") +
  ggplot2::annotate("text", x = 3.5, y = 6.5,
                    label = '"trait-like"\nperson-level\nsweet craving',
                    size = 7, color = "black", lineheight = 0.8) +
  ggplot2::scale_color_manual(values = c(COLOR_SWEET, COLOR_SAVORY),
                              name = "Good") +
  ggplot2::scale_shape_manual(values = c(16, 17), name = "Group") +
  ggplot2::scale_x_continuous(limits = c(1, 29), breaks = seq(1, 28, 1),
                              labels = c(1, rep("", 5), 7,
                                         rep("", 6), 14,
                                         rep("", 6), 21,
                                         rep("", 6), 28),
                              expand = c(0, 0),
                              minor_breaks = c(seq(1, 28, 1) + 0.33,
                                               seq(1, 28, 1) + 0.67)) +
  ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  ggplot2::ylab("Current Urge") +
  ggplot2::xlab("Day in Study Period") +
  ggplot2::ggtitle("Example CONTROL Participant") +
  ggplot2::guides(color = ggplot2::guide_legend(nrow = 1),
                  x = ggplot2::guide_axis(minor.ticks = TRUE)) +
  ggplot2::theme_classic() +
  CustomTheme() +
  ggplot2::theme(
    legend.position = "none",
    legend.title = ggplot2::element_blank(),
    legend.background = ggplot2::element_blank(),
    legend.justification = "top",
    legend.text = ggplot2::element_text(margin = ggplot2::margin(t = 5, b = 5,
                                                                 r = 10, l = 5,
                                                                 unit = "pt")),
    plot.margin = ggplot2::margin(t = 10, b = 10, r = 10, l = 10),
    axis.ticks.length = ggplot2::unit(10, "pt"),
    axis.minor.ticks.length = ggplot2::rel(0.5),
    axis.minor.ticks.x.bottom = ggplot2::element_line(color = "darkgray")
  )

# --- group means / SDs panels (kept inline; bespoke annotation positions) -----

# Factor levels and axis ranges shared by the two comparison panels.
GOOD_PLOT_LEVELS  <- c("Drug", "Sweet", "Savory")
GROUP_PLOT_LEVELS <- c(OUD_GROUP, CONTROL_GROUP)
URGE_AXIS_LIMITS  <- c(0, 100)
URGE_AXIS_BREAKS  <- seq(0, 100, 25)
SDEV_AXIS_LIMITS  <- c(0, 50)

urgePlotDat <- promptLevelDat %>%
  dplyr::select(participant, group, meanPromptUrgeHeroin,
                meanPromptUrgeSweet, meanPromptUrgeSavory) %>%
  dplyr::distinct() %>%
  tidyr::pivot_longer(cols = meanPromptUrgeHeroin:meanPromptUrgeSavory,
                      names_to = "good", values_to = "meanPromptUrge") %>%
  dplyr::mutate(
    good  = gsub("meanPromptUrge", "", good),
    good  = dplyr::case_match(good, "Heroin" ~ "Drug", .default = good),
    good  = factor(good, levels = GOOD_PLOT_LEVELS),
    group = factor(group, levels = GROUP_PLOT_LEVELS)
  ) %>%
  dplyr::mutate(.by = c("group", "good"),
                groupMeanUrge = mean(meanPromptUrge, na.rm = TRUE),
                groupSeUrge   = stats::sd(meanPromptUrge, na.rm = TRUE) /
                  sqrt(dplyr::n()))

urgeDensityDat <- BuildOutwardHalfDensities(urgePlotDat, "meanPromptUrge")

urgeMeansPlot <- urgePlotDat %>%
  ggplot2::ggplot(ggplot2::aes(x = good, color = good, shape = group)) +
  OutwardHalfDensityLayer(urgeDensityDat) +
  ggplot2::geom_point(ggplot2::aes(y = meanPromptUrge), size = 6, alpha = 0.1,
                      position = ggplot2::position_jitterdodge(
                        dodge.width = GROUP_DODGE_WIDTH, jitter.width = 0.3)) +
  ggplot2::geom_point(ggplot2::aes(y = groupMeanUrge), size = 6, alpha = 1,
                      position = ggplot2::position_dodge(
                        width = GROUP_DODGE_WIDTH)) +
  ggplot2::geom_errorbar(ggplot2::aes(y = groupMeanUrge,
                                      ymin = groupMeanUrge - groupSeUrge,
                                      ymax = groupMeanUrge + groupSeUrge),
                         width = 0.2, linewidth = 1,
                         position = ggplot2::position_dodge(
                           width = GROUP_DODGE_WIDTH)) +
  ggplot2::geom_segment(ggplot2::aes(x = 1.8, y = 98, xend = 2.2, yend = 98),
                        color = "black") +
  ggplot2::annotate("text", x = 2, y = 99, label = "*", size = 15) +
  ggplot2::geom_segment(ggplot2::aes(x = 0.8, y = 98, xend = 1.2, yend = 98),
                        color = "black") +
  ggplot2::annotate("text", x = 1, y = 99, label = "***", size = 15) +
  ggplot2::ylab("Current Urge (Mean)") +
  ggplot2::xlab("Urge Target") +
  ggplot2::scale_color_manual(values = GOOD_COLORS, name = "Good") +
  ggplot2::scale_fill_manual(values = GOOD_COLORS, name = "Good") +
  ggplot2::scale_shape_manual(values = c(16, 17), name = "Group") +
  # The density layer supplies numeric x positions, so the x scale must be
  # declared; ggplot2 otherwise infers a continuous scale from that first layer.
  ggplot2::scale_x_discrete() +
  ggplot2::scale_y_continuous(limits = URGE_AXIS_LIMITS,
                              breaks = URGE_AXIS_BREAKS) +
  ggplot2::theme_classic() +
  CustomTheme() +
  ggplot2::theme(
    legend.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(margin = ggplot2::margin(t = 5, b = 5,
                                                                 r = 10, l = 5,
                                                                 unit = "pt")),
    legend.background = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(t = 30, b = 10, r = 10, l = 10)
  )

sDevPlotDat <- promptLevelDat %>%
  dplyr::select(participant, group, promptUrgeHeroin, promptUrgeSweet,
                promptUrgeSavory) %>%
  dplyr::summarize(.by = c("participant", "group"),
                   sDevHeroin = stats::sd(promptUrgeHeroin, na.rm = TRUE),
                   sDevSweet  = stats::sd(promptUrgeSweet,  na.rm = TRUE),
                   sDevSavory = stats::sd(promptUrgeSavory, na.rm = TRUE)) %>%
  dplyr::filter(!is.na(sDevHeroin)) %>%
  tidyr::pivot_longer(sDevHeroin:sDevSavory,
                      names_to = "good", values_to = "sDev") %>%
  dplyr::mutate(
    good  = gsub("sDev", "", good),
    good  = dplyr::case_match(good, "Heroin" ~ "Drug", .default = good),
    good  = factor(good, levels = GOOD_PLOT_LEVELS),
    group = factor(group, levels = GROUP_PLOT_LEVELS)
  ) %>%
  dplyr::mutate(.by = c("group", "good"),
                groupMeanSdev = mean(sDev, na.rm = TRUE),
                groupSeSdev   = stats::sd(sDev, na.rm = TRUE) /
                  sqrt(dplyr::n()))

sDevDensityDat <- BuildOutwardHalfDensities(sDevPlotDat, "sDev")

sDevPlot <- sDevPlotDat %>%
  ggplot2::ggplot(ggplot2::aes(x = good, color = good, shape = group)) +
  OutwardHalfDensityLayer(sDevDensityDat) +
  ggplot2::geom_point(ggplot2::aes(y = sDev), size = 6, alpha = 0.1,
                      position = ggplot2::position_jitterdodge(
                        dodge.width = GROUP_DODGE_WIDTH, jitter.width = 0.3)) +
  ggplot2::geom_point(ggplot2::aes(y = groupMeanSdev), size = 6,
                      position = ggplot2::position_dodge(
                        width = GROUP_DODGE_WIDTH)) +
  ggplot2::geom_errorbar(ggplot2::aes(y = groupMeanSdev,
                                      ymin = groupMeanSdev - groupSeSdev,
                                      ymax = groupMeanSdev + groupSeSdev),
                         width = 0.2, linewidth = 1,
                         position = ggplot2::position_dodge(
                           width = GROUP_DODGE_WIDTH)) +
  ggplot2::scale_y_continuous(limits = SDEV_AXIS_LIMITS) +
  ggplot2::geom_segment(ggplot2::aes(x = 0.8, y = 48, xend = 1.2, yend = 48),
                        color = "black") +
  ggplot2::annotate("text", x = 1, y = 49, label = "***", size = 15) +
  ggplot2::ylab("Current Urge (SD)") +
  ggplot2::xlab("Urge Target") +
  ggplot2::scale_color_manual(values = GOOD_COLORS, name = "Good") +
  ggplot2::scale_fill_manual(values = GOOD_COLORS, name = "Good") +
  ggplot2::scale_shape_manual(values = c(16, 17), name = "Group") +
  # The density layer supplies numeric x positions, so the x scale must be
  # declared; ggplot2 otherwise infers a continuous scale from that first layer.
  ggplot2::scale_x_discrete() +
  ggplot2::theme_classic() +
  CustomTheme() +
  ggplot2::theme(
    legend.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(margin = ggplot2::margin(t = 5, b = 5,
                                                                 r = 10, l = 5,
                                                                 unit = "pt")),
    legend.background = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(t = 10, b = 10, r = 10, l = 10)
  )

examplePlots <- ggpubr::ggarrange(exampleOudPlot, exampleControlPlot,
                                  ncol = 2, common.legend = TRUE,
                                  legend = "top", labels = c("A", "B"),
                                  font.label = list(size = 36))
meanSdPlots  <- ggpubr::ggarrange(urgeMeansPlot, sDevPlot, ncol = 2, nrow = 1,
                                  common.legend = TRUE, legend = "top",
                                  labels = c("C", "D"),
                                  font.label = list(size = 36))
compUrgePlot <- ggpubr::ggarrange(examplePlots, meanSdPlots,
                                  ncol = 1, nrow = 2)

SaveFigure(compUrgePlot, figureDir = "figure_2",
           stem = "figure_2_example_plots_mean_sd_comparison",
           width = 30, height = 18, formats = c("png", "eps"))


################################################################################
##                                                                            ##
##              FIGURE 3: URGE COVARIATION (PERSON / MOMENT)                  ##
##                                                                            ##
##  Bespoke correlation heatmaps. Kept inline.                                ##
##                                                                            ##
################################################################################

meanCorrPlot <- ggplot2::ggplot(urgeSpearmanCorrMat %>%
                                    dplyr::filter(group != ""),
                                ggplot2::aes(Var1, Var2, fill = value)) +
  ggplot2::geom_tile(na.rm = TRUE, ggplot2::aes(color = group),
                     linewidth = 4) +
  ggplot2::scale_fill_gradientn(colors = c("#0C6291", "white", "#A63446"),
                                limits = c(-1, 1),
                                labels = c("-1", "", "0", "", "1"),
                                na.value = "white",
                                name = expression(italic("R"))) +
  ggplot2::geom_text(ggplot2::aes(label = paste0(round(value, digits = 2),
                                                 sigText)),
                     size = 16) +
  ggplot2::coord_equal() +
  ggplot2::labs(x = NULL, y = NULL, fill = NULL) +
  ggplot2::scale_x_discrete(position = "top") +
  ggplot2::scale_color_manual(values = c("darkgray", "black"), name = NULL) +
  ggplot2::ggtitle("Person-Level (Mean) Urge") +
  CustomTheme() +
  ggplot2::theme(
    text                   = ggplot2::element_text(size = 24),
    axis.text.x.top        = ggplot2::element_text(hjust = 0.5),
    panel.background       = ggplot2::element_rect(fill = "white"),
    panel.border           = ggplot2::element_blank(),
    legend.text            = ggplot2::element_text(size = 16, face = "plain",
                                                   margin = ggplot2::margin(t = 5, b = 5, r = 0,
                                                                            l = 5, unit = "pt")),
    legend.spacing.x       = ggplot2::unit(5, "pt"),
    legend.spacing.y       = ggplot2::unit(5, "pt"),
    legend.key.width       = ggplot2::unit(37, "pt"),
    legend.key.height      = ggplot2::unit(20, "pt"),
    legend.background      = ggplot2::element_rect(color = NA),
    legend.title           = ggplot2::element_text(size = 24, face = "plain",
                                                   hjust = 0.2),
    legend.position        = "inside",
    legend.position.inside = c(1.1, 0.68),
    plot.title             = ggplot2::element_text(color = "black", size = 42,
                                                   face = "plain")
  )


centCorrPlot <- ggplot2::ggplot(urgeRepeatedCorrMat %>%
                                    dplyr::filter(group != "") %>%
                                    dplyr::mutate(group = factor(
                                      group, levels = GROUP_PLOT_LEVELS)),
                                ggplot2::aes(Var1, Var2, fill = value)) +
  ggplot2::geom_tile(na.rm = TRUE, ggplot2::aes(color = group),
                     linewidth = 4) +
  ggplot2::scale_fill_gradientn(colors = c("#0C6291", "white", "#A63446"),
                                limits = c(-1, 1),
                                na.value = "white",
                                name = expression(italic("R"))) +
  ggplot2::geom_text(ggplot2::aes(label = paste0(round(value, digits = 2),
                                                 sigText)),
                     size = 16) +
  ggplot2::coord_equal() +
  ggplot2::labs(x = NULL, y = NULL, fill = NULL) +
  ggplot2::scale_x_discrete(position = "top") +
  ggplot2::scale_color_manual(values = c("black", "darkgray"), name = NULL) +
  ggplot2::ggtitle("Moment-Level (Mean-Centered) Urge") +
  CustomTheme() +
  ggplot2::theme(
    text                   = ggplot2::element_text(size = 24),
    axis.text.x.top        = ggplot2::element_text(hjust = 0.5),
    panel.background       = ggplot2::element_rect(fill = "white"),
    panel.border           = ggplot2::element_blank(),
    legend.text            = ggplot2::element_text(size = 32, face = "plain",
                                                   margin = ggplot2::margin(t = 5, b = 5, r = 10,
                                                                            l = 5, unit = "pt")),
    legend.spacing.x       = ggplot2::unit(5, "pt"),
    legend.spacing.y       = ggplot2::unit(10, "pt"),
    legend.key.width       = ggplot2::unit(40, "pt"),
    legend.key.height      = ggplot2::unit(30, "pt"),
    legend.background      = ggplot2::element_rect(color = NA),
    legend.title           = ggplot2::element_text(size = 24, face = "plain",
                                                   hjust = 0.2),
    legend.position        = "inside",
    legend.position.inside = c(1.1, 0.68),
    plot.title             = ggplot2::element_text(color = "black", size = 42,
                                                   face = "plain")
  )

corrCompPlot <- ggpubr::ggarrange(meanCorrPlot, centCorrPlot,
                                  common.legend = TRUE, legend = "top",
                                  labels = "AUTO",
                                  font.label = list(size = 36)) +
  ggplot2::theme(legend.spacing.x = ggplot2::unit(10, "pt"))

SaveFigure(corrCompPlot, figureDir = "figure_3",
           stem = "figure_3_person_moment_correlation",
           width = 24, height = 8, formats = c("eps"))


################################################################################
##                                                                            ##
##                          FIGURE 5: DRUG HMM                                ##
##                                                                            ##
################################################################################

# --- Panels A1 / A2: emission posterior densities -----------------------------

drugOudHmmUrgeDensityPlot <- BuildHmmEmissionDensityPlot(
  modelChains  = drugOudHmmTwoState,
  depFilter    = "momentUrge",
  cravingState = drugOudHmmCravingState,
  fillColor    = COLOR_DRUG,
  yLimits      = c(0, 0.3),
  yBreaks      = seq(0, 0.3, 0.1),
  xLimits      = c(-10, 20),
  xBreaks      = seq(-10, 20, 10)
)
SaveFigure(drugOudHmmUrgeDensityPlot, "figure_5", "figure_5a1_urge_post_dens",
           width = 14, height = 8, formats = "eps")

drugOudHmmValueDensityPlot <- BuildHmmEmissionDensityPlot(
  modelChains              = drugOudHmmTwoState,
  depFilter                = "momentValue",
  cravingState             = drugOudHmmCravingState,
  fillColor                = COLOR_DRUG,
  yLimits                  = c(0, 1),
  yBreaks                  = seq(0, 1, 0.2),
  xLimits                  = c(-2.5, 7.5),
  xBreaks                  = seq(-2.5, 7.5, 2.5)
)
SaveFigure(drugOudHmmValueDensityPlot, "figure_5", "figure_5a2_value_post_dens",
           width = 14, height = 8, formats = "eps")

# --- Panels B / C: state-prob vs urge / value ---------------------------------

drugOudHmmUrgePlotDat <- BuildHmmStatePredictorPlotData(
  model = drugOudHmmUrgeModel,
  predictorSpecs = data.frame(
    column = c("centPromptUrgeHeroin",
               "centPromptUrgeSweet",
               "centPromptUrgeSavory"),
    label  = c("Drug", "Sweet", "Savory"),
    stringsAsFactors = FALSE
  ),
  levelCol = "urgeType",
  levelFactorLevels = c("Drug", "Sweet", "Savory")
)

drugOudHmmUrgePlot <- BuildHmmStateProbVsPredictorPlot(
  plotData    = drugOudHmmUrgePlotDat,
  levelCol    = "urgeType",
  ylabText    = "P(Drug Craving State)",
  xlabExpr    = bquote(Urge[Moment]),
  xCoordLim   = c(-50, 50),
  annotations = list(list(x = 30, y = 0.45, label = "***"))
)

drugOudHmmValuePlotDat <- BuildHmmStatePredictorPlotData(
  model = drugOudHmmValueModel,
  predictorSpecs = data.frame(
    column = c("centValueHeroin", "centValueSweet", "centValueSavory"),
    label  = c("Drug", "Sweet", "Savory"),
    stringsAsFactors = FALSE
  ),
  levelCol = "valueType",
  levelFactorLevels = c("Drug", "Sweet", "Savory")
)

drugOudHmmValuePlot <- BuildHmmStateProbVsPredictorPlot(
  plotData    = drugOudHmmValuePlotDat,
  levelCol    = "valueType",
  ylabText    = "P(Drug Craving State)",
  xlabExpr    = bquote(Value[Moment]),
  xCoordLim   = c(-20, 20),
  annotations = list(list(x = 12, y = 0.55, label = "***"))
)

drugOudHmmUrgeValuePlot <- ggpubr::ggarrange(
  drugOudHmmUrgePlot, drugOudHmmValuePlot,
  common.legend = TRUE, legend = "top", nrow = 2, ncol = 1
)
SaveFigure(drugOudHmmUrgeValuePlot, "figure_5",
           "figure_5bc_urge_value_drug_state_pr",
           width = 10, height = 16, formats = "eps")

# --- Panel D: state-prob vs cue exposure --------------------------------------

drugOudHmmCuePlotDat <- BuildHmmCuePlotData(drugOudHmmCueModel)

drugOudHmmMomentCuePlot <- BuildHmmMomentCuePlot(
  cueData    = drugOudHmmCuePlotDat,
  lineColor  = COLOR_DRUG,
  ylabText   = "P(Drug Craving)",
  annotation = list(x = -1, y = 0.27, label = "**")
)
SaveFigure(drugOudHmmMomentCuePlot, "figure_5",
           "figure_5d_moment_cues_drug_state_pr",
           width = 10, height = 8, formats = "eps")

drugOudHmmPersonCuePlot <- BuildHmmPersonCuePlot(
  cueData    = drugOudHmmCuePlotDat,
  lineColor  = COLOR_DRUG,
  ylabText   = "P(Drug Craving)",
  annotation = list(x = 1.5, y = 0.42, label = "**")
)
SaveFigure(drugOudHmmPersonCuePlot, "figure_5",
           "figure_5d_person_cues_drug_state_pr",
           width = 15, height = 12, formats = "eps")

# --- Panel E: drug use vs state probability -----------------------------------

drugOudHmmDrugUsePlot <- BuildHmmDrugUsePlot(
  drugUseModel   = drugOudHmmDrugUseModel,
  lineColor      = COLOR_DRUG,
  xlabText       = "P(Drug Craving)",
  yLimits        = c(-12, 0),
  annotation     = list(x = 0.5, y = -6, label = "***")
)
SaveFigure(drugOudHmmDrugUsePlot, "figure_5", "figure_5e_use_drug_state_pr",
           width = 10, height = 8, formats = "eps")


################################################################################
##                                                                            ##
##                  FIGURE S1: URGE EFFECTS ON VALUE (OUD)                    ##
##                                                                            ##
##  Six panels (A-F): {Drug, Sweet, Savory} x {person-median, centered}.      ##
##  Each panel is built via BuildUrgeValueSplitPlot().                        ##
##                                                                            ##
################################################################################

# Panel A: MEAN drug urge - drug WTP
meanDrugDrugOudPlot <- BuildUrgeValueSplitPlot(
  wtpData     = wtpDat,
  goodFilter  = "heroin",
  groupFilter = OUD_GROUP,
  urgeCol     = "meanPromptUrgeHeroin",
  splitType   = "median",
  highLabel   = ">median",
  lowLabel    = "<median",
  highColor   = COLOR_DRUG,
  plotTitle   = "Person-Level Drug Urge (OUD)",
  yMax        = 31,
  yBreaks     = seq(0, 30, 5),
  xBreaks     = c(0, 1, 2, 3, 5, 8),
  xLabels     = c("0", "1", "2", "3", "5", "8")
)
# Panel B: CENTERED drug urge - drug WTP
centDrugDrugOudPlot <- BuildUrgeValueSplitPlot(
  wtpDat, "heroin", OUD_GROUP, "centPromptUrgeHeroin", "centered",
  ">usual", "<usual", COLOR_DRUG,
  "Moment-Level Drug Urge (OUD)",
  31, seq(0, 30, 5),
  c(0, 1, 2, 3, 5, 8), c("0", "1", "2", "3", "5", "8")
)
# Panel C: MEAN sweet urge - snickers WTP
meanSnickersSweetOudPlot <- BuildUrgeValueSplitPlot(
  wtpDat, "snickers", OUD_GROUP, "meanPromptUrgeSweet", "median",
  ">median", "<median", COLOR_SWEET,
  "Person-Level Sweet Urge (OUD)",
  31, seq(0, 30, 5),
  c(0, 1, 2, 3, 5, 8), c("0", "1", "2", "3", "5", "8")
)
# Panel D: CENTERED sweet urge - snickers WTP
centSnickersSweetOudPlot <- BuildUrgeValueSplitPlot(
  wtpDat, "snickers", OUD_GROUP, "centPromptUrgeSweet", "centered",
  ">usual", "<usual", COLOR_SWEET,
  "Moment-Level Sweet Urge (OUD)",
  31, seq(0, 30, 5),
  c(0, 1, 2, 3, 5, 8), c("0", "1", "2", "3", "5", "8")
)
# Panel E: MEAN savory urge - doritos WTP
meanDoritosSavoryOudPlot <- BuildUrgeValueSplitPlot(
  wtpDat, "doritos", OUD_GROUP, "meanPromptUrgeSavory", "median",
  ">median", "<median", COLOR_SAVORY,
  "Person-Level Savory Urge (OUD)",
  31, seq(0, 30, 5),
  c(0, 1, 2, 3, 5, 8), c("0", "1", "2", "3", "5", "8")
)
# Panel F: CENTERED savory urge - doritos WTP
centDoritosSavoryOudPlot <- BuildUrgeValueSplitPlot(
  wtpDat, "doritos", OUD_GROUP, "centPromptUrgeSavory", "centered",
  ">usual", "<usual", COLOR_SAVORY,
  "Moment-Level Savory Urge (OUD)",
  31, seq(0, 30, 5),
  c(0, 1, 2, 3, 5, 8), c("0", "1", "2", "3", "5", "8")
)

meanCentUrgeValueOudPlot <- ggpubr::ggarrange(
  meanDrugDrugOudPlot, centDrugDrugOudPlot,
  meanSnickersSweetOudPlot, centSnickersSweetOudPlot,
  meanDoritosSavoryOudPlot, centDoritosSavoryOudPlot,
  ncol = 2, nrow = 3, labels = "AUTO",
  font.label = list(size = 24)
)

SaveFigure(meanCentUrgeValueOudPlot, "figure_s1",
           "figure_s1_mean_cent_urge_value_oud",
           width = 14, height = 18)


################################################################################
##                                                                            ##
##              FIGURE S2: URGE EFFECTS ON VALUE (CONTROL)                    ##
##                                                                            ##
##  Four panels (CONTROL has no drug-urge panel): Sweet x {person, centered}  ##
##  and Savory x {person, centered}.                                          ##
##                                                                            ##
################################################################################

meanSnickersSweetControlPlot <- BuildUrgeValueSplitPlot(
  wtpDat, "snickers", CONTROL_GROUP, "meanPromptUrgeSweet", "median",
  ">median", "<median", COLOR_SWEET,
  "Person-Level Sweet Urge (CONTROL)",
  31, seq(0, 30, 5),
  c(1, 2, 3, 5, 8), c("1", "2", "3", "5", "8")
)
centSnickersSweetControlPlot <- BuildUrgeValueSplitPlot(
  wtpDat, "snickers", CONTROL_GROUP, "centPromptUrgeSweet", "centered",
  ">usual", "<usual", COLOR_SWEET,
  "Moment-Level Sweet Urge (CONTROL)",
  31, seq(0, 30, 5),
  c(1, 2, 3, 5, 8), c("1", "2", "3", "5", "8")
)
meanDoritosSavoryControlPlot <- BuildUrgeValueSplitPlot(
  wtpDat, "doritos", CONTROL_GROUP, "meanPromptUrgeSavory", "median",
  ">median", "<median", COLOR_SAVORY,
  "Person-Level Savory Urge (CONTROL)",
  31, seq(0, 30, 5),
  c(1, 2, 3, 5, 8), c("1", "2", "3", "5", "8")
)
centDoritosSavoryControlPlot <- BuildUrgeValueSplitPlot(
  wtpDat, "doritos", CONTROL_GROUP, "centPromptUrgeSavory", "centered",
  ">usual", "<usual", COLOR_SAVORY,
  "Moment-Level Savory Urge (CONTROL)",
  31, seq(0, 30, 5),
  c(1, 2, 3, 5, 8), c("1", "2", "3", "5", "8")
)

meanCentUrgeValueControlPlot <- ggpubr::ggarrange(
  meanSnickersSweetControlPlot, centSnickersSweetControlPlot,
  meanDoritosSavoryControlPlot, centDoritosSavoryControlPlot,
  ncol = 2, nrow = 2, labels = "AUTO",
  font.label = list(size = 24)
)

SaveFigure(meanCentUrgeValueControlPlot, "figure_s2",
           "figure_s2_mean_cent_urge_value_control",
           width = 14, height = 12)


################################################################################
##                                                                            ##
##              FIGURE S3: DRUG HMM POSTERIOR PREDICTIVE CHECK                ##
##                                                                            ##
##  For each PPC sample, compute the per-participant mean and then the group  ##
##  mean. Plot a histogram of those per-sample group means with the           ##
##  empirical group mean overlaid as a red vline.                             ##
##                                                                            ##
##  Assumes drugOudHmmPpcOutputs[[s]]$obs has columns `observation 1`,        ##
##  `observation 2`, and `subj`; and drugOudHmmMatrixDat has columns          ##
##  momentUrge, momentValue, and participant.                                 ##
##                                                                            ##
################################################################################

drugPpcSampleMeans <- SummarizePpcSampleMeans(drugOudHmmPpcOutputs) %>%
  tidyr::pivot_longer(c("drugUrge", "drugValue"),
                      names_to = "variable", values_to = "values") %>%
  dplyr::mutate(variable = factor(variable,
                                  levels = c("drugUrge", "drugValue")))

drugEmpiricalGroupMeans <- as.data.frame(drugOudHmmMatrixDat) %>%
  dplyr::summarize(.by = "participant",
                   drugUrge  = mean(momentUrge, na.rm = TRUE),
                   drugValue = mean(momentValue, na.rm = TRUE)) %>%
  dplyr::summarize(drugUrge  = mean(drugUrge,  na.rm = TRUE),
                   drugValue = mean(drugValue, na.rm = TRUE)) %>%
  tidyr::pivot_longer(c("drugUrge", "drugValue"),
                      names_to = "variable", values_to = "xint") %>%
  dplyr::mutate(variable = factor(variable,
                                  levels = c("drugUrge", "drugValue")))

drugOudHmmPpcUrgePlot <- ggplot2::ggplot(
  drugPpcSampleMeans %>% dplyr::filter(variable == "drugUrge"),
  ggplot2::aes(x = values)
) +
  ggplot2::geom_histogram(color = "gray", fill = "black", bins = 105) +
  ggplot2::geom_vline(
    data = drugEmpiricalGroupMeans %>% dplyr::filter(variable == "drugUrge"),
    ggplot2::aes(xintercept = xint),
    linetype = "solid", color = "red", linewidth = 2, alpha = 0.8
  ) +
  ggplot2::ylab("Frequency") +
  ggplot2::xlab(NULL) +
  ggplot2::scale_x_continuous(limits = c(-3, 5), breaks = seq(-3, 5, 1),
                              expand = c(0, 0)) +
  ggplot2::scale_y_continuous(limits = c(0, 25), expand = c(0, 0)) +
  ggplot2::ggtitle(bquote("Drug Urge"[Moment])) +
  ggplot2::theme_classic() +
  CustomTheme() +
  ggplot2::theme(panel.spacing = ggplot2::unit(3, "lines"))

drugOudHmmPpcValuePlot <- ggplot2::ggplot(
  drugPpcSampleMeans %>% dplyr::filter(variable == "drugValue"),
  ggplot2::aes(x = values)
) +
  ggplot2::geom_histogram(color = "gray", fill = "black", bins = 105) +
  ggplot2::geom_vline(
    data = drugEmpiricalGroupMeans %>% dplyr::filter(variable == "drugValue"),
    ggplot2::aes(xintercept = xint),
    linetype = "solid", color = "red", linewidth = 2, alpha = 0.8
  ) +
  ggplot2::ylab("Frequency") +
  ggplot2::xlab(NULL) +
  ggplot2::scale_x_continuous(limits = c(-2, 2), breaks = seq(-2, 2, 1),
                              expand = c(0, 0)) +
  ggplot2::scale_y_continuous(limits = c(0, 30), expand = c(0, 0)) +
  ggplot2::ggtitle(bquote("Drug Value"[Moment])) +
  ggplot2::theme_classic() +
  CustomTheme() +
  ggplot2::theme(panel.spacing = ggplot2::unit(3, "lines"))

drugOudHmmPpcPlot <- ggpubr::ggarrange(
  drugOudHmmPpcUrgePlot, drugOudHmmPpcValuePlot,
  nrow = 2, ncol = 1, labels = "AUTO", font.label = list(size = 36)
)

SaveFigure(drugOudHmmPpcPlot, "figure_s3", "figure_s3_drug_hmm_ppc",
           width = 10, height = 14)


################################################################################
##                                                                            ##
##                  FIGURE S4: SWEET HMM IN OUD                               ##
##                                                                            ##
################################################################################

sweetOudHmmUrgeDensityPlot <- BuildHmmEmissionDensityPlot(
  modelChains              = sweetOudHmmTwoState,
  depFilter                = "momentUrge",
  cravingState             = sweetOudHmmCravingState,
  fillColor                = COLOR_SWEET,
  yLimits                  = c(0, 0.21),
  yBreaks                  = seq(0, 0.3, 0.1),
  xLimits                  = c(-10, 20),
  xBreaks                  = seq(-10, 20, 10),
  hideColorLegend          = TRUE
)
SaveFigure(sweetOudHmmUrgeDensityPlot, "figure_s4",
           "figure_s4a1_urge_post_dens",
           width = 14, height = 8, formats = "eps")

sweetOudHmmValueDensityPlot <- BuildHmmEmissionDensityPlot(
  sweetOudHmmTwoState, "momentValue", sweetOudHmmCravingState, COLOR_SWEET,
  c(0, 1.1), seq(0, 1.0, 0.2),
  c(-2.5, 7.5), seq(-2.5, 7.5, 2.5)
)
SaveFigure(sweetOudHmmValueDensityPlot, "figure_s4",
           "figure_s4a2_value_post_dens",
           width = 14, height = 8, formats = "eps")

sweetOudHmmUrgePlotDat <- BuildHmmStatePredictorPlotData(
  model = sweetOudHmmUrgeModel,
  predictorSpecs = data.frame(
    column = c("centPromptUrgeHeroin",
               "centPromptUrgeSweet",
               "centPromptUrgeSavory"),
    label  = c("Drug", "Sweet", "Savory"),
    stringsAsFactors = FALSE),
  levelCol = "urgeType",
  levelFactorLevels = c("Drug", "Sweet", "Savory")
)
sweetOudHmmUrgePlot <- BuildHmmStateProbVsPredictorPlot(
  sweetOudHmmUrgePlotDat, "urgeType", "P(Sweet Craving)",
  bquote(Urge[Moment]), c(-50, 50),
  list(list(x = 30, y = 0.40, label = "***"),
       list(x = 40, y = 0.32, label = "*"))
)

sweetOudHmmValuePlotDat <- BuildHmmStatePredictorPlotData(
  model = sweetOudHmmValueModel,
  predictorSpecs = data.frame(
    column = c("centValueHeroin", "centValueSweet", "centValueSavory"),
    label  = c("Drug", "Sweet", "Savory"),
    stringsAsFactors = FALSE),
  levelCol = "valueType",
  levelFactorLevels = c("Drug", "Sweet", "Savory")
)
sweetOudHmmValuePlot <- BuildHmmStateProbVsPredictorPlot(
  sweetOudHmmValuePlotDat, "valueType", "P(Sweet Craving)",
  bquote(Value[Moment]), c(-20, 20),
  list(list(x = 8, y = 0.55, label = "***"))
)

sweetOudHmmUrgeValuePlot <- ggpubr::ggarrange(sweetOudHmmUrgePlot,
                                              sweetOudHmmValuePlot,
                                              common.legend = TRUE, legend = "top",
                                              nrow = 2, ncol = 1)
SaveFigure(sweetOudHmmUrgeValuePlot, "figure_s4",
           "figure_s4bc_urge_value_oud_sweet_state_pr",
           width = 10, height = 16, formats = "eps")

sweetOudHmmCuePlotDat <- BuildHmmCuePlotData(sweetOudHmmCueModel)
sweetOudHmmMomentCuePlot <- BuildHmmMomentCuePlot(
  sweetOudHmmCuePlotDat, COLOR_SWEET, "P(Sweet Craving)"
)
SaveFigure(sweetOudHmmMomentCuePlot, "figure_s4",
           "figure_s4d_moment_cues_oud_sweet_state_pr",
           width = 10, height = 8, formats = "eps")
sweetOudHmmPersonCuePlot <- BuildHmmPersonCuePlot(
  sweetOudHmmCuePlotDat, COLOR_SWEET, "P(Sweet Craving)",
  ylabHjust = 0.70
)
SaveFigure(sweetOudHmmPersonCuePlot, "figure_s4",
           "figure_s4d_person_cues_oud_sweet_state_pr",
           width = 15, height = 12, formats = "eps")

sweetOudHmmDrugUsePlot <- BuildHmmDrugUsePlot(
  sweetOudHmmDrugUseModel, COLOR_SWEET, "P(Sweet Craving)", c(-12, 0)
)
SaveFigure(sweetOudHmmDrugUsePlot, "figure_s4",
           "figure_s4e_use_oud_sweet_state_pr",
           width = 10, height = 8, formats = "eps")


################################################################################
##                                                                            ##
##                  FIGURE S5: SWEET HMM IN CONTROL                           ##
##                                                                            ##
################################################################################

sweetControlHmmUrgeDensityPlot <- BuildHmmEmissionDensityPlot(
  sweetControlHmmTwoState, "momentUrge", sweetControlHmmCravingState,
  COLOR_SWEET,
  c(0, 0.15), seq(0, 0.15, 0.05),
  c(-25, 25), seq(-25, 25, 5),
  hideColorLegend = TRUE
)
SaveFigure(sweetControlHmmUrgeDensityPlot, "figure_s5",
           "figure_s5a1_urge_post_dens",
           width = 14, height = 8, formats = "eps")

sweetControlHmmValueDensityPlot <- BuildHmmEmissionDensityPlot(
  sweetControlHmmTwoState, "momentValue", sweetControlHmmCravingState,
  COLOR_SWEET,
  c(0, 1), seq(0, 1.0, 0.2),
  c(-5, 5), seq(-5, 5, 2.5)
)
SaveFigure(sweetControlHmmValueDensityPlot, "figure_s5",
           "figure_s5a2_value_post_dens",
           width = 14, height = 8, formats = "eps")

sweetControlHmmUrgePlotDat <- BuildHmmStatePredictorPlotData(
  model = sweetControlHmmUrgeModel,
  predictorSpecs = data.frame(
    column = c("centPromptUrgeSweet", "centPromptUrgeSavory"),
    label  = c("Sweet", "Savory"),
    stringsAsFactors = FALSE),
  levelCol = "urgeType",
  levelFactorLevels = c("Sweet", "Savory")
)
sweetControlHmmUrgePlot <- BuildHmmStateProbVsPredictorPlot(
  sweetControlHmmUrgePlotDat, "urgeType", "P(Sweet Craving)",
  bquote(Urge[Moment]), c(-50, 50),
  annotations = list(list(x = 8, y = 0.35, label = "*")),
  colorPalette = c(COLOR_SWEET, COLOR_SAVORY),
  levelFactorLevels = c("Sweet", "Savory")
)

sweetControlHmmValuePlotDat <- BuildHmmStatePredictorPlotData(
  model = sweetControlHmmValueModel,
  predictorSpecs = data.frame(
    column = c("centValueSweet", "centValueSavory"),
    label  = c("Sweet", "Savory"),
    stringsAsFactors = FALSE),
  levelCol = "valueType",
  levelFactorLevels = c("Sweet", "Savory")
)
sweetControlHmmValuePlot <- BuildHmmStateProbVsPredictorPlot(
  sweetControlHmmValuePlotDat, "valueType", "P(Sweet Craving)",
  bquote(Value[Moment]), c(-20, 20),
  colorPalette = c(COLOR_SWEET, COLOR_SAVORY),
  levelFactorLevels = c("Sweet", "Savory")
)

sweetControlHmmUrgeValuePlot <- ggpubr::ggarrange(sweetControlHmmUrgePlot,
                                                  sweetControlHmmValuePlot,
                                                  common.legend = TRUE,
                                                  legend = "top",
                                                  nrow = 2, ncol = 1)
SaveFigure(sweetControlHmmUrgeValuePlot, "figure_s5",
           "figure_s5bc_urge_value_control_sweet_state_pr",
           width = 10, height = 16, formats = "eps")


################################################################################
##                                                                            ##
##                  FIGURE S6: SAVORY HMM IN OUD                              ##
##                                                                            ##
################################################################################

savoryOudHmmUrgeDensityPlot <- BuildHmmEmissionDensityPlot(
  savoryOudHmmTwoState, "momentUrge", savoryOudHmmCravingState, COLOR_SAVORY,
  c(0, 0.25), seq(0, 0.25, 0.05),
  c(-20, 20), seq(-20, 20, 10),
  hideColorLegend = TRUE
)
SaveFigure(savoryOudHmmUrgeDensityPlot, "figure_s6",
           "figure_s6a1_urge_post_dens",
           width = 14, height = 8, formats = "eps")

savoryOudHmmValueDensityPlot <- BuildHmmEmissionDensityPlot(
  savoryOudHmmTwoState, "momentValue", savoryOudHmmCravingState, COLOR_SAVORY,
  c(0, 1.1), seq(0, 1.0, 0.2),
  c(-2.5, 7.5), seq(-2.5, 7.5, 2.5)
)
SaveFigure(savoryOudHmmValueDensityPlot, "figure_s6",
           "figure_s6a2_value_post_dens",
           width = 14, height = 8, formats = "eps")

savoryOudHmmUrgePlotDat <- BuildHmmStatePredictorPlotData(
  model = savoryOudHmmUrgeModel,
  predictorSpecs = data.frame(
    column = c("centPromptUrgeHeroin",
               "centPromptUrgeSweet",
               "centPromptUrgeSavory"),
    label  = c("Drug", "Sweet", "Savory"),
    stringsAsFactors = FALSE),
  levelCol = "urgeType",
  levelFactorLevels = c("Drug", "Sweet", "Savory")
)
savoryOudHmmUrgePlot <- BuildHmmStateProbVsPredictorPlot(
  savoryOudHmmUrgePlotDat, "urgeType", "P(Savory Craving)",
  bquote(Urge[Moment]), c(-50, 50),
  list(list(x = 30, y = 0.10, label = "***"))
)

savoryOudHmmValuePlotDat <- BuildHmmStatePredictorPlotData(
  model = savoryOudHmmValueModel,
  predictorSpecs = data.frame(
    column = c("centValueHeroin", "centValueSweet", "centValueSavory"),
    label  = c("Drug", "Sweet", "Savory"),
    stringsAsFactors = FALSE),
  levelCol = "valueType",
  levelFactorLevels = c("Drug", "Sweet", "Savory")
)
savoryOudHmmValuePlot <- BuildHmmStateProbVsPredictorPlot(
  savoryOudHmmValuePlotDat, "valueType", "P(Savory Craving)",
  bquote(Value[Moment]), c(-20, 20),
  list(list(x = 15, y = 0.60, label = "***"))
)

savoryOudHmmUrgeValuePlot <- ggpubr::ggarrange(savoryOudHmmUrgePlot,
                                               savoryOudHmmValuePlot,
                                               common.legend = TRUE,
                                               legend = "top",
                                               nrow = 2, ncol = 1)
SaveFigure(savoryOudHmmUrgeValuePlot, "figure_s6",
           "figure_s6bc_urge_value_oud_savory_state_pr",
           width = 10, height = 16, formats = "eps")


savoryOudHmmCuePlotDat <- BuildHmmCuePlotData(savoryOudHmmCueModel)
savoryOudHmmMomentCuePlot <- BuildHmmMomentCuePlot(
  savoryOudHmmCuePlotDat, COLOR_SAVORY, "P(Savory Craving)",
  annotation = list(x = 0, y = 0.3, label = "**")
)
SaveFigure(savoryOudHmmMomentCuePlot, "figure_s6",
           "figure_s6d_moment_cues_oud_savory_state_pr",
           width = 10, height = 8, formats = "eps")

savoryOudHmmPersonCuePlot <- BuildHmmPersonCuePlot(
  savoryOudHmmCuePlotDat, COLOR_SAVORY, "P(Savory Craving)",
  ylabHjust = 0.70
)
SaveFigure(savoryOudHmmPersonCuePlot, "figure_s6",
           "figure_s6d_person_cues_oud_savory_state_pr",
           width = 15, height = 12, formats = "eps")

savoryOudHmmDrugUsePlot <- BuildHmmDrugUsePlot(
  savoryOudHmmDrugUseModel, COLOR_SAVORY, "P(Savory Craving)",
  c(-12, 0)
)
SaveFigure(savoryOudHmmDrugUsePlot, "figure_s6",
           "figure_s6e_use_oud_savory_state_pr",
           width = 10, height = 8, formats = "eps")


################################################################################
##                                                                            ##
##                  FIGURE S7: SAVORY HMM IN CONTROL                          ##
##                                                                            ##
################################################################################

savoryControlHmmUrgeDensityPlot <- BuildHmmEmissionDensityPlot(
  savoryControlHmmTwoState, "momentUrge", savoryControlHmmCravingState,
  COLOR_SAVORY,
  c(0, 0.21), seq(0, 0.3, 0.1),
  c(-20, 20), seq(-20, 20, 10),
  hideColorLegend = TRUE
)
SaveFigure(savoryControlHmmUrgeDensityPlot, "figure_s7",
           "figure_s7a1_urge_post_dens",
           width = 14, height = 8, formats = "eps")

savoryControlHmmValueDensityPlot <- BuildHmmEmissionDensityPlot(
  savoryControlHmmTwoState, "momentValue", savoryControlHmmCravingState,
  COLOR_SAVORY,
  c(0, 0.9), seq(0, 1.0, 0.2),
  c(-7.5, 10), seq(-10, 10, 2.5)
)
SaveFigure(savoryControlHmmValueDensityPlot, "figure_s7",
           "figure_s7a2_value_post_dens",
           width = 14, height = 8, formats = "eps")

savoryControlHmmUrgePlotDat <- BuildHmmStatePredictorPlotData(
  model = savoryControlHmmUrgeModel,
  predictorSpecs = data.frame(
    column = c("centPromptUrgeSweet", "centPromptUrgeSavory"),
    label  = c("Sweet", "Savory"),
    stringsAsFactors = FALSE),
  levelCol = "urgeType",
  levelFactorLevels = c("Sweet", "Savory")
)
savoryControlHmmUrgePlot <- BuildHmmStateProbVsPredictorPlot(
  savoryControlHmmUrgePlotDat, "urgeType", "P(Savory Craving)",
  bquote(Urge[Moment]), c(-50, 50),
  annotations = list(list(x = 15, y = 0.30, label = "*"),
                     list(x = 15, y = 0.05, label = "***")),
  colorPalette = c(COLOR_SWEET, COLOR_SAVORY),
  levelFactorLevels = c("Sweet", "Savory")
)

savoryControlHmmValuePlotDat <- BuildHmmStatePredictorPlotData(
  model = savoryControlHmmValueModel,
  predictorSpecs = data.frame(
    column = c("centValueSweet", "centValueSavory"),
    label  = c("Sweet", "Savory"),
    stringsAsFactors = FALSE),
  levelCol = "valueType",
  levelFactorLevels = c("Sweet", "Savory")
)
savoryControlHmmValuePlot <- BuildHmmStateProbVsPredictorPlot(
  savoryControlHmmValuePlotDat, "valueType", "P(Savory Craving)",
  bquote(Value[Moment]), c(-20, 20),
  annotations = NULL,
  colorPalette = c(COLOR_SWEET, COLOR_SAVORY),
  levelFactorLevels = c("Sweet", "Savory")
)

savoryControlHmmUrgeValuePlot <- ggpubr::ggarrange(savoryControlHmmUrgePlot,
                                                   savoryControlHmmValuePlot,
                                                   common.legend = TRUE,
                                                   legend = "top",
                                                   nrow = 2, ncol = 1)
SaveFigure(savoryControlHmmUrgeValuePlot, "figure_s7",
           "figure_s7bc_urge_value_control_savory_state_pr",
           width = 10, height = 16, formats = "eps")
