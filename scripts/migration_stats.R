# =====================================================================
# Scratch assay - migration rate by treatment
# BIS225 Key Concepts in Cell Biology - group poster
#
# The question is whether voltage-gated sodium channels (VGSCs, "Nav")
# help A2780-Rab25 ovarian cancer cells migrate. A cross was scratched
# into a confluent monolayer in each well, and the width of the gap was
# measured on each of the four arms of the cross at 0 hr and again at
# 4 hr. The faster the cells migrate, the more the gap closes.
#
# Four conditions, three wells each:
#   DMSO      - vehicle control. The drugs are dissolved in DMSO, which
#               can itself change how cells behave, so this is the
#               baseline the drugs are compared against
#   NSC23766  - Rac1 inhibitor, the positive control. Rac1 drives the
#               actin polymerisation that pushes lamellipodia forward,
#               so blocking it should slow migration if the assay works
#   PF 50 nM  - PF, a VGSC (Nav) blocker, at the suggested dose
#   PF 1 µM   - the same blocker at the maximum allowed dose
#
# What this script does:
#   1. Loads the arm-by-arm gap widths from the data folder
#   2. Works out how much the gap closed on each arm (0 hr - 4 hr)
#   3. Averages the four arms to ONE value per well, and turns it into
#      a leading-edge speed (µm per hour)
#   4. Prints the mean, SD and SE for each condition
#   5. Plots the condition means as bars, with each well as a point and
#      ±1 SE error bars, and saves the chart to the outputs folder
#   6. Tests for any difference between conditions with a one-way ANOVA
#   7. Checks the ANOVA's assumptions with diagnostic plots
#   8. Repeats the test with a Kruskal-Wallis test, which doesn't assume
#      normality
#   9. Writes the per-well table, the summary and both test results to
#      outputs/results.txt, so people without R have the exact numbers
#
# How to run it:
#   1. Open BIS225-scratch-migration.Rproj in RStudio
#   2. Open this script (scripts/migration_stats.R)
#   3. Click "Source" to run it all, or run it line by line with
#      Ctrl + Enter
# =====================================================================


# ---- 1. Load packages -----------------------------------------------

# The tidyverse includes everything this script needs
# (readr, dplyr, tidyr, ggplot2 and the %>% pipe).
# If you have never installed it, run this line once first:
# install.packages("tidyverse")
library(tidyverse)


# ---- 2. Load the data -----------------------------------------------

# One row per arm per timepoint: 12 wells x 4 arms x 2 timepoints = 96
# rows. width_um is the gap width in µm, measured in FIJI
arm_data <- read_csv("data/arm_measurements.csv",
                     show_col_types = FALSE)

glimpse(arm_data)


# ---- 3. Calculate gap closure for each arm --------------------------

# Put each arm's 0 hr and 4 hr widths side by side, so there is one row
# per arm
arm_closure <- arm_data %>%
  select(well_id, condition, arm, timepoint_hr, width_um) %>%
  pivot_wider(names_from = timepoint_hr,
              values_from = width_um,
              names_prefix = "width_") %>%
  rename(width_0hr = width_0, width_4hr = width_4) %>%
  # Closure = how much narrower the gap got over the 4 hours.
  # A positive value means the cells moved into the gap
  mutate(closure_um = width_0hr - width_4hr)

arm_closure


# ---- 4. Average the four arms to one value per well -----------------

# THIS IS THE CRITICAL STEP.
#
# The four arms of a cross are all in the same well: same cells, same
# drug, same handling. They are technical replicates, not independent
# ones. If one well happens to migrate fast, all four of its arms will
# look fast. Feeding all 12 arm values per condition into the ANOVA
# would treat them as 12 independent samples when there are really only
# 3 wells. That is pseudoreplication: it makes the sample size look
# bigger than it is, so the p-value comes out too small (statsbook
# chapter 17, "Independence and pseudoreplication").
#
# The drop-in session's slide on this (slide 14, "Beware of
# pseudoreplication") says: "Statistical analysis should only use one
# value from each well. But that one value can be an average of
# multiple measurements within the well."
#
# So the four arms are averaged first, giving one closure value per
# well. Measuring four arms was still worthwhile: the average is a more
# reliable estimate of that well than any single arm would be. It just
# doesn't add to n. From here on, n = 3 wells per condition.
#
# Leading-edge speed:
#   - the gap closes from BOTH sides, so each edge only travels half of
#     the closure: divide by 2
#   - the images were 4 hours apart: divide by 4
# which gives the speed of one wound edge in µm per hour
well_speeds <- arm_closure %>%
  group_by(well_id, condition) %>%
  summarise(mean_closure_um = mean(closure_um),
            n_arms = n(),
            .groups = "drop") %>%
  mutate(edge_um_h = mean_closure_um / 2 / 4)

print(well_speeds)

# Check: every well should have 4 arms, and every condition 3 wells
well_speeds %>%
  count(condition, name = "n_wells") %>%
  print()


# ---- 5. Set the labels ----------------------------------------------

# Make condition a factor so it plots in this order (control first, then
# the positive control, then PF from low to high dose) rather than
# alphabetically (statsbook chapter 15). Putting DMSO first also makes
# it the reference level in the model below
well_speeds <- well_speeds %>%
  mutate(condition = factor(condition,
                            levels = c("DMSO", "nsc23766", "pf_50nm", "pf_1um"),
                            labels = c("DMSO", "NSC23766", "PF 50 nM", "PF 1 µM")))


# ---- 6. Summary statistics ------------------------------------------

# Mean, standard deviation and standard error of the edge speed for
# each condition, using the 3 well values (statsbook chapter 15):
#   SE = SD / sqrt(n)
# The chart shows ±1 SE. SD describes how much the wells vary; SE
# describes how precisely we know the mean. With n = 3, SD is
# sqrt(3) = 1.73 times larger than SE, so say which one you are quoting
# (print() makes sure results show in the Console when you click Source)
speed_summary <- well_speeds %>%
  group_by(condition) %>%
  summarise(n = n(),
            mean_um_h = mean(edge_um_h),
            sd_um_h = sd(edge_um_h),
            se_um_h = sd(edge_um_h) / sqrt(n()))

print(speed_summary)


# ---- 7. Plot --------------------------------------------------------

# Okabe-Ito colour-blind friendly colours. DMSO is grey because it is
# the baseline; the two PF doses are a light and a dark blue because
# they are the same drug
condition_colours <- c("DMSO"     = "#999999",
                       "NSC23766" = "#E69F00",
                       "PF 50 nM" = "#56B4E9",
                       "PF 1 µM"  = "#0072B2")

speed_plot <- ggplot(well_speeds, aes(x = condition)) +
  # Pale bars show the mean speed for each condition
  geom_col(data = speed_summary,
           aes(y = mean_um_h, fill = condition),
           width = 0.7, alpha = 0.35) +
  # ±1 SE around each mean
  geom_errorbar(data = speed_summary,
                aes(ymin = mean_um_h - se_um_h, ymax = mean_um_h + se_um_h),
                width = 0.2, linewidth = 0.6, colour = "black") +
  # One point per well, on top of the bars, in a vertical line above
  # its condition
  geom_point(aes(y = edge_um_h, fill = condition),
             shape = 21, colour = "black", size = 3, stroke = 0.4) +
  # Bars start at zero; a little room above the tallest point
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = condition_colours) +
  # No x-axis title: the condition names say what each bar is
  labs(x = NULL,
       y = expression("Leading-edge speed (µm h"^-1*")")) +
  theme_classic(base_size = 18) +
  theme(legend.position = "none",
        axis.text = element_text(colour = "black"),
        # Faint horizontal lines to help read off speeds
        panel.grid.major.y = element_line(colour = "grey90"))

print(speed_plot)


# ---- 8. Save the chart ----------------------------------------------

dir.create("outputs", showWarnings = FALSE)

# PLACEHOLDER SIZE: change width and height to the exact size of the
# figure's space on the poster once the layout is fixed, so the text
# prints at the size set in theme_classic() above
ggsave("outputs/migration_plot.png", speed_plot,
       width = 16, height = 12, units = "cm", dpi = 300)


# ---- 9. One-way ANOVA ----------------------------------------------

# Null hypothesis: mean leading-edge speed is the same in all four
# conditions.
#
# One-way ANOVA is done in two steps (statsbook chapters 14 and 15):
#   1. fit the model with lm() - R sees that condition is a factor and
#      fits a model that lets the mean differ between conditions
#   2. use anova() on the model to get the F-test
# The data are the 12 well values (3 per condition), not the 48 arms
speed_model <- lm(edge_um_h ~ condition, data = well_speeds)

# Saved as speed_anova so it can also go in the results file (section 13)
speed_anova <- anova(speed_model)

print(speed_anova)

# Report it as in chapter 15: F, then degrees of freedom (condition
# first, then residuals), then p, e.g. "ANOVA: F = 1.8; d.f. = 3,8;
# p = 0.22". The residual d.f. should be 8 (12 wells - 4 conditions).
# If it is 44, the arms were not averaged and the test is
# pseudoreplicated


# ---- 10. Check the assumptions --------------------------------------

# ANOVA assumes the residuals (each well's distance from its condition
# mean) are normally distributed and have about the same spread in each
# condition (statsbook chapter 20). These are checked by eye with
# diagnostic plots, not with a test (chapter 21 explains why tests of
# these assumptions are not much use).
#
# Bear in mind there are only 12 residuals, and each condition's 3
# residuals add up to zero. With this few points, the plots can only
# reveal a really big problem. Small wobbles mean nothing.

# Residuals vs fitted values (statsbook chapter 20). In a one-way ANOVA
# the fitted values are just the 4 condition means, so the points form
# 4 vertical stripes. There is no linearity to check (chapter 21). What
# to look for is whether one stripe is much more spread out than the
# others, which would mean the constant-variance assumption is broken
diagnostics <- data.frame(Fitted = fitted(speed_model),
                          Resids = resid(speed_model))

resid_plot <- ggplot(diagnostics, aes(x = Fitted, y = Resids)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = 2) +
  xlab("Fitted values (condition means, µm/h)") + ylab("Residuals")

print(resid_plot)

# Normal probability plot, built with qqnorm() as in statsbook
# chapter 20:
#   1. take the residuals and standardise them (divide by their SD)
#   2. qqnorm() works out where each one would sit if the residuals
#      came from a normal distribution
# If the residuals are roughly normal, the points lie close to the
# dashed line with no systematic curve away from it
std_resids <- resid(speed_model)
std_resids <- std_resids / sd(std_resids)

all_resids <- qqnorm(std_resids, plot.it = FALSE)
all_resids <- as.data.frame(all_resids)

qq_plot <- ggplot(all_resids, aes(x = x, y = y)) +
  geom_point() +
  geom_qq_line(aes(sample = y), colour = "blue", linewidth = 1, linetype = 2) +
  xlab("Theoretical Value") + ylab("Standardised Residual")

print(qq_plot)


# ---- 11. Kruskal-Wallis test ----------------------------------------

# A check that the conclusion doesn't depend on the normality
# assumption. Kruskal-Wallis is the non-parametric version of one-way
# ANOVA (statsbook chapter 28). It works on the ranks of the 12 well
# speeds, not the values, so it doesn't assume normality. It does
# still assume the wells are independent, so it also uses the
# well averages, not the arms.
#
# If both tests agree (both not significant), the conclusion doesn't
# depend on whether the residuals are normal. The book reports the
# test statistic as H, e.g. "Kruskal-Wallis test: H = 3.8, d.f. = 3,
# p = 0.28"
speed_kruskal <- kruskal.test(edge_um_h ~ condition, data = well_speeds)

print(speed_kruskal)


# ---- 12. Why there is no post-hoc test ------------------------------

# A post-hoc multiple comparison test such as Tukey's HSD (statsbook
# chapter 16) asks WHICH means differ. It only makes sense once the
# global ANOVA test has found evidence that at least one does. The
# global test here is not significant, so there is no difference for a
# post-hoc test to locate. Running one anyway, and picking out
# whichever pair looks best, is a fishing exercise.
#
# The differences between the means can still be described from the
# chart and the summary table, as long as they are not presented as
# statistically significant.


# ---- 13. Write the results to a file --------------------------------

# Not everyone in the group runs R, and the figure caption needs exact
# values rather than ones copied off the Console. So the key results
# are written to outputs/results.txt, which git keeps (see .gitignore).
#
# The file is rewritten from scratch every time the script is sourced,
# and only once everything above has run without an error, so it
# always matches the current data and code.
# Don't edit it by hand: change the script and rerun it instead.

# One row per well, in well order, so it can be checked against the
# spreadsheet row by row. Rounded to 2 decimal places, and turned into
# a plain data frame so every row and digit prints (a tibble would cut
# the numbers to 3 significant figures)
well_table <- well_speeds %>%
  arrange(well_id) %>%
  transmute(well_id,
            condition,
            n_arms,
            mean_closure_um = round(mean_closure_um, 2),
            edge_um_h = round(edge_um_h, 2)) %>%
  as.data.frame()

summary_table <- speed_summary %>%
  mutate(across(c(mean_um_h, sd_um_h, se_um_h), ~ round(.x, 2))) %>%
  as.data.frame()

# capture.output() saves whatever would have been printed to the
# Console into the file
capture.output(
  cat("Scratch assay results\n",
      "Written by scripts/migration_stats.R - rerun it to update this file.\n",
      "Don't edit by hand.\n\n", sep = ""),

  cat("1. Per well: mean closure of the 4 arms (0 hr - 4 hr, µm) and\n",
      "   leading-edge speed (closure / 2 / 4 hr, µm per hour)\n\n", sep = ""),
  print(well_table, row.names = FALSE),

  cat("\n2. Per condition, n = 3 wells each (speeds in µm per hour)\n",
      "   The figure's error bars are ±1 SE\n\n", sep = ""),
  print(summary_table, row.names = FALSE),

  cat("\n3. One-way ANOVA on the 12 well speeds\n"),
  print(speed_anova),

  cat("\n4. Kruskal-Wallis check (reported as H in the statsbook)\n"),
  print(speed_kruskal),

  file = "outputs/results.txt"
)
