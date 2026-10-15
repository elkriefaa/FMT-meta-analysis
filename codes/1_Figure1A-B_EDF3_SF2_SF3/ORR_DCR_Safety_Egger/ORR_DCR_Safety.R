# ============================================================================
# META-ANALYSIS OF SINGLE-ARM PROPORTIONS 
#
# Input: Excel workbook "ORR_DCR_Safety_Eggerxlsx.xlsx"
# Required sheets:
#   - ORR-Pooled
#   - DCR-Pooled
#   - Safety
#
# Required columns in each sheet:
#   - study
#   - events
#   - total
#   - treatment_setting
#   - regimen-category
#
# Methodological choices:
#   - Pooling function: metaprop()
#   - Random-effects model (Primary): Generalized Linear Mixed Model (GLMM) 
#     using exact binomial likelihoods.
#   - Common-effect model (Sensitivity): Fixed-effect logistic regression model.
#   - Between-study variance estimator (tau^2): Maximum Likelihood (ML).
#   - Confidence Intervals: Clopper-Pearson exact method.
#
# Outputs generated:
#   1. ORR_by_treatment_setting.pdf
#   2. DCR_by_treatment_setting.pdf
#   3. Safety_pooled_primary.pdf
#   4. Safety_by_regimen_group_exploratory.pdf
#   5. ORR_all_cohorts_exploratory.pdf
#   6. DCR_all_cohorts_exploratory.pdf
#   7. Meta_analysis_summary.csv
#   8. Subgroup_tests_results.csv
# ============================================================================

# ----------------------------------------------------------------------------
# 0) Packages
# ----------------------------------------------------------------------------

library(readxl)
library(meta)
library(gridExtra)

# ----------------------------------------------------------------------------
# 1) Select the Excel workbook and output folder
# ----------------------------------------------------------------------------
# set your directory
file_path <- "ORR_DCR_Safety_Eggerxlsx.xlsx"
output_dir <- "."

# ----------------------------------------------------------------------------
# 2) General settings
# ----------------------------------------------------------------------------
# Explicit settings are used to ensure reproducibility and to avoid relying on
# package defaults that may change between versions.
meta_settings <- list(
  sm               = "PLOGIT",
  method = "GLMM",
  method.tau = "ML",
  method.random.ci = "classic",
  method.ci        = "CP",
  incr             = 0.5,
  method.incr      = "only0",
  common           = TRUE,
  random           = TRUE,
  prediction       = FALSE,
  backtransf       = TRUE,
  pscale           = 100
)

# Order used in the efficacy and safety treatment-setting figures
treatment_levels <- c(
  "First-line",
  "ICI-refractory"
)

# Binary regimen grouping used only for the exploratory safety analysis.
# The second category deliberately includes heterogeneous combination or mixed
# regimens and must therefore be interpreted as exploratory.
regimen_group_levels <- c(
  "ICI monotherapy",
  "Combination or mixed ICI-based regimen"
)

# ----------------------------------------------------------------------------
# 3) Utility functions
# ----------------------------------------------------------------------------
normalize_column_names <- function(x) {
  x <- trimws(x)
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  x
}

format_p_value <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) return("<0.0001")
  formatC(p, format = "f", digits = 4)
}

safe_numeric <- function(x) {
  if (is.null(x) || length(x) == 0) return(NA_real_)
  as.numeric(x)
}

backtransform_percent <- function(x) {
  ifelse(is.na(x), NA_real_, plogis(x) * 100)
}

clean_regimen_category <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\s+", " ", x)

  # Harmonise labels found in the current workbook
  x[tolower(x) == "mixed ici-based"] <- "Mixed ICI-based regimens"
  x[tolower(x) == "mixed ici-based regimen"] <- "Mixed ICI-based regimens"
  x[tolower(x) == "mixed ici-based regimens"] <- "Mixed ICI-based regimens"

  x[tolower(x) %in% c(
    "dual ici/ chemotherapy",
    "dual ici/chemotherapy",
    "dual ici + chemotherapy"
  )] <- "Dual ICI + chemotherapy"

  x[tolower(x) == "ici monotherapy"] <- "ICI monotherapy"
  x[tolower(x) == "dual ici"] <- "Dual ICI"
  x[tolower(x) == "ici + chemotherapy"] <- "ICI + chemotherapy"
  x[tolower(x) == "ici + targeted/antiangiogenic therapy"] <-
    "ICI + targeted/antiangiogenic therapy"

  x
}

create_regimen_group <- function(regimen_category) {
  out <- rep(NA_character_, length(regimen_category))

  out[regimen_category == "ICI monotherapy"] <- "ICI monotherapy"

  combination_or_mixed <- c(
    "Dual ICI",
    "ICI + chemotherapy",
    "ICI + targeted/antiangiogenic therapy",
    "Dual ICI + chemotherapy",
    "Mixed ICI-based regimens"
  )

  out[regimen_category %in% combination_or_mixed] <-
    "Combination or mixed ICI-based regimen"

  factor(out, levels = regimen_group_levels)
}

clean_meta_sheet <- function(sheet_name) {
  dat <- read_excel(
    path = file_path,
    sheet = sheet_name
  )

  names(dat) <- normalize_column_names(names(dat))

  required_cols <- c(
    "study",
    "events",
    "total",
    "treatment_setting",
    "regimen_category"
  )

  

  # Remove fully empty rows and retain only the variables used in the analysis
  dat <- dat[, required_cols, drop = FALSE]
  dat <- dat[!is.na(dat$study), , drop = FALSE]

  dat$study  <- trimws(as.character(dat$study))
  dat$events <- suppressWarnings(as.numeric(dat$events))
  dat$total  <- suppressWarnings(as.numeric(dat$total))

  

  # Standardise treatment-setting labels
  setting_raw <- tolower(trimws(as.character(dat$treatment_setting)))

  dat$treatment_setting <- ifelse(
    grepl("first", setting_raw),
    "First-line",
    ifelse(
      grepl("refractory|second", setting_raw),
      "ICI-refractory",
      NA_character_
    )
  )

  

  dat$treatment_setting <- factor(
    dat$treatment_setting,
    levels = treatment_levels
  )

  # Standardise the detailed regimen labels, then generate a binary exploratory
  # grouping for safety.
  dat$regimen_category <- clean_regimen_category(dat$regimen_category)
  dat$regimen_group <- create_regimen_group(dat$regimen_category)

  # Independent check of the proportion column, when present
  dat$calculated_proportion <- dat$events / dat$total


  dat
}

fit_metaprop <- function(
  dat,
  subgroup_variable = NULL,
  subgroup_label = NULL,
  show_overall = TRUE,
  analysis_title = NULL
) {
  if (is.null(subgroup_variable)) {
    m <- metaprop(
      event            = dat$events,
      n                = dat$total,
      studlab          = dat$study,
      sm               = meta_settings$sm,
      method           = meta_settings$method,
      method.tau       = meta_settings$method.tau,
      method.random.ci = meta_settings$method.random.ci,
      method.ci        = meta_settings$method.ci,
      incr             = meta_settings$incr,
      method.incr      = meta_settings$method.incr,
      common           = meta_settings$common,
      random           = meta_settings$random,
      prediction       = meta_settings$prediction,
      backtransf       = meta_settings$backtransf,
      pscale           = meta_settings$pscale,
      text.random      = "Random-effects model (primary analysis)",
      text.common      = "Common-effect model (sensitivity analysis)",
      title            = analysis_title,
      keepdata         = TRUE
    )
  } else {

    m <- metaprop(
      event               = dat$events,
      n                   = dat$total,
      studlab             = dat$study,
      sm                  = meta_settings$sm,
      method              = meta_settings$method,
      method.tau          = meta_settings$method.tau,
      method.random.ci    = meta_settings$method.random.ci,
      method.ci           = meta_settings$method.ci,
      incr                = meta_settings$incr,
      method.incr         = meta_settings$method.incr,
      common              = meta_settings$common,
      random              = meta_settings$random,
      prediction          = meta_settings$prediction,
      backtransf          = meta_settings$backtransf,
      pscale              = meta_settings$pscale,
      subgroup            = dat[[subgroup_variable]],
      subgroup.name       = subgroup_label,
      print.subgroup.name = FALSE,
      test.subgroup       = TRUE,
      tau.common          = FALSE,
      overall             = show_overall,
      overall.hetstat     = show_overall,
      text.random         = "Random-effects model (primary analysis)",
      text.common         = "Common-effect model (sensitivity analysis)",
      title               = analysis_title,
      keepdata            = TRUE
    )
  }

  m
}

# ----------------------------------------------------------------------------
# Forest-plot graphical settings shared by all figures
# ----------------------------------------------------------------------------
forest_graphical_arguments <- function(x_axis_label) {
  list(
    common = TRUE,
    random = TRUE,
    overall = TRUE,

    text.random = "Random-effects model (primary analysis)",
    text.common = "Common-effect model (sensitivity analysis)",
    text.random.w = "Random-effects model (primary analysis)",
    text.common.w = "Common-effect model (sensitivity analysis)",

    leftcols = c("studlab", "event", "n"),
    leftlabs = c("Study", "Events", "Total"),
    rightcols = c("effect", "ci"),
    rightlabs = c("Proportion", "95% CI"),

    # Force the full percentage scale. Without explicit xlim / at values,
    # forest.meta chooses ticks automatically and can stop at 80.
    xlim = c(0, 100),
    at = seq(0, 100, by = 20),
    xlab = x_axis_label,
    smlab = "",

    digits = 1,
    digits.stat = 2,
    digits.pval = 4,
    digits.pval.Q = 4,

    print.I2 = TRUE,
    print.tau2 = TRUE,
    print.Q = TRUE,
    print.pval.Q = TRUE,

    fontsize = 9,
    fs.heading = 9,
    fs.study = 8.5,
    fs.study.labels = 8.5,
    fs.common = 8.5,
    fs.random = 8.5,
    fs.common.labels = 8.5,
    fs.random.labels = 8.5,
    fs.hetstat = 8,

    col.study = "black",
    col.square = "black",
    col.square.lines = "black",
    col.diamond.common = "grey70",
    col.diamond.random = "grey25",
    col.diamond.lines.common = "black",
    col.diamond.lines.random = "black",
    col.label.left = "black",
    col.label.right = "black",

    squaresize = 0.8,
    weight.study = "common",
    lwd.diamond = 1,
    header.line = "below",
    colgap = "4mm",
    plotwidth = "72mm",

    # Extra rows separate heterogeneity information from the x-axis.
    addrows.below.overall = 2,
    new = TRUE
  )
}

# ----------------------------------------------------------------------------
# Standard one-panel PDF used for pooled analyses
# ----------------------------------------------------------------------------
save_forest_pdf <- function(
  m,
  filename,
  x_axis_label,
  n_studies,
  show_overall = TRUE
) {
  pdf_height <- max(7.0, 0.43 * n_studies + 4.8)
  pdf_path <- file.path(output_dir, filename)

  grDevices::pdf(
    file = pdf_path,
    width = 12,
    height = pdf_height,
    onefile = FALSE,
    useDingbats = FALSE,
    bg = "white"
  )

  on.exit(grDevices::dev.off(), add = TRUE)

  args <- forest_graphical_arguments(x_axis_label)
  args$overall <- show_overall
  args$overall.hetstat <- show_overall

  do.call(forest, c(list(x = m), args))

  invisible(pdf_path)
}

# ----------------------------------------------------------------------------
# Capture one independent subgroup forest plot as a grid grob.
# Each subgroup therefore has its own 0-100 x-axis directly below it.
# ----------------------------------------------------------------------------
create_single_subgroup_grob <- function(
  dat,
  subgroup_title,
  x_axis_label
) {
  m_group <- fit_metaprop(
    dat = dat,
    subgroup_variable = NULL,
    show_overall = TRUE,
    analysis_title = subgroup_title
  )

  panel_height <- max(5.2, 0.47 * nrow(dat) + 4.0)

  plot_grob <- grid::grid.grabExpr(
    {
      args <- forest_graphical_arguments(x_axis_label)
      args$overall <- TRUE
      args$overall.hetstat <- TRUE
      args$addrows.below.overall <- 2
      do.call(forest, c(list(x = m_group), args))
    },
    wrap = TRUE,
    width = 12,
    height = panel_height
  )

  title_grob <- grid::textGrob(
    subgroup_title,
    x = grid::unit(0, "npc"),
    hjust = 0,
    gp = grid::gpar(fontface = "bold", fontsize = 11)
  )

  panel_grob <- gridExtra::arrangeGrob(
    title_grob,
    plot_grob,
    ncol = 1,
    heights = grid::unit.c(
      grid::unit(7, "mm"),
      grid::unit(1, "null")
    ),
    padding = grid::unit(1, "mm")
  )

  list(
    model = m_group,
    grob = panel_grob,
    weight = nrow(dat) + 7
  )
}

# ----------------------------------------------------------------------------
# Two-panel subgroup PDF.
# The formal subgroup test is calculated from the original subgroup model and
# printed in a dedicated footer, below both axes, so no text overlaps the plot.
# ----------------------------------------------------------------------------
save_stacked_subgroup_pdf <- function(
  subgroup_model,
  dat,
  subgroup_variable,
  subgroup_levels,
  filename,
  x_axis_label
) {

  

  panels <- lapply(
    subgroup_levels,
    function(level) {
      dat_group <- dat[
        as.character(dat[[subgroup_variable]]) == level,
        ,
        drop = FALSE
      ]

      create_single_subgroup_grob(
        dat = dat_group,
        subgroup_title = level,
        x_axis_label = x_axis_label
      )
    }
  )

  p_random <- safe_numeric(subgroup_model$pval.Q.b.random)
  p_text <- if (is.na(p_random)) {
    "NA"
  } else if (p_random < 0.0001) {
    "< 0.0001"
  } else {
    paste0("= ", formatC(p_random, format = "f", digits = 4))
  }

  footer_text <- paste0(
    "Test for subgroup differences (random-effects model): Q = ",
    formatC(
      safe_numeric(subgroup_model$Q.b.random),
      format = "f",
      digits = 2
    ),
    ", df = ",
    safe_numeric(subgroup_model$df.Q.b.random),
    " (p ", p_text, ")"
  )

  footer_grob <- grid::textGrob(
    footer_text,
    x = grid::unit(0, "npc"),
    hjust = 0,
    gp = grid::gpar(fontsize = 9, fontface = "bold")
  )

  combined_grob <- gridExtra::arrangeGrob(
    grobs = c(
      lapply(panels, `[[`, "grob"),
      list(footer_grob)
    ),
    ncol = 1,
    heights = c(
      vapply(panels, `[[`, numeric(1), "weight"),
      1.3
    ),
    padding = grid::unit(2, "mm")
  )

  n_studies <- nrow(dat)
  pdf_height <- max(12.5, 0.48 * n_studies + 8.5)
  pdf_path <- file.path(output_dir, filename)

  grDevices::pdf(
    file = pdf_path,
    width = 12,
    height = pdf_height,
    onefile = FALSE,
    useDingbats = FALSE,
    bg = "white"
  )

  grid::grid.newpage()
  grid::grid.draw(combined_grob)
  grDevices::dev.off()

  invisible(pdf_path)
}

extract_overall_results <- function(m, outcome, analysis_name, dat) {
  data.frame(
    outcome = outcome,
    analysis = analysis_name,
    subgroup = "All cohorts",
    model = c(
      "Random-effects (primary)",
      "Common-effect (sensitivity)"
    ),
    n_studies = rep(nrow(dat), 2),
    n_patients = rep(sum(dat$total), 2),
    estimate_percent = c(
      backtransform_percent(safe_numeric(m$TE.random)),
      backtransform_percent(safe_numeric(m$TE.common))
    ),
    lower_95_percent = c(
      backtransform_percent(safe_numeric(m$lower.random)),
      backtransform_percent(safe_numeric(m$lower.common))
    ),
    upper_95_percent = c(
      backtransform_percent(safe_numeric(m$upper.random)),
      backtransform_percent(safe_numeric(m$upper.common))
    ),
    I2_percent = rep(safe_numeric(m$I2) * 100, 2),
    tau2_logit_scale = rep(safe_numeric(m$tau2), 2),
    Q_heterogeneity = rep(safe_numeric(m$Q), 2),
    p_heterogeneity = rep(safe_numeric(m$pval.Q), 2),
    stringsAsFactors = FALSE
  )
}

extract_subgroup_results <- function(
  m,
  outcome,
  analysis_name,
  dat,
  subgroup_variable
) {
  subgroup_levels <- as.character(m$subgroup.levels)

  n_patients_by_group <- vapply(
    subgroup_levels,
    function(level) {
      sum(dat$total[as.character(dat[[subgroup_variable]]) == level])
    },
    numeric(1)
  )

  random_rows <- data.frame(
    outcome = outcome,
    analysis = analysis_name,
    subgroup = subgroup_levels,
    model = "Random-effects (primary)",
    n_studies = as.numeric(m$k.w),
    n_patients = as.numeric(n_patients_by_group),
    estimate_percent = backtransform_percent(as.numeric(m$TE.random.w)),
    lower_95_percent = backtransform_percent(as.numeric(m$lower.random.w)),
    upper_95_percent = backtransform_percent(as.numeric(m$upper.random.w)),
    I2_percent = as.numeric(m$I2.w) * 100,
    tau2_logit_scale = as.numeric(m$tau2.w),
    Q_heterogeneity = as.numeric(m$Q.w),
    p_heterogeneity = as.numeric(m$pval.Q.w),
    stringsAsFactors = FALSE
  )

  common_rows <- data.frame(
    outcome = outcome,
    analysis = analysis_name,
    subgroup = subgroup_levels,
    model = "Common-effect (sensitivity)",
    n_studies = as.numeric(m$k.w),
    n_patients = as.numeric(n_patients_by_group),
    estimate_percent = backtransform_percent(as.numeric(m$TE.common.w)),
    lower_95_percent = backtransform_percent(as.numeric(m$lower.common.w)),
    upper_95_percent = backtransform_percent(as.numeric(m$upper.common.w)),
    I2_percent = as.numeric(m$I2.w) * 100,
    tau2_logit_scale = as.numeric(m$tau2.w),
    Q_heterogeneity = as.numeric(m$Q.w),
    p_heterogeneity = as.numeric(m$pval.Q.w),
    stringsAsFactors = FALSE
  )

  rbind(random_rows, common_rows)
}

extract_subgroup_test <- function(
  m,
  outcome,
  subgroup_variable,
  analysis_status
) {
  data.frame(
    outcome = rep(outcome, 2),
    subgroup_variable = rep(subgroup_variable, 2),
    analysis_status = rep(analysis_status, 2),
    model = c(
      "Random-effects (primary)",
      "Common-effect (sensitivity)"
    ),
    Q_between = c(
      safe_numeric(m$Q.b.random),
      safe_numeric(m$Q.b.common)
    ),
    df = c(
      safe_numeric(m$df.Q.b.random),
      safe_numeric(m$df.Q.b.common)
    ),
    p_value = c(
      safe_numeric(m$pval.Q.b.random),
      safe_numeric(m$pval.Q.b.common)
    ),
    stringsAsFactors = FALSE
  )
}

# ----------------------------------------------------------------------------
# 4) Check workbook sheets and import the three source sheets
# ----------------------------------------------------------------------------


orr_data <- clean_meta_sheet("ORR-Pooled")
dcr_data <- clean_meta_sheet("DCR-Pooled")
safety_data <- clean_meta_sheet("Safety")

# Save the exact cleaned data used by R for auditability
# write.csv(
#   orr_data,
#   file.path(output_dir, "Cleaned_ORR_data_used.csv"),
#   row.names = FALSE,
#   na = ""
# )
# write.csv(
#   dcr_data,
#   file.path(output_dir, "Cleaned_DCR_data_used.csv"),
#   row.names = FALSE,
#   na = ""
# )
# write.csv(
#   safety_data,
#   file.path(output_dir, "Cleaned_Safety_data_used.csv"),
#   row.names = FALSE,
#   na = ""
# )

# ----------------------------------------------------------------------------
# 5) Fit all requested models
# ----------------------------------------------------------------------------
models <- list()

# Main efficacy presentation: treatment-setting-specific results
models$ORR_by_treatment_setting <- fit_metaprop(
  dat = orr_data,
  subgroup_variable = "treatment_setting",
  subgroup_label = "Treatment setting",
  show_overall = FALSE,
  analysis_title = "Objective response rate by treatment setting"
)

models$DCR_by_treatment_setting <- fit_metaprop(
  dat = dcr_data,
  subgroup_variable = "treatment_setting",
  subgroup_label = "Treatment setting",
  show_overall = FALSE,
  analysis_title = "Disease control rate by treatment setting"
)

# Safety primary analysis: all cohorts pooled
models$Safety_pooled <- fit_metaprop(
  dat = safety_data,
  subgroup_variable = NULL,
  show_overall = TRUE,
  analysis_title = "Grade >=3 treatment-related adverse events"
)

# Exploratory safety subgroup analyses

safety_regimen_data <- safety_data[
  !is.na(safety_data$regimen_group),
  ,
  drop = FALSE
]

models$Safety_by_regimen_group <- fit_metaprop(
  dat = safety_regimen_data,
  subgroup_variable = "regimen_group",
  subgroup_label = "ICI regimen group",
  show_overall = FALSE,
  analysis_title = "Safety by ICI regimen group — exploratory"
)

# Exploratory overall efficacy summaries retained for transparency
models$ORR_all_cohorts <- fit_metaprop(
  dat = orr_data,
  subgroup_variable = NULL,
  show_overall = TRUE,
  analysis_title = "Objective response rate — all cohorts (exploratory)"
)

models$DCR_all_cohorts <- fit_metaprop(
  dat = dcr_data,
  subgroup_variable = NULL,
  show_overall = TRUE,
  analysis_title = "Disease control rate — all cohorts (exploratory)"
)

# ----------------------------------------------------------------------------
# 6) Generate all seven PDF forest plots
# ----------------------------------------------------------------------------
# Subgroup figures are now composed of independent stacked panels. Each panel
# has its own axis from 0 to 100 and its own x-axis label.
save_stacked_subgroup_pdf(
  subgroup_model = models$ORR_by_treatment_setting,
  dat = orr_data,
  subgroup_variable = "treatment_setting",
  subgroup_levels = treatment_levels,
  filename = "ORR_by_treatment_setting.pdf",
  x_axis_label = "Objective response rate (%)"
)

save_stacked_subgroup_pdf(
  subgroup_model = models$DCR_by_treatment_setting,
  dat = dcr_data,
  subgroup_variable = "treatment_setting",
  subgroup_levels = treatment_levels,
  filename = "DCR_by_treatment_setting.pdf",
  x_axis_label = "Disease control rate (%)"
)

save_forest_pdf(
  m = models$Safety_pooled,
  filename = "Safety_pooled_primary.pdf",
  x_axis_label = "Grade >=3 treatment-related adverse events (%)",
  n_studies = nrow(safety_data),
  show_overall = TRUE
)


save_stacked_subgroup_pdf(
  subgroup_model = models$Safety_by_regimen_group,
  dat = safety_regimen_data,
  subgroup_variable = "regimen_group",
  subgroup_levels = regimen_group_levels,
  filename = "Safety_by_regimen_group_exploratory.pdf",
  x_axis_label = "Grade >=3 treatment-related adverse events (%)"
)

save_forest_pdf(
  m = models$ORR_all_cohorts,
  filename = "ORR_all_cohorts_exploratory.pdf",
  x_axis_label = "Objective response rate (%)",
  n_studies = nrow(orr_data),
  show_overall = TRUE
)

save_forest_pdf(
  m = models$DCR_all_cohorts,
  filename = "DCR_all_cohorts_exploratory.pdf",
  x_axis_label = "Disease control rate (%)",
  n_studies = nrow(dcr_data),
  show_overall = TRUE
)

# ----------------------------------------------------------------------------
# 7) Extract pooled estimates and subgroup-specific estimates
# ----------------------------------------------------------------------------
summary_results <- rbind(
  extract_subgroup_results(
    models$ORR_by_treatment_setting,
    outcome = "ORR",
    analysis_name = "By treatment setting",
    dat = orr_data,
    subgroup_variable = "treatment_setting"
  ),
  extract_subgroup_results(
    models$DCR_by_treatment_setting,
    outcome = "DCR",
    analysis_name = "By treatment setting",
    dat = dcr_data,
    subgroup_variable = "treatment_setting"
  ),
  extract_overall_results(
    models$Safety_pooled,
    outcome = "Safety",
    analysis_name = "All cohorts — primary",
    dat = safety_data
  ),
  extract_subgroup_results(
    models$Safety_by_regimen_group,
    outcome = "Safety",
    analysis_name = "By ICI regimen group — exploratory",
    dat = safety_regimen_data,
    subgroup_variable = "regimen_group"
  ),
  extract_overall_results(
    models$ORR_all_cohorts,
    outcome = "ORR",
    analysis_name = "All cohorts — exploratory",
    dat = orr_data
  ),
  extract_overall_results(
    models$DCR_all_cohorts,
    outcome = "DCR",
    analysis_name = "All cohorts — exploratory",
    dat = dcr_data
  )
)

# Round only for the exported table; calculations remain unrounded in objects.
numeric_columns_to_round <- c(
  "estimate_percent",
  "lower_95_percent",
  "upper_95_percent",
  "I2_percent",
  "tau2_logit_scale",
  "Q_heterogeneity",
  "p_heterogeneity"
)

for (column_name in numeric_columns_to_round) {
  summary_results[[column_name]] <- round(
    summary_results[[column_name]],
    digits = if (column_name == "p_heterogeneity") 6 else 4
  )
}

# write.csv(
#   summary_results,
#   file.path(output_dir, "Meta_analysis_summary.csv"),
#   row.names = FALSE,
#   na = ""
# )

# ----------------------------------------------------------------------------
# 8) Extract and export the formal tests for subgroup differences
# ----------------------------------------------------------------------------
subgroup_tests <- rbind(
  extract_subgroup_test(
    models$ORR_by_treatment_setting,
    outcome = "ORR",
    subgroup_variable = "Treatment setting",
    analysis_status = "Main outcome presentation"
  ),
  extract_subgroup_test(
    models$DCR_by_treatment_setting,
    outcome = "DCR",
    subgroup_variable = "Treatment setting",
    analysis_status = "Main outcome presentation"
  ),
  extract_subgroup_test(
    models$Safety_by_regimen_group,
    outcome = "Safety",
    subgroup_variable = "ICI monotherapy versus combination/mixed regimen",
    analysis_status = "Exploratory"
  )
)

subgroup_tests$Q_between <- round(subgroup_tests$Q_between, 4)
subgroup_tests$df <- round(subgroup_tests$df, 0)
subgroup_tests$p_value <- round(subgroup_tests$p_value, 8)

# write.csv(
#   subgroup_tests,
#   file.path(output_dir, "Subgroup_tests_results.csv"),
#   row.names = FALSE,
#   na = ""
# )