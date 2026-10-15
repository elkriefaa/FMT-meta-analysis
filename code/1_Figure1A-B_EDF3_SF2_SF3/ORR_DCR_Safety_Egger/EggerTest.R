# ============================================================================
# FUNNEL PLOTS + EGGER'S TEST
# ============================================================================

library(readxl)
library(meta)
library(ggplot2)
library(ggrepel)

# 1. Select Excel file & output directory
# set your directory
file_path <- "ORR_DCR_Safety_Eggerxlsx.xlsx"
output_dir <- "."

# 2. Helper functions
normalize_column_names <- function(x) {
  x <- trimws(x)
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  x
}

read_meta_sheet <- function(sheet_name) {
  dat <- read_excel(file_path, sheet = sheet_name)
  names(dat) <- normalize_column_names(names(dat))
  
  dat$study  <- as.character(dat$study)
  dat$events <- suppressWarnings(as.numeric(dat$events))
  dat$total  <- suppressWarnings(as.numeric(dat$total))
  
  dat <- dat[!is.na(dat$study) & !is.na(dat$events) & !is.na(dat$total) & dat$total > 0, ]
  dat <- dat[trimws(dat$study) != "", ]
  rownames(dat) <- NULL
  
  cat(sheet_name, ":", nrow(dat), "studies/cohorts included\n")
  return(dat)
}

# 3. Import data
ORR_data    <- read_meta_sheet("ORR-Pooled")
DCR_data    <- read_meta_sheet("DCR-Pooled")
Safety_data <- read_meta_sheet("Safety")

# 4. Meta-analysis function
make_meta <- function(dat) {
  metaprop(
    event            = dat$events,
    n                = dat$total,
    studlab          = dat$study,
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
    pscale           = 100,
    keepdata         = TRUE
  )
}

meta_ORR    <- make_meta(ORR_data)
meta_DCR    <- make_meta(DCR_data)
meta_Safety <- make_meta(Safety_data)

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}

# 5. Funnel plot + Egger test plotting function
make_funnel_plot <- function(meta_object, title, filename) {
  # Egger's test
  if (meta_object$k >= 10) {
    egger <- metabias(meta_object, method.bias = "Egger", k.min = 10)
    egger_text <- paste0(
      "Egger's test: t = ", sprintf("%.2f", as.numeric(egger$statistic)),
      ", df = ", as.numeric(egger$df),
      ", p = ", format_p(egger$pval),
      "; k = ", meta_object$k
    )
  } else {
    egger <- NULL
    egger_text <- paste0("Egger's test not performed (k = ", meta_object$k, "; fewer than 10 studies)")
  }
  
  # Data for funnel plot
  plot_data <- data.frame(
    Study = meta_object$studlab,
    TE    = meta_object$TE,
    SE    = meta_object$seTE
  )
  plot_data <- plot_data[is.finite(plot_data$TE) & is.finite(plot_data$SE), ]
  
  pooled_TE <- meta_object$TE.random
  max_se <- max(plot_data$SE, na.rm = TRUE)
  
  funnel_data <- data.frame(
    SE = seq(from = 0, to = max_se * 1.08, length.out = 500)
  )
  funnel_data$lower <- pooled_TE - qnorm(0.975) * funnel_data$SE
  funnel_data$upper <- pooled_TE + qnorm(0.975) * funnel_data$SE
  
  # X-axis scale (proportions on logit scale)
  proportion_breaks <- c(0.01, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95, 0.99)
  logit_breaks <- qlogis(proportion_breaks)
  proportion_labels <- paste0(proportion_breaks * 100, "%")
  
  # Build plot
  p <- ggplot(plot_data, aes(x = TE, y = SE)) +
    geom_line(data = funnel_data, aes(x = lower, y = SE), inherit.aes = FALSE, linewidth = 0.55, linetype = "dashed") +
    geom_line(data = funnel_data, aes(x = upper, y = SE), inherit.aes = FALSE, linewidth = 0.55, linetype = "dashed") +
    geom_vline(xintercept = pooled_TE, linewidth = 0.65, linetype = "solid") +
    geom_point(shape = 21, size = 3.2, stroke = 0.7, fill = "white") +
    geom_text_repel(
      aes(label = Study),
      size = 3.15,
      box.padding = 0.8,
      point.padding = 0.55,
      force = 3,
      force_pull = 0.5,
      max.overlaps = Inf,
      max.time = 10,
      max.iter = 100000,
      min.segment.length = 0,
      segment.size = 0.30,
      segment.alpha = 0.7,
      seed = 1234,
      direction = "both"
    ) +
    scale_x_continuous(breaks = logit_breaks, labels = proportion_labels, expand = expansion(mult = c(0.10, 0.10))) +
    scale_y_reverse(expand = expansion(mult = c(0.06, 0.10))) +
    labs(
      title = title,
      subtitle = egger_text,
      x = "Proportion",
      y = "Standard error"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14, margin = margin(b = 4)),
      plot.subtitle = element_text(hjust = 0.5, face = "plain", size = 10.5, margin = margin(b = 16)),
      axis.title.x = element_text(size = 12, margin = margin(t = 8)),
      axis.title.y = element_text(size = 12, margin = margin(r = 8)),
      axis.text = element_text(size = 10),
      plot.margin = margin(t = 15, r = 45, b = 20, l = 45)
    ) +
    coord_cartesian(clip = "off")
  
  # Save plot
  ggsave(
    filename = file.path(output_dir, filename),
    plot = p,
    width = 9,
    height = 8,
    units = "in",
    device = "pdf"
  )
  print(p)
  
  return(invisible(list(plot = p, egger = egger)))
}

# 6. Run analyses and save plots
result_ORR    <- make_funnel_plot(meta_ORR, "Objective response rate", "Funnel_ORR_Egger.pdf")
result_DCR    <- make_funnel_plot(meta_DCR, "Disease control rate", "Funnel_DCR_Egger.pdf")
result_Safety <- make_funnel_plot(meta_Safety, "Grade ≥3 treatment-related adverse events", "Funnel_Safety_Egger.pdf")