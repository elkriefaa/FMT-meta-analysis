library(readxl)
library(dplyr)
library(lme4)
library(lmerTest)
library(ggplot2)
library(cowplot)

# File paths
# set your directory
metadata_file <- "metadata.xlsx"

# 1. Load data
md <- read_excel(metadata_file, sheet = "metadata")
pt <- read_excel(metadata_file, sheet = "patient_level")

# 2. Preprocess patient data
pt_sel <- pt %>%
  dplyr::select(subject_id = Patient, Age, Sex, BMI)

# 3. Merge and preprocess metadata
df_pre_global <- md %>% filter(grepl("pre-FMT", group)) %>%
  dplyr::select(subject_id, Pre_FMT_Richness = observed) %>%
  distinct(subject_id, .keep_all = TRUE)

md_merged <- md %>%
  mutate(
    lookup_id = ifelse(grepl("^R[0-9]+$", subject_id), paste0(subject_id, "_T0"), subject_id)
  ) %>%
  dplyr::select(-any_of(c("age", "Age", "sex", "Sex", "bmi", "BMI"))) %>%
  left_join(pt_sel, by = c("lookup_id" = "subject_id")) %>%
  left_join(df_pre_global, by = "subject_id") %>%
  mutate(

    dataset_name = as.factor(dataset_name),
    subject_id = as.factor(subject_id),
    timepoint_days = as.numeric(timepoint_days),
    n_of_reads = as.numeric(n_of_reads),
    Lost = as.numeric(Lost),
    strain_sharing_rate = as.numeric(strain_sharing_rate),
    DoSER = as.numeric(DoSER),
    grade3_status = factor(grade3, levels = c("No G3 irAEs", "G3 irAEs")),
    response_status = factor(group, levels = c("R", "NR")), # Setting R as reference for plot order, p-value is same
    sex_simple = factor(tolower(Sex), levels = c("male", "female")),
    bmi_simple = factor(ifelse(BMI >= 25, "Overweight", "Normal weight"), levels = c("Normal weight", "Overweight"))
  ) %>%
  filter(!is.na(n_of_reads) & !is.na(timepoint_days)) %>%
  mutate(
    scaled_reads = as.numeric(scale(log(n_of_reads))),
    scaled_time = as.numeric(scale(timepoint_days)),
    scaled_richness = as.numeric(scale(Pre_FMT_Richness))
  )

# Calculate age median for subjects in R/NR group
df_age_base <- md_merged %>% filter(group %in% c("R", "NR") & !is.na(Age))
subj_age <- df_age_base %>% dplyr::select(subject_id, Age) %>% distinct()
age_median <- median(subj_age$Age, na.rm = TRUE)

lbl_gt <- ">median"
lbl_lte <- "<=median"
md_merged <- md_merged %>%
  mutate(
    age_simple = factor(ifelse(Age > age_median, lbl_gt, lbl_lte), levels = c(lbl_gt, lbl_lte))
  )

# 4. Define comparisons
age_colors <- c(">median" = "#E19639", "<=median" = "#F3F5D1")

comparisons <- list(
  response = list(
    data_filter = function(df) df %>% filter(group %in% c("R", "NR")),
    group_col = "response_status",
    colors = c("R" = "#0000FF", "NR" = "#FF0000"),
    use_dataset = TRUE
  ),
  toxicity = list(
    data_filter = function(df) df %>% filter(group %in% c("R", "NR", "No_measure_post-FMT") & !is.na(grade3_status)),
    group_col = "grade3_status",
    colors = c("No G3 irAEs" = "#2ecc71", "G3 irAEs" = "#8a2be2"),
    use_dataset = FALSE
  ),
  sex = list(
    data_filter = function(df) df %>% filter(group %in% c("R", "NR") & !is.na(sex_simple)),
    group_col = "sex_simple",
    colors = c("male"="#2792db", "female"="#d98f96"),
    use_dataset = TRUE
  ),
  age = list(
    data_filter = function(df) df %>% filter(group %in% c("R", "NR") & !is.na(age_simple)),
    group_col = "age_simple",
    colors = age_colors,
    use_dataset = TRUE
  ),
  bmi = list(
    data_filter = function(df) df %>% filter(group %in% c("R", "NR") & !is.na(bmi_simple)),
    group_col = "bmi_simple",
    colors = c("Normal weight"="#49982B", "Overweight"="#E4B33D"),
    use_dataset = TRUE
  )
)

metrics <- c(
  "strain_sharing_rate" = "LMM",
  "DoSER" = "LMM",
  "Lost" = "GLMM"
)
y_labels <- c(
  "strain_sharing_rate" = "Strain Sharing Rate",
  "DoSER" = "DoSER",
  "Lost" = "Absolute SGB loss"
)

# 5. Modeling & plotting function
make_plot <- function(metric, comp_name) {
  model_type <- metrics[[metric]]
  comp <- comparisons[[comp_name]]
  
  df_plot <- comp$data_filter(md_merged) %>% filter(!is.na(!!sym(metric)) & !is.na(scaled_richness))
  
  if (nrow(df_plot) == 0) return(NULL)
  
  # Build formula
  if (comp$use_dataset) {
    form_str <- paste0(metric, " ~ ", comp$group_col, " + dataset_name + scaled_reads + scaled_time + scaled_richness + (1 | subject_id)")
  } else {
    form_str <- paste0(metric, " ~ ", comp$group_col, " + scaled_reads + scaled_time + scaled_richness + (1 | subject_id)")
  }
  
  # Run model
  if (model_type == "LMM") {
    fit <- lmer(as.formula(form_str), data = df_plot)
  } else {
    fit <- glmer.nb(as.formula(form_str), data = df_plot)
  }
  
  coef_mat <- coef(summary(fit))
  # The group variable is usually the second row (after intercept)
  p_val <- coef_mat[2, ncol(coef_mat)]
  
  # Plotting
  y_max <- max(df_plot[[metric]], na.rm = TRUE)
  y_range <- y_max - min(df_plot[[metric]], na.rm = TRUE)
  if(y_max == min(df_plot[[metric]], na.rm=TRUE)) y_range <- y_max
  
  y_pos_line <- y_max + y_range * 0.05
  y_pos_text <- y_max + y_range * 0.12
  
  if (is.na(p_val)) {
    p_text <- "N/A"
  } else if (p_val < 0.001) {
    p_text <- "p<0.001"
  } else {
    p_text <- paste0("p=", sprintf("%.3f", p_val))
  }
  
  p <- ggplot(df_plot, aes_string(x = comp$group_col, y = metric)) +
    geom_jitter(width = 0.2, alpha = 0.15, size = 2.5, color = "gray30") +
    geom_boxplot(aes_string(fill = comp$group_col), alpha = 0.9, outlier.shape = NA, color = "black", linewidth=0.8) +
    scale_fill_manual(values = comp$colors) +
    annotate("segment", x = 1, xend = 2, y = y_pos_line, yend = y_pos_line, linewidth = 0.8) +
    annotate("text", x = 1.5, y = y_pos_text, label = p_text, size = 5, fontface = "bold") +
    ylab(y_labels[[metric]]) +
    xlab("") +
    theme_classic() +
    theme(
      axis.line = element_line(linewidth = 1, color="black"),
      axis.text = element_text(size = 14, color = "black"),
      axis.text.x = element_text(vjust=0.5),
      axis.title.y = element_text(size = 16, color = "black", face="bold"),
      legend.position = "none"
    )
  
  # Ensure y-axis accommodates annotations
  p <- p + coord_cartesian(clip = "off") + 
       theme(plot.margin = margin(t = 20, r = 10, b = 10, l = 10))
       
  return(p)
}

# 6. Generate all plots
plot_list <- list()
for (m in names(metrics)) {
  for (c in names(comparisons)) {
    plt <- make_plot(m, c)
    if (!is.null(plt)) {
      plot_list[[paste(m, c, sep="_")]] <- plt
    }
  }
}

# 7. Save to PDF
pdf("SSR_DoSER_Lost_All_Plots.pdf", width = 15, height = 5, onefile = TRUE)
for (m in names(metrics)) {
  m_plots <- plot_list[grepl(paste0("^", m, "_"), names(plot_list))]
  if (length(m_plots) > 0) {
    grid_p <- plot_grid(plotlist = m_plots, nrow = 1, align = "h")
    # Add title for the page
    title <- ggdraw() + draw_label(y_labels[[m]], fontface = 'bold', size = 20)
    final_p <- plot_grid(title, grid_p, ncol = 1, rel_heights = c(0.1, 1))
    print(final_p)
  }
}
# 8. Add PRIMM and TACITO Plots
run_glmm_extra <- function(df, subj_col, time_col, title) {
  df <- df %>% filter(!is.na(Lost) & !is.na(Response) & !is.na(n_of_reads) & !is.na(!!sym(time_col)) & !is.na(Pre_FMT_Richness))
  df$scaled_reads <- as.numeric(scale(log(df$n_of_reads)))
  df$scaled_time <- as.numeric(scale(df[[time_col]]))
  df$scaled_richness <- as.numeric(scale(df$Pre_FMT_Richness))
  form_str <- paste0("Lost ~ Response + scaled_reads + scaled_time + scaled_richness + (1 | ", subj_col, ")")
  
  fit <- glmer.nb(as.formula(form_str), data = df)
  coef_mat <- coef(summary(fit))
  p_val <- coef_mat[2, ncol(coef_mat)]
  
  y_max <- max(df$Lost, na.rm = TRUE)
  y_range <- y_max - min(df$Lost, na.rm = TRUE)
  if(y_max == min(df$Lost, na.rm=TRUE)) y_range <- y_max
  y_pos_line <- y_max + y_range * 0.05
  y_pos_text <- y_max + y_range * 0.12
  
  if (is.na(p_val)) {
    p_text <- "N/A"
  } else if (p_val < 0.001) {
    p_text <- "p<0.001"
  } else {
    p_text <- paste0("p=", sprintf("%.3f", p_val))
  }
  
  p <- ggplot(df, aes(x = Response, y = Lost)) +
    geom_jitter(width = 0.2, alpha = 0.15, size = 2.5, color = "gray30") +
    geom_boxplot(aes(fill = Response), alpha = 0.9, outlier.shape = NA, color = "black", linewidth=0.8) +
    scale_fill_manual(values = c("R"="#0000FF", "NR"="#FF0000")) +
    annotate("segment", x = 1, xend = 2, y = y_pos_line, yend = y_pos_line, linewidth = 0.8) +
    annotate("text", x = 1.5, y = y_pos_text, label = p_text, size = 5, fontface = "bold") +
    ylab("Absolute SGB loss") + xlab("") + ggtitle(title) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust=0.5, size=20, face="bold"),
      axis.line = element_line(linewidth = 1, color="black"),
      axis.text = element_text(size = 14, color = "black"),
      axis.text.x = element_text(vjust=0.5),
      axis.title.y = element_text(size = 16, color = "black", face="bold"),
      legend.position = "none"
    ) +
    coord_cartesian(clip = "off") + theme(plot.margin = margin(t = 20, r = 10, b = 10, l = 10))
  return(p)
}

# set your directory
raw_primm <- read.csv("prim_placebo.csv")
primm_base <- raw_primm %>% filter(timepoint == "T1") %>% dplyr::select(patientid, Pre_FMT_Richness = Baseline) %>% distinct(patientid, .keep_all=TRUE)
df_primm <- raw_primm %>% filter(timepoint != "T1") %>% left_join(primm_base, by="patientid")
df_primm$Response <- factor(ifelse(tolower(df_primm$ORR) == "yes", "R", "NR"), levels=c("R", "NR"))
p_primm <- run_glmm_extra(df_primm, "patientid", "time_since_IO", "PRIMM")

# set your directory
raw_tacito <- read.csv("tacito_placebo.csv")
tacito_base <- raw_tacito %>% filter(time_point == 0) %>% dplyr::select(subject_id, Pre_FMT_Richness = Baseline) %>% distinct(subject_id, .keep_all=TRUE)
df_tacito <- raw_tacito %>% filter(time_point != 0) %>% left_join(tacito_base, by="subject_id")
df_tacito$Response <- factor(df_tacito$response_status, levels=c("R", "NR"))
p_tacito <- run_glmm_extra(df_tacito, "subject_id", "time_point", "TACITO")

grid_extra <- plot_grid(p_primm, p_tacito, NULL, NULL, NULL, nrow = 1, align = "h", rel_widths = c(1, 1, 1, 1, 1))
title_extra <- ggdraw() + draw_label("Independent datasets (PRIMM & TACITO)", fontface = 'bold', size = 20)
final_extra <- plot_grid(title_extra, grid_extra, ncol = 1, rel_heights = c(0.1, 1))
print(final_extra)

# --- Section 9. Exclusion analysis based on ATB/Corticosteroid Use ---
cat("Starting Exclusion Analysis (ATB/Cort)...\n")
pt_full <- read_excel(metadata_file, sheet = "patient_level")
atb_cort <- read_excel(metadata_file, sheet = "atb_cort_yes_final")

# Start from md_merged but only Response comparison
df_base <- md_merged %>% filter(group %in% c("R", "NR"))

# Create matching subject_id for patient_level
df_base <- df_base %>%
  mutate(match_id = ifelse(dataset_name == "BaruchE_2020", paste0(subject_id, "_T0"), as.character(subject_id)))

# Join with ATB/Cort info
df_base <- df_base %>%
  left_join(pt_full %>% dplyr::select(Patient, `Antibiotic use`, `Corticosteroid use`), by = c("match_id" = "Patient"))

# Initial filtering: exclude NA/blank/literal "NA" in ATB or Cort use
df_filtered <- df_base %>%
  filter(
    !is.na(`Antibiotic use`) & 
    !is.na(`Corticosteroid use`) &
    trimws(toupper(as.character(`Antibiotic use`))) != "NA" & 
    trimws(toupper(as.character(`Corticosteroid use`))) != "NA" &
    trimws(as.character(`Antibiotic use`)) != "" &
    trimws(as.character(`Corticosteroid use`)) != ""
  )

# Time-based filtering
keep_rows <- rep(TRUE, nrow(df_filtered))

for (i in 1:nrow(df_filtered)) {
  atb_val <- tolower(trimws(as.character(df_filtered$`Antibiotic use`[i])))
  cort_val <- tolower(trimws(as.character(df_filtered$`Corticosteroid use`[i])))
  
  if (atb_val == "yes" || cort_val == "yes") {
    # Look up in atb_cort_yes_final
    match_row <- atb_cort %>% filter(`Patient ID` == df_filtered$match_id[i])
    
    if (nrow(match_row) == 0) {
      keep_rows[i] <- FALSE
    } else {
      times <- c(as.numeric(match_row$ATB_time[1]), as.numeric(match_row$Corticoids_time[1]))
      times <- times[!is.na(times)]
      
      if (length(times) == 0) {
        keep_rows[i] <- FALSE
      } else {
        min_time <- min(times)
        if (df_filtered$timepoint_days[i] > min_time) {
          keep_rows[i] <- FALSE
        }
      }
    }
  }
}

df_final <- df_filtered[keep_rows, ]
cat("Total R/NR samples before ATB/Cort filter:", nrow(df_base), "\n")
cat("Total R/NR samples after ATB/Cort filter:", nrow(df_final), "\n")

run_filtered_model <- function(metric, df, title_prefix = "Excluding ATB & Cort") {
  df <- df %>% filter(!is.na(!!sym(metric)) & !is.na(scaled_richness))
  if(nrow(df) == 0) return(NULL)
  
  form_str <- paste0(metric, " ~ response_status + dataset_name + scaled_reads + scaled_time + scaled_richness + (1 | subject_id)")
  
  if (metric == "Lost") {
    fit <- glmer.nb(as.formula(form_str), data = df)
  } else {
    fit <- lmer(as.formula(form_str), data = df)
  }
  
  coef_mat <- coef(summary(fit))
  p_val <- NA
  if(nrow(coef_mat) >= 2) p_val <- coef_mat[2, ncol(coef_mat)]
  
  if (is.na(p_val)) {
    p_text <- "N/A"
  } else if (p_val < 0.001) {
    p_text <- "p<0.001"
  } else {
    p_text <- paste0("p=", sprintf("%.3f", p_val))
  }
  
  y_max <- max(df[[metric]], na.rm = TRUE)
  y_range <- y_max - min(df[[metric]], na.rm = TRUE)
  if(y_max == min(df[[metric]], na.rm=TRUE)) y_range <- y_max
  y_pos_line <- y_max + y_range * 0.05
  y_pos_text <- y_max + y_range * 0.12
  
  ylab_str <- ifelse(metric=="Lost", "Absolute SGB loss", ifelse(metric=="strain_sharing_rate", "Strain Sharing Rate", "DoSER"))
  
  p <- ggplot(df, aes(x = response_status, y = !!sym(metric))) +
    geom_jitter(width = 0.2, alpha = 0.15, size = 2.5, color = "gray30") +
    geom_boxplot(aes(fill = response_status), alpha = 0.9, outlier.shape = NA, color = "black", linewidth=0.8) +
    scale_fill_manual(values = c("R" = "#0000FF", "NR" = "#FF0000")) +
    annotate("segment", x = 1, xend = 2, y = y_pos_line, yend = y_pos_line, linewidth = 0.8) +
    annotate("text", x = 1.5, y = y_pos_text, label = p_text, size = 5, fontface = "bold") +
    ylab(ylab_str) + xlab("") + ggtitle(paste0(title_prefix, ": ", metric)) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust=0.5, size=16, face="bold"),
      axis.line = element_line(linewidth = 1, color="black"),
      axis.text = element_text(size = 14, color = "black"),
      axis.text.x = element_text(vjust=0.5),
      axis.title.y = element_text(size = 16, color = "black", face="bold"),
      legend.position = "none"
    ) +
    coord_cartesian(clip = "off") + theme(plot.margin = margin(t = 20, r = 10, b = 10, l = 10))
  return(p)
}

p_ssr <- run_filtered_model("strain_sharing_rate", df_final)
p_doser <- run_filtered_model("DoSER", df_final)
p_lost <- run_filtered_model("Lost", df_final)

# pdf() removed for single file output
grid_extra <- plot_grid(p_ssr, p_doser, p_lost, NULL, NULL, nrow = 1, align = "h", rel_widths = c(1, 1, 1, 1, 1))
title_extra <- ggdraw() + draw_label("Excluding antibiotics and corticosteroid use samples", fontface = 'bold', size = 20)
final_extra <- plot_grid(title_extra, grid_extra, ncol = 1, rel_heights = c(0.1, 1))
print(final_extra)
# dev.off() removed for single file output

cat("Exclusion Analysis complete. PDF saved to exclude_atb_cor_SSR_DoSER_Lost.pdf\n")

# --- Section 10. Exclusion Analysis based on ATB Use ONLY ---
cat("Starting Exclusion Analysis (ATB ONLY)...\n")

df_filtered_atb <- df_base %>%
  filter(
    !is.na(`Antibiotic use`) & 
    trimws(toupper(as.character(`Antibiotic use`))) != "NA" & 
    trimws(as.character(`Antibiotic use`)) != ""
  )

keep_rows_atb <- rep(TRUE, nrow(df_filtered_atb))

for (i in 1:nrow(df_filtered_atb)) {
  atb_val <- tolower(trimws(as.character(df_filtered_atb$`Antibiotic use`[i])))
  
  if (atb_val == "yes") {
    match_row <- atb_cort %>% filter(`Patient ID` == df_filtered_atb$match_id[i])
    if (nrow(match_row) == 0) {
      keep_rows_atb[i] <- FALSE
    } else {
      atb_time <- as.numeric(match_row$ATB_time[1])
      if (is.na(atb_time)) {
        keep_rows_atb[i] <- FALSE
      } else {
        if (df_filtered_atb$timepoint_days[i] > atb_time) {
          keep_rows_atb[i] <- FALSE
        }
      }
    }
  }
}

df_final_atb <- df_filtered_atb[keep_rows_atb, ]
cat("Total R/NR samples after ATB ONLY filter:", nrow(df_final_atb), "\n")

p_ssr_atb <- run_filtered_model("strain_sharing_rate", df_final_atb, "Excluding ATB")
p_doser_atb <- run_filtered_model("DoSER", df_final_atb, "Excluding ATB")
p_lost_atb <- run_filtered_model("Lost", df_final_atb, "Excluding ATB")

# pdf() removed for single file output
grid_atb <- plot_grid(p_ssr_atb, p_doser_atb, p_lost_atb, NULL, NULL, nrow = 1, align = "h", rel_widths = c(1, 1, 1, 1, 1))
title_atb <- ggdraw() + draw_label("Excluding antibiotic use samples only", fontface = 'bold', size = 20)
final_atb <- plot_grid(title_atb, grid_atb, ncol = 1, rel_heights = c(0.1, 1))
print(final_atb)
# dev.off() removed for single file output
cat("Exclusion Analysis ATB ONLY complete. PDF saved to exclude_atb_only_SSR_DoSER_Lost.pdf\n")

# --- Section 11. Exclusion Analysis based on Corticosteroid Use ONLY ---
cat("Starting Exclusion Analysis (Cort ONLY)...\n")

df_filtered_cort <- df_base %>%
  filter(
    !is.na(`Corticosteroid use`) & 
    trimws(toupper(as.character(`Corticosteroid use`))) != "NA" & 
    trimws(as.character(`Corticosteroid use`)) != ""
  )

keep_rows_cort <- rep(TRUE, nrow(df_filtered_cort))

for (i in 1:nrow(df_filtered_cort)) {
  cort_val <- tolower(trimws(as.character(df_filtered_cort$`Corticosteroid use`[i])))
  
  if (cort_val == "yes") {
    match_row <- atb_cort %>% filter(`Patient ID` == df_filtered_cort$match_id[i])
    if (nrow(match_row) == 0) {
      keep_rows_cort[i] <- FALSE
    } else {
      cort_time <- as.numeric(match_row$Corticoids_time[1])
      if (is.na(cort_time)) {
        keep_rows_cort[i] <- FALSE
      } else {
        if (df_filtered_cort$timepoint_days[i] > cort_time) {
          keep_rows_cort[i] <- FALSE
        }
      }
    }
  }
}

df_final_cort <- df_filtered_cort[keep_rows_cort, ]
cat("Total R/NR samples after Cort ONLY filter:", nrow(df_final_cort), "\n")

p_ssr_cort <- run_filtered_model("strain_sharing_rate", df_final_cort, "Excluding Cort")
p_doser_cort <- run_filtered_model("DoSER", df_final_cort, "Excluding Cort")
p_lost_cort <- run_filtered_model("Lost", df_final_cort, "Excluding Cort")

# pdf() removed for single file output
grid_cort <- plot_grid(p_ssr_cort, p_doser_cort, p_lost_cort, NULL, NULL, nrow = 1, align = "h", rel_widths = c(1, 1, 1, 1, 1))
title_cort <- ggdraw() + draw_label("Excluding corticosteroid use samples only", fontface = 'bold', size = 20)
final_cort <- plot_grid(title_cort, grid_cort, ncol = 1, rel_heights = c(0.1, 1))
print(final_cort)
# dev.off() removed for single file output
cat("Exclusion Analysis Cort ONLY complete. PDF saved to exclude_cort_only_SSR_DoSER_Lost.pdf\n")

# --- Section 12. LMM for percent_lost in response vs non-response ---
cat("Starting LMM for percent_lost (R vs NR)...\n")

df_percent <- md_merged %>% 
  filter(group %in% c("R", "NR")) %>%
  mutate(percent_lost = as.numeric(percent_lost)) %>%
  filter(!is.na(percent_lost) & !is.na(scaled_richness))

# LMM fit
fit_percent <- lmer(percent_lost ~ response_status + dataset_name + scaled_reads + scaled_time + scaled_richness + (1 | subject_id), data = df_percent)

# Get p-value
coef_percent <- coef(summary(fit_percent))
idx <- grep("response_status", rownames(coef_percent))
if(length(idx) > 0) {
  pval_percent <- coef_percent[idx[1], "Pr(>|t|)"]
} else {
  pval_percent <- NA
}

# Plotting
y_max_p <- max(df_percent$percent_lost, na.rm = TRUE)
y_range_p <- y_max_p - min(df_percent$percent_lost, na.rm = TRUE)
if(y_range_p == 0) y_range_p <- y_max_p
y_pos_line_p <- y_max_p + y_range_p * 0.05
y_pos_text_p <- y_max_p + y_range_p * 0.12

if(is.na(pval_percent)){
  p_text_p <- "N/A"
} else if (pval_percent < 0.001){
  p_text_p <- "p<0.001"
} else {
  p_text_p <- paste0("p=", sprintf("%.3f", pval_percent))
}

p_percent <- ggplot(df_percent, aes(x = response_status, y = percent_lost, fill = response_status)) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA, color = "black", linewidth=0.8) +
  geom_jitter(width = 0.2, alpha = 0.15, size = 2.5, color = "gray30") +
  scale_fill_manual(values = c("R" = "#0000FF", "NR" = "#FF0000")) +
  theme_classic() +
  labs(x = "Response Status", y = "Percent Lost", title = "Loss Rate (R vs NR)") +
  theme(
        plot.title = element_text(hjust = 0.5, size = 16, face="bold"),
        axis.line = element_line(linewidth = 1, color="black"),
        axis.text = element_text(size = 14, color = "black"),
        axis.text.x = element_text(vjust = 0.5),
        axis.title.y = element_text(size = 16, color = "black", face="bold"),
        legend.position = "none"
      ) +
  annotate("segment", x = 1, xend = 2, y = y_pos_line_p, yend = y_pos_line_p, linewidth = 0.8) +
  annotate("text", x = 1.5, y = y_pos_text_p, label = p_text_p, size = 5) +
  coord_cartesian(clip = "off") + theme(plot.margin = margin(t = 20, r = 10, b = 10, l = 10))

# pdf() removed for single file output
print(plot_grid(p_percent, NULL, NULL, nrow=1, rel_widths=c(1,1,1))) # Prevent stretching
# dev.off() removed for single file output
cat("LMM for percent_lost complete. PDF saved to lmm_lost_rate.pdf\n")

# --- Section 13. Extract Estimate, IRR, and 95% CI for Lost SGBs (R vs NR) ---
df_irr <- md_merged %>% 
  filter(group %in% c("R", "NR")) %>%
  filter(!is.na(Lost) & !is.na(scaled_richness))

df_irr$Lost <- as.numeric(df_irr$Lost)

# Fit the same GLMM Negative Binomial model used for the plot
fit_irr <- glmer.nb(Lost ~ response_status + dataset_name + scaled_reads + scaled_time + scaled_richness + (1 | subject_id), data = df_irr)

coef_summary <- summary(fit_irr)$coefficients
est <- coef_summary["response_statusNR", "Estimate"]
se <- coef_summary["response_statusNR", "Std. Error"]
p_val <- coef_summary["response_statusNR", "Pr(>|z|)"]

irr <- exp(est)
lower_ci <- exp(est - 1.96 * se)
upper_ci <- exp(est + 1.96 * se)

# --- Section 14. Beta diversity delta (LMM) ---
# --- #1 Bray-Curtis to Donor Delta ---
library(vegan)
# set your directory
otu_path <- "700otu.csv"
otu <- read.csv(otu_path, row.names=1, check.names=FALSE)
otumat <- t(as.matrix(otu))
bray_dist_matrix <- as.matrix(vegdist(otumat, method = "bray"))

# Create df_meta and necessary helpers missing in this script
df_meta <- md_merged
df_meta$days_num <- df_meta$timepoint_days
df_meta$sample_id_rw <- df_meta$sample_id # ensure sample_id exists if needed

df_pre_richness <- df_pre_global

df_1 <- df_meta[!grepl("No_measure", df_meta$group), ]

bray_delta_list <- list()
for (i in 1:nrow(df_1)) {
  sid <- as.character(df_1$sample_id_rw[i])
  subj <- df_1$subject_id[i]
  d_id <- df_1$donor_name[i]
  
  if (is.na(d_id) || !(d_id %in% rownames(bray_dist_matrix))) next
  
  dist_val <- bray_dist_matrix[sid, d_id]
  
  b_idx <- which(df_1$subject_id == subj & df_1$group %in% c("pre-FMT", "pre-FMT-R", "pre-FMT-NR"))
  dist_base <- NA
  if (length(b_idx) > 0) {
    b_id <- as.character(df_1$sample_id_rw[b_idx[1]])
    if (b_id %in% rownames(bray_dist_matrix)) {
      dist_base <- bray_dist_matrix[b_id, d_id]
    }
  }
  
  delta_val <- if (!is.na(dist_base)) dist_val - dist_base else NA
  
  bray_delta_list[[i]] <- data.frame(
    sample_id = sid,
    subject_id = subj,
    group = df_1$group[i],
    days_num = df_1$days_num[i],
    bray_delta = delta_val
  )
}
df_bray <- do.call(rbind, bray_delta_list)
df_bray <- df_bray[!is.na(df_bray$bray_delta), ]

df_bray$Response <- factor(ifelse(grepl("-R$|^R$", df_bray$group), "R", "NR"), levels=c("R", "NR"))

df_bray$dataset_name <- df_meta$dataset_name[match(df_bray$sample_id, df_meta$sample_id)]
df_bray$n_of_reads <- df_meta$n_of_reads[match(df_bray$sample_id, df_meta$sample_id)]

df_bray$n_of_reads <- as.numeric(df_bray$n_of_reads)
df_bray$days_num <- as.numeric(df_bray$days_num)

df_bray <- df_bray[!is.na(df_bray$n_of_reads) & !is.na(df_bray$days_num) & df_bray$n_of_reads > 0, ]

df_bray$scaled_reads <- as.numeric(scale(log(df_bray$n_of_reads)))
df_bray$scaled_time <- as.numeric(scale(df_bray$days_num))

df_bray_post <- df_bray[df_bray$group %in% c("R", "NR"), ]
df_bray_post <- merge(df_bray_post, df_pre_richness, by = "subject_id", all.x = TRUE)
df_bray_post <- df_bray_post[!is.na(df_bray_post$Pre_FMT_Richness), ]
if (nrow(df_bray_post) > 0) {
  df_bray_post$scaled_richness <- as.numeric(scale(df_bray_post$Pre_FMT_Richness))
}

model_delta <- lmer(bray_delta ~ Response + dataset_name + scaled_reads + scaled_time + scaled_richness + (1|subject_id), data = df_bray_post)
coef_mat_delta <- coef(summary(model_delta))
idx <- grep("Response", rownames(coef_mat_delta))
p_val_delta <- coef_mat_delta[idx[1], ncol(coef_mat_delta)]

p_val_text <- sprintf("p=%.3f", p_val_delta)
y_max <- max(df_bray_post$bray_delta, na.rm=TRUE)

# Boxplot
p1_box <- ggplot(df_bray_post, aes(x = Response, y = bray_delta)) +
  geom_hline(yintercept = 0, linetype="dashed", color="gray50") +
  geom_jitter(width = 0.2, alpha = 0.15, size = 2.5, color = "gray30") +
  geom_boxplot(aes(fill = Response), alpha = 0.9, outlier.shape = NA, color = "black", linewidth=0.8) +
  scale_fill_manual(values=c("R"="blue", "NR"="#F44336")) +
  annotate("segment", x = 1, xend = 2, y = y_max * 1.05, yend = y_max * 1.05, linewidth=1.2) +
  annotate("text", x = 1.5, y = y_max * 1.12, label = p_val_text, size=8) +
  labs(y="Delta Bray-Curtis dissimilarity\nto donor", x="") +
  theme_classic() +
  theme(
    axis.line = element_line(linewidth = 1, color="black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.text.x = element_text(vjust=0.5),
    axis.title.y = element_text(size = 16, color = "black", face="bold"),
    legend.position = "none"
  ) +
  coord_cartesian(clip = "off") + theme(plot.margin = margin(t = 40, r = 20, b = 20, l = 20))
print(plot_grid(p1_box, NULL, NULL, nrow=1, rel_widths=c(1,1,1))) # Prevent stretching


# --- Section 15. Different Pre-FMT Cutoff Loss GLMMs (0.1%, 0.01%, 0.001%) ---
cat('\nLoading loss_count_comparison_cutoffs.csv for Section 15...\n')
cutoffs_df <- read.csv("loss_count_comparison_cutoffs.csv")
all_postfmt_model_data_base <- md_merged %>%
  filter(group %in% c("R", "NR")) %>%
  mutate(response_group = factor(group, levels = c("R", "NR"))) %>%
  inner_join(cutoffs_df, by = "sample_id")

# --- 0.1 Percent ---
cat("Fitting glmer.nb for 0.1_percent...\n")
df_0.1 <- all_postfmt_model_data_base %>% filter(!is.na(Lost_0.1_percent) & !is.na(PreRich_0.1_percent))
df_0.1$scaled_richness_0.1 <- as.numeric(scale(df_0.1$PreRich_0.1_percent))
glmm_nb_0.1 <- glmer.nb(Lost_0.1_percent ~ response_group + dataset_name + scaled_reads + scaled_time + scaled_richness_0.1 + (1 | subject_id), data = df_0.1)
sum_nb_0.1 <- summary(glmm_nb_0.1)
p_val_0.1 <- coef(sum_nb_0.1)["response_groupNR", "Pr(>|z|)"]
p_label_0.1 <- ifelse(is.na(p_val_0.1), "p=NA", ifelse(p_val_0.1 < 0.001, "p<0.001", sprintf("p=%.3f", p_val_0.1)))
y_max_0.1 <- max(df_0.1$Lost_0.1_percent, na.rm = TRUE)
if (is.infinite(y_max_0.1) || is.na(y_max_0.1)) y_max_0.1 <- 1

p1 <- ggplot(df_0.1, aes(x = response_group, y = Lost_0.1_percent, fill = response_group)) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA, color = "black", linewidth = 0.8) +
  geom_jitter(width = 0.2, alpha = 0.15, size = 2.5, color = "gray30") +
  scale_fill_manual(values = c("R" = "blue", "NR" = "red"), name = NULL) +
  scale_x_discrete(labels = c("R" = "R", "NR" = "NR")) +
  annotate("segment", x = 1, xend = 2, y = y_max_0.1 * 1.05, yend = y_max_0.1 * 1.05, linewidth = 0.8, colour = "black") +
  annotate("text", x = 1.5, y = y_max_0.1 * 1.12, label = p_label_0.1, size = 6, colour = "black") +
  labs(title = "post-FMT (>0.1%)", x = NULL, y = "Absolute SGB loss") +
  theme_classic() +
  theme(
        plot.title = element_text(hjust = 0.5, size = 16, face="bold"),
        axis.line = element_line(linewidth = 1, color="black"),
        axis.text = element_text(size = 14, color = "black"),
        axis.text.x = element_text(vjust = 0.5),
        axis.title.y = element_text(size = 16, color = "black", face="bold"),
        legend.position = "none"
      ) +
  coord_cartesian(ylim = c(0, y_max_0.1 * 1.18))

# --- 0.01 Percent ---
cat("Fitting glmer.nb for 0.01_percent...\n")
df_0.01 <- all_postfmt_model_data_base %>% filter(!is.na(Lost_0.01_percent) & !is.na(PreRich_0.01_percent))
df_0.01$scaled_richness_0.01 <- as.numeric(scale(df_0.01$PreRich_0.01_percent))
glmm_nb_0.01 <- glmer.nb(Lost_0.01_percent ~ response_group + dataset_name + scaled_reads + scaled_time + scaled_richness_0.01 + (1 | subject_id), data = df_0.01)
sum_nb_0.01 <- summary(glmm_nb_0.01)
p_val_0.01 <- coef(sum_nb_0.01)["response_groupNR", "Pr(>|z|)"]
p_label_0.01 <- ifelse(is.na(p_val_0.01), "p=NA", ifelse(p_val_0.01 < 0.001, "p<0.001", sprintf("p=%.3f", p_val_0.01)))
y_max_0.01 <- max(df_0.01$Lost_0.01_percent, na.rm = TRUE)
if (is.infinite(y_max_0.01) || is.na(y_max_0.01)) y_max_0.01 <- 1

p2 <- ggplot(df_0.01, aes(x = response_group, y = Lost_0.01_percent, fill = response_group)) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA, color = "black", linewidth = 0.8) +
  geom_jitter(width = 0.2, alpha = 0.15, size = 2.5, color = "gray30") +
  scale_fill_manual(values = c("R" = "blue", "NR" = "red"), name = NULL) +
  scale_x_discrete(labels = c("R" = "R", "NR" = "NR")) +
  annotate("segment", x = 1, xend = 2, y = y_max_0.01 * 1.05, yend = y_max_0.01 * 1.05, linewidth = 0.8, colour = "black") +
  annotate("text", x = 1.5, y = y_max_0.01 * 1.12, label = p_label_0.01, size = 6, colour = "black") +
  labs(title = "post-FMT (>0.01%)", x = NULL, y = "") +
  theme_classic() +
  theme(
        plot.title = element_text(hjust = 0.5, size = 16, face="bold"),
        axis.line = element_line(linewidth = 1, color="black"),
        axis.text = element_text(size = 14, color = "black"),
        axis.text.x = element_text(vjust = 0.5),
        axis.title.y = element_text(size = 16, color = "black", face="bold"),
        legend.position = "none"
      ) +
  coord_cartesian(ylim = c(0, y_max_0.01 * 1.18))

# --- 0.001 Percent ---
cat("Fitting glmer.nb for 0.001_percent...\n")
df_0.001 <- all_postfmt_model_data_base %>% filter(!is.na(Lost_0.001_percent) & !is.na(PreRich_0.001_percent))
df_0.001$scaled_richness_0.001 <- as.numeric(scale(df_0.001$PreRich_0.001_percent))
glmm_nb_0.001 <- glmer.nb(Lost_0.001_percent ~ response_group + dataset_name + scaled_reads + scaled_time + scaled_richness_0.001 + (1 | subject_id), data = df_0.001)
sum_nb_0.001 <- summary(glmm_nb_0.001)
p_val_0.001 <- coef(sum_nb_0.001)["response_groupNR", "Pr(>|z|)"]
p_label_0.001 <- ifelse(is.na(p_val_0.001), "p=NA", ifelse(p_val_0.001 < 0.001, "p<0.001", sprintf("p=%.3f", p_val_0.001)))
y_max_0.001 <- max(df_0.001$Lost_0.001_percent, na.rm = TRUE)
if (is.infinite(y_max_0.001) || is.na(y_max_0.001)) y_max_0.001 <- 1

p3 <- ggplot(df_0.001, aes(x = response_group, y = Lost_0.001_percent, fill = response_group)) +
  geom_boxplot(alpha = 0.9, outlier.shape = NA, color = "black", linewidth = 0.8) +
  geom_jitter(width = 0.2, alpha = 0.15, size = 2.5, color = "gray30") +
  scale_fill_manual(values = c("R" = "blue", "NR" = "red"), name = NULL) +
  scale_x_discrete(labels = c("R" = "R", "NR" = "NR")) +
  annotate("segment", x = 1, xend = 2, y = y_max_0.001 * 1.05, yend = y_max_0.001 * 1.05, linewidth = 0.8, colour = "black") +
  annotate("text", x = 1.5, y = y_max_0.001 * 1.12, label = p_label_0.001, size = 6, colour = "black") +
  labs(title = "post-FMT (>0.001%)", x = NULL, y = "") +
  theme_classic() +
  theme(
        plot.title = element_text(hjust = 0.5, size = 16, face="bold"),
        axis.line = element_line(linewidth = 1, color="black"),
        axis.text = element_text(size = 14, color = "black"),
        axis.text.x = element_text(vjust = 0.5),
        axis.title.y = element_text(size = 16, color = "black", face="bold"),
        legend.position = "none"
      ) +
  coord_cartesian(ylim = c(0, y_max_0.001 * 1.18))

cat("Saving plots to PDF...\n")
final_plot <- plot_grid(p1, p2, p3, nrow = 1)
print(final_plot)
dev.off()