library(ggplot2)
library(dplyr)
library(phyloseq)
library(ggpubr)
library(tidyr)

# Extended Data Figure 5A: Circle diagram

library(readxl)
# Load metadata
# set your directory
metadata_path <- "metadata.xlsx"
meta_df <- read_excel(metadata_path, sheet = "metadata")
meta_df <- as.data.frame(meta_df)
if (!"sample_id" %in% colnames(meta_df)) {
  meta_df$sample_id <- rownames(meta_df)
}

# Load patient level data
pat_df <- read_excel(metadata_path, sheet = "patient_level")

pat_mapped <- pat_df %>%
  dplyr::mutate(
    dataset_name = dplyr::case_when(
      Study == "Davar 2021" ~ "DavarD_2021",
      Study == "Porcari 2026" ~ "TACITO",
      Study == "Fernandes 2026" ~ "PERFORM",
            TRUE ~ Study
    )
  ) %>%
  dplyr::select(
    subject_id = Patient,
    dataset_name,
    pat_Diagnosis = Diagnosis,
    pat_therapy_line = `Line of therapy`,
    pat_donor_type = Donor_type,
    pat_grade3 = `Grade 3+  irAE`,
    pat_fmt_number = `Number of FMT`
  ) %>%
  dplyr::mutate(
    subject_id = sub("_T0$", "", subject_id),
    # Map Donor Type
    donor_class = dplyr::case_when(
      pat_donor_type == "Healthy Donor" ~ "Donor_healthy",
      pat_donor_type == "Cancer Donor" ~ "Donor_cancer",
      TRUE ~ NA_character_
    ),
    # Map Grade3
    grade3 = dplyr::case_when(
      pat_grade3 == "No" ~ "No G3 irAEs",
      pat_grade3 == "Yes" ~ "G3 irAEs",
      TRUE ~ NA_character_
    ),
    # Map FMT treatment
    fmt_mode = dplyr::case_when(
      pat_fmt_number == "Single" ~ "Single_FMT",
      pat_fmt_number == "Multiple" ~ "Multiple_FMT",
      TRUE ~ NA_character_
    ),
    # Map Therapy Line
    therapy_line_pat = dplyr::case_when(
      pat_therapy_line == "Naïve" ~ "1st line",
      pat_therapy_line == "Refractory" ~ "2nd line",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::select(subject_id, dataset_name, pat_Diagnosis, donor_class, grade3, fmt_mode, therapy_line_pat) %>%
  dplyr::distinct(subject_id, dataset_name, .keep_all = TRUE)

meta_df <- meta_df %>%
  dplyr::select(-dplyr::any_of(c("grade3", "donor_class", "fmt_mode"))) %>%
  dplyr::left_join(pat_mapped, by = c("subject_id", "dataset_name"))

meta_df <- meta_df %>%
  dplyr::mutate(
    Diagnosis = pat_Diagnosis  # Directly pull from patient_level sheet
  )

meta_df <- meta_df %>%
  mutate(
    Diagnosis_clean = as.character(Diagnosis),

    # Extract disease type
    disease_type = case_when(
      group == "DN" ~ "N/A", # Only Donors get N/A
      grepl("melanoma|Melanoma", Diagnosis_clean, ignore.case = TRUE) ~ "Melanoma",
      grepl("NSCLC|nsclc", Diagnosis_clean, ignore.case = TRUE) ~ "NSCLC",
      grepl("RCC|rcc", Diagnosis_clean, ignore.case = TRUE) ~ "RCC",
      TRUE ~ NA_character_ # Others without disease info get NA
    ),

    # Extract therapy line
    therapy_line = dplyr::case_when(
      group == "DN" ~ "N/A", # Only Donors get N/A
      !is.na(therapy_line_pat) ~ therapy_line_pat, # Priority to patient_level sheet
      TRUE ~ NA_character_ # Others without therapy info get NA
    )
  )

# Select relevant columns and clean data
if (!"fmt_mode" %in% colnames(meta_df)) meta_df$fmt_mode <- NA
plot_df <- meta_df %>%
  dplyr::select(subject_id, group, sex, disease_type, therapy_line, grade3, donor_class, dataset_name, fmt_mode) %>%
  dplyr::mutate(sex = ifelse(is.na(sex), "Unknown", sex)) %>%
  dplyr::filter(!is.na(group)) %>%
  dplyr::mutate(group_label = dplyr::case_when(
    group == "DN" ~ "Donor",
    group %in% c("R", "post-FMT-R") ~ "Responder",
    group %in% c("NR", "post-FMT-NR") ~ "Non-responder",
    group %in% c("pre-FMT", "pre-FMT-NR", "pre-FMT-R", "No_measure", "No_measure_pre-FMT") ~ "pre-FMT",
    grepl("^DN", group) ~ "Donor",
    TRUE ~ group
  )) %>%
  dplyr::distinct(subject_id, group_label, .keep_all = TRUE) 

# explicit ordering of groups
plot_df$group_label <- factor(plot_df$group_label, levels = c("Donor", "pre-FMT", "Responder", "Non-responder"))
plot_df <- plot_df %>% dplyr::filter(!is.na(group_label)) # Remove No_measure_post-FMT

# Define colors
group_colors <- c(
  "Donor" = "#27AE60",        
  "Responder" = "#2E86C1",    
  "pre-FMT" = "#A6ACAF",      
  "Non-responder" = "#FF8080" 
)

# Disease type colors 
disease_colors <- c(
  "Melanoma" = "#FAD7A1", 
  "NSCLC" = "#F1948A", 
  "RCC" = "#E59866", 
  "Other" = "#D5D8DC", 
  "N/A" = "#E8E8E8" 
)

# Therapy line colors 
therapy_colors <- c(
  "1st line" = "#EDEBCA",
  "2nd line" = "#CAC007",
  "Unknown" = "#BDC3C7",
  "N/A" = "#E8E8E8" 
)

# Level 1: Inner circle (Group)
group_data <- plot_df %>%
  group_by(group_label) %>%
  summarise(count = n(), .groups = "drop") %>%
  mutate(
    fraction = count / sum(count),
    ymax = cumsum(fraction),
    ymin = c(0, head(ymax, n = -1))
  )

group_data$labelPosition <- (group_data$ymax + group_data$ymin) / 2
group_data$label <- gsub("Non-responder", "Non-\nresponder", as.character(group_data$group_label))

# Level 2: Sex within Group
sex_data <- plot_df %>%
  group_by(group_label, sex) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(factor(group_label, levels = group_data$group_label))

sex_data$fraction <- sex_data$count / sum(sex_data$count)
sex_data$ymax <- cumsum(sex_data$fraction)
sex_data$ymin <- c(0, head(sex_data$ymax, n = -1))
sex_data$labelPosition <- (sex_data$ymax + sex_data$ymin) / 2
sex_data$label <- paste0(sex_data$sex, "\nn=", sex_data$count)

# Level 3: Disease type within sex
disease_data <- plot_df %>%
  filter(!is.na(disease_type)) %>%
  group_by(group_label, sex, disease_type) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(factor(group_label, levels = group_data$group_label), sex)

disease_data$fraction <- disease_data$count / sum(disease_data$count)
disease_data$ymax <- cumsum(disease_data$fraction)
disease_data$ymin <- c(0, head(disease_data$ymax, n = -1))
disease_data$labelPosition <- (disease_data$ymax + disease_data$ymin) / 2

# Level 4: Therapy line within disease yype
# Replace NA therapy_line with "Unknown" for non-Donor samples
therapy_data <- plot_df %>%
  filter(!is.na(disease_type)) %>%
  mutate(therapy_line = ifelse(is.na(therapy_line) & group_label != "Donor", "Unknown", therapy_line)) %>%
  filter(!is.na(therapy_line)) %>% 
  group_by(group_label, sex, disease_type, therapy_line) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(factor(group_label, levels = group_data$group_label), sex, disease_type)

therapy_data$fraction <- therapy_data$count / sum(therapy_data$count)
therapy_data$ymax <- cumsum(therapy_data$fraction)
therapy_data$ymin <- c(0, head(therapy_data$ymax, n = -1))
therapy_data$labelPosition <- (therapy_data$ymax + therapy_data$ymin) / 2

# Level 5: Outer layer (Grade3 / Donor class)
outer_data <- plot_df %>%
  filter(!is.na(disease_type)) %>%
  mutate(therapy_line = ifelse(is.na(therapy_line) & group_label != "Donor", "Unknown", therapy_line)) %>%
  filter(!is.na(therapy_line)) %>%
  mutate(
    outer_layer = case_when(
      group_label == "Donor" & donor_class == "Donor_cancer" ~ "Donor Cancer",
      group_label == "Donor" & donor_class == "Donor_healthy" ~ "Donor Healthy",
      group_label == "Donor" ~ "N/A",
      group_label != "Donor" & !is.na(grade3) & grade3 != "NA" ~ grade3,
      TRUE ~ "Unknown_Patient"
    )
  ) %>%
  group_by(group_label, sex, disease_type, therapy_line, outer_layer) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(factor(group_label, levels = group_data$group_label), sex, disease_type, therapy_line)

outer_data$fraction <- outer_data$count / sum(outer_data$count)
outer_data$ymax <- cumsum(outer_data$fraction)
outer_data$ymin <- c(0, head(outer_data$ymax, n = -1))
outer_data$labelPosition <- (outer_data$ymax + outer_data$ymin) / 2

# Level 6: FMT treatment
fmt_data <- plot_df %>%
  filter(!is.na(disease_type)) %>%
  mutate(therapy_line = ifelse(is.na(therapy_line) & group_label != "Donor", "Unknown", therapy_line)) %>%
  filter(!is.na(therapy_line)) %>%
  mutate(
    outer_layer = case_when(
      group_label == "Donor" & donor_class == "Donor_cancer" ~ "Donor Cancer",
      group_label == "Donor" & donor_class == "Donor_healthy" ~ "Donor Healthy",
      group_label == "Donor" ~ "N/A",
      group_label != "Donor" & !is.na(grade3) & grade3 != "NA" ~ grade3,
      TRUE ~ "Unknown_Patient"
    ),
    fmt_treatment = case_when(
      group_label == "Donor" ~ "N/A",
      fmt_mode == "Single_FMT" ~ "Single treatment",
      fmt_mode == "Multiple_FMT" ~ "Multiple treatment",
      TRUE ~ "Unknown_Treatment"
    )
  ) %>%
  group_by(group_label, sex, disease_type, therapy_line, outer_layer, fmt_treatment) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(factor(group_label, levels = group_data$group_label), sex, disease_type, therapy_line, outer_layer)

fmt_data$fraction <- fmt_data$count / sum(fmt_data$count)
fmt_data$ymax <- cumsum(fmt_data$fraction)
fmt_data$ymin <- c(0, head(fmt_data$ymax, n = -1))
fmt_data$labelPosition <- (fmt_data$ymax + fmt_data$ymin) / 2

# Visualization
library(ggnewscale)
p <- ggplot() +
  # Layer 1: Group (innermost) - use group colors
  geom_rect(
    data = group_data,
    aes(ymax = ymax, ymin = ymin, xmax = 3, xmin = 0, fill = group_label),
    color = "white", linewidth = 1
  ) +
  scale_fill_manual(values = group_colors, name = "Group") +
  new_scale_fill() +

  # Layer 2: Sex - use group colors with transparency
  geom_rect(
    data = sex_data,
    aes(ymax = ymax, ymin = ymin, xmax = 5, xmin = 3, fill = group_label),
    color = "white", linewidth = 0.5, alpha = 0.7
  ) +
  scale_fill_manual(values = group_colors, name = "Sex") +
  new_scale_fill() +

  # Layer 3: Disease Type - use disease colors (width 0.5)
  geom_rect(
    data = disease_data,
    aes(ymax = ymax, ymin = ymin, xmax = 5.5, xmin = 5.0, fill = disease_type),
    color = "white", linewidth = 0.3, alpha = 0.8
  ) +
  scale_fill_manual(values = disease_colors, name = "Disease") +
  new_scale_fill() +

  # Layer 4: Therapy Line - use therapy colors (width 0.5)
  geom_rect(
    data = therapy_data,
    aes(ymax = ymax, ymin = ymin, xmax = 6.0, xmin = 5.5, fill = therapy_line),
    color = "white", linewidth = 0.15, alpha = 0.8
  ) +
  scale_fill_manual(values = therapy_colors, name = "Therapy") +
  new_scale_fill() +

  # Layer 5: Outer Layer (Grade3 / Donor Class) - width 0.5
  geom_rect(
    data = outer_data,
    aes(ymax = ymax, ymin = ymin, xmax = 6.5, xmin = 6.0, fill = outer_layer, color = outer_layer),
    linewidth = 0.15, alpha = 0.8
  ) +
  scale_fill_manual(
    values = c(
      "Donor Cancer" = "#E8DAEF", 
      "Donor Healthy" = "#D5F5E3", 
      "No G3 irAEs" = "#8E44AD", 
      "G3 irAEs" = "#D4AC0D", 
      "N/A" = "#E8E8E8",
      "Unknown_Patient" = "#E8E8E8" 
    ),
    guide = "none"
  ) +
  scale_color_manual(
    values = c(
      "Donor Cancer" = "white",
      "Donor Healthy" = "white",
      "No G3 irAEs" = "white",
      "G3 irAEs" = "white",
      "N/A" = "white",
      "Unknown_Patient" = "white"
    ),
    guide = "none"
  ) +
  new_scale_fill() +
  new_scale_color() +

  # Layer 6: FMT Treatment
  geom_rect(
    data = fmt_data,
    aes(ymax = ymax, ymin = ymin, xmax = 7.0, xmin = 6.5, fill = fmt_treatment, color = fmt_treatment),
    linewidth = 0.15, alpha = 0.8
  ) +
  scale_fill_manual(
    values = c(
      "Single treatment" = "#AED6F1",
      "Multiple treatment" = "#A9DFBF",
      "N/A" = "#E8E8E8",
      "Unknown_Treatment" = "transparent"
    ),
    guide = "none"
  ) +
  scale_color_manual(
    values = c(
      "Single treatment" = "white",
      "Multiple treatment" = "white",
      "N/A" = "white",
      "Unknown_Treatment" = "transparent"
    ),
    guide = "none"
  ) +

  # Labels
  geom_text(
    data = group_data,
    aes(x = 1.5, y = labelPosition, label = label),
    color = "white", size = 6.5, fontface = "bold" 
  ) +
  geom_text(
    data = sex_data,
    aes(x = 4, y = labelPosition, label = label),
    color = "black", size = 4.55 
  ) +
  # Layer 3 and 4 text labels removed for clarity
  coord_polar(theta = "y") +
  xlim(c(0, 7.0)) + 
  theme_void() +
  theme(legend.position = "none") +
  labs(title = "Sample Distribution")

# custom legend using cowplot
library(cowplot)
library(grid)

# legend data frames (simplified - no N/A or Unknown)
disease_legend_df <- data.frame(
  Disease = c("Melanoma", "NSCLC", "RCC"),
  color = c(
    disease_colors["Melanoma"], disease_colors["NSCLC"],
    disease_colors["RCC"]
  )
)

therapy_legend_df <- data.frame(
  Therapy = c("1st line", "2nd line"),
  color = c(therapy_colors["1st line"], therapy_colors["2nd line"])
)

donor_legend_df <- data.frame(
  Item = c("Donor Healthy", "Donor Cancer"),
  color = c("#D5F5E3", "#E8DAEF")
)

tox_legend_df <- data.frame(
  Item = c("No G3 irAEs", "G3 irAEs"),
  color = c("#8E44AD", "#D4AC0D")
)

fmt_legend_df <- data.frame(
  Item = c("Single treatment", "Multiple treatment"),
  color = c("#AED6F1", "#A9DFBF")
)

# legend plots
p_disease_legend <- ggplot(disease_legend_df, aes(x = 1, y = Disease, fill = Disease)) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_manual(values = setNames(disease_legend_df$color, disease_legend_df$Disease)) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9)
  ) +
  labs(fill = "Disease Type")

p_therapy_legend <- ggplot(therapy_legend_df, aes(x = 1, y = Therapy, fill = Therapy)) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_manual(values = setNames(therapy_legend_df$color, therapy_legend_df$Therapy)) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9)
  ) +
  labs(fill = "Therapy Line")

p_donor_legend <- ggplot(donor_legend_df, aes(x = 1, y = Item, fill = Item)) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_manual(values = setNames(donor_legend_df$color, donor_legend_df$Item)) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9)
  ) +
  labs(fill = "Donor Type")

p_tox_legend <- ggplot(tox_legend_df, aes(x = 1, y = Item, fill = Item)) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_manual(values = setNames(tox_legend_df$color, tox_legend_df$Item)) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9)
  ) +
  labs(fill = "Toxicity")

p_fmt_legend <- ggplot(fmt_legend_df, aes(x = 1, y = Item, fill = Item)) +
  geom_tile(color = "black", linewidth = 0.5) +
  scale_fill_manual(values = setNames(fmt_legend_df$color, fmt_legend_df$Item)) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9)
  ) +
  labs(fill = "FMT Treatment")

# Extract legends
legend_disease <- get_legend(p_disease_legend)
legend_therapy <- get_legend(p_therapy_legend)
legend_donor <- get_legend(p_donor_legend)
legend_tox <- get_legend(p_tox_legend)
legend_fmt <- get_legend(p_fmt_legend)

# Combine legends vertically with minimal spacing
combined_legend <- plot_grid(
  legend_disease, legend_therapy, legend_donor, legend_tox, legend_fmt,
  ncol = 1, align = "v",
  rel_heights = c(1.2, 1, 1, 1, 1)
) 

# Combine main plot with legends with minimal horizontal spacing
p_final <- plot_grid(p, combined_legend,
  ncol = 2,
  rel_widths = c(1, 0.22),
  align = "h"
)

# Save Circle Diagram with legends
ggsave("Circle_diagram.pdf", plot = p_final, width = 14, height = 10)

# Extended Data Figure 5B: Timeline plot of sample availability

if (TRUE) {
  # Get list of subjects directly from meta_df
  subject_list <- unique(meta_df$subject_id)

  timeline_df_temp <- data.frame(meta_df, check.names = FALSE, stringsAsFactors = FALSE)
  if (!"timepoint" %in% colnames(timeline_df_temp) && "timepoint_days" %in% colnames(timeline_df_temp)) {
    timeline_df_temp$timepoint <- timeline_df_temp$timepoint_days
  }
  if ("sample_id" %in% colnames(timeline_df_temp)) {
    timeline_df_temp$sample_id_rw <- timeline_df_temp$sample_id
  } else {
    timeline_df_temp$sample_id_rw <- rownames(timeline_df_temp)
  }

  # Filter data
  timeline_df <- timeline_df_temp %>%
    dplyr::filter(subject_id %in% subject_list) %>%
    dplyr::filter(!grepl("^DN", group)) %>%
    dplyr::select(dataset_name, subject_id, group, timepoint)

  # Flatten list columns if any
  timeline_df[] <- lapply(timeline_df, function(x) {
    if (is.list(x)) {
      return(unlist(x))
    }
    return(x)
  })

  # Refine Labels
  timeline_df <- timeline_df %>%
    mutate(group_label = case_when(
      group == "DN" ~ "Donor",
      group == "R" ~ "Responder",
      group == "NR" ~ "Non-responder",
            group %in% c("No_measure", "No_measure_post-FMT") ~ "Not available",
      group %in% c("pre-FMT", "pre-FMT-NR", "pre-FMT-R", "No_measure_pre-FMT") ~ "pre-FMT",
      TRUE ~ group
    ))

  # Timepoint order (visit)
  # 1. Identify and normalize "Baseline" / "pre-FMT" labels
  timeline_df$timepoint <- as.character(timeline_df$timepoint)

  # baseline detection patterns
  baseline_patterns <- c("pre-FMT")

  # Create a flag for baseline samples
  timeline_df$is_baseline <- grepl(paste(baseline_patterns, collapse = "|"),
    timeline_df$timepoint,
    ignore.case = TRUE
  )

  # group contains "pre-FMT" (e.g., pre-FMT-NR, pre-FMT-R, No_measure_pre-FMT)
  timeline_df$is_baseline <- timeline_df$is_baseline |
    grepl("pre-FMT", timeline_df$group, ignore.case = TRUE)

  # baseline labels
  timeline_df$timepoint[timeline_df$is_baseline] <- "Baseline"

  # 2. Extract numeric values from timepoints for proper sorting
  timeline_df$timepoint_numeric <- as.numeric(gsub("[^0-9.-]", "", timeline_df$timepoint))

  # 3. Calculate visit rank per subject
  # - Baseline always gets rank 1
  # - Other timepoints sorted by numeric value
  timeline_df <- timeline_df %>%
    arrange(
      subject_id,
      ifelse(is_baseline, 0, 1), # Baseline first
      timepoint_numeric # Then by numeric value
    ) %>%
    group_by(subject_id) %>%
    mutate(visit_order = row_number()) %>%
    ungroup() %>%
    select(-is_baseline, -timepoint_numeric)

  # Set subject_id as factor with levels in natural numeric order
  library(gtools)
  timeline_df <- timeline_df %>%
    group_by(dataset_name) %>%
    mutate(subject_id = factor(subject_id,
      levels = rev(mixedsort(unique(subject_id)))
    )) %>%
    ungroup()

  # Define shapes for the timeline plot
  shape_map <- c(
    "Donor" = 16,         
    "Responder" = 16,     
    "Non-responder" = 16, 
    "pre-FMT" = 16,       
    "Not available" = 17  
  )

  # Visualization
  p_timeline <- ggplot(timeline_df, aes(x = visit_order, y = subject_id, color = group_label, shape = group_label)) +
    geom_point(size = 3) +
    geom_line(aes(group = subject_id), color = "grey80", linewidth = 0.5) +
    facet_grid(dataset_name ~ ., scales = "free", space = "free_y") +
    scale_color_manual(values = c(group_colors, "Not available" = "#f6e2f7")) + 
    scale_shape_manual(values = shape_map) +
    theme_bw() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      strip.background = element_rect(fill = "grey90"),
      panel.grid.minor = element_blank()
    ) +
      labs(
      title = "Longitudinal sample availability by dataset",
      x = "Timepoint (Sequence)",
      y = "Subject ID",
      color = "Group",
      shape = "Group"
    )
  ggsave("Timeline_sample_availability.pdf", plot = p_timeline, width = 8, height = 10)
}