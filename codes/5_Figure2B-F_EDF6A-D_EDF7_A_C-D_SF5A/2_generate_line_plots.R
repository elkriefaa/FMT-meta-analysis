library(phyloseq)
library(vegan)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(readxl)
library(openxlsx)
library(tidyr)
library(stringr)
library(lme4)
library(lmerTest)
library(car)
library(emmeans)
library(MASS)

# set your directory
otu_path <- "700otu.csv"
meta_path <- "metadata.xlsx"
out_pdf <- "line_plot_all.pdf"
out_xlsx <- "model_pvalue_results.xlsx"

# --- Mean and SD for ggplot ---
mean_sd <- function(x) {
  x <- na.omit(x)
  if(length(x) < 2) return(data.frame(y=mean(x), ymin=mean(x), ymax=mean(x)))
  data.frame(y=mean(x), ymin=mean(x)-sd(x), ymax=mean(x)+sd(x))
}

# --- 1. Load Data ---
otu <- read.csv(otu_path, row.names=1, check.names=FALSE)
meta <- read_excel(meta_path, sheet="metadata")
meta <- as.data.frame(meta)
rownames(meta) <- meta$sample_id
meta$sex <- tolower(meta$sex)

common_samples <- intersect(colnames(otu), rownames(meta))
otu <- otu[, common_samples]
meta <- meta[common_samples, ]
ps <- phyloseq(otu_table(otu, taxa_are_rows=TRUE), sample_data(meta))

# Calculate Shannon diversity for #8 and #9
shannon_div <- estimate_richness(ps, measures="Shannon")
sample_data(ps)$diversity_shannon <- shannon_div$Shannon

m <- as(sample_data(ps), "data.frame")
# Clean timepoint_days
m$days_num <- suppressWarnings(as.numeric(gsub("[^0-9.-]", "", m$timepoint_days)))
sample_data(ps)$days_num <- m$days_num

# Create a clean data.frame for analysis
df_meta <- as(sample_data(ps), "data.frame")

# Function to assign timepoint bins
assign_timepoint <- function(days) {
  if (is.na(days)) return(NA)
  if (days >= 2 & days <= 12) return("1 w")
  if (days >= 20 & days <= 40) return("1 m")
  if (days >= 45 & days <= 75) return("2 m")
  if (days >= 70 & days <= 110) return("3 m")
  return(NA)
}

# Target timepoints for tie-breaking
target_days <- c("1 w" = 7, "1 m" = 30, "2 m" = 60, "3 m" = 90)
time_levels <- c("Baseline", "1 w", "1 m", "2 m", "3 m")

# Initialize output list for Mixed models
mixed_results <- list()
# Initialize output list for LM/GLM models
model_results <- list()

df_pre_richness <- df_meta %>% 
  filter(grepl("pre-FMT|pre|baseline|day0", group, ignore.case=TRUE) | timepoint_days <= 0) %>%
  dplyr::select(subject_id, Pre_FMT_Richness = observed) %>%
  distinct(subject_id, .keep_all = TRUE)

run_model <- function(df, val_col, compare_col, time_col, section_name) {
  res <- data.frame(Timepoint = character(), Comparison = character(), P_Value = numeric(), stringsAsFactors=FALSE)
  
  # P-values (model_pvalue_results.xlsx) are computed at 1 m only
  target_times <- c("1 m")
  df_filtered <- df[df[[time_col]] %in% target_times, ]
  
  if (nrow(df_filtered) == 0) return(res)
  
  for (t in target_times) {
    sub_df <- df_filtered[df_filtered[[time_col]] == t, ]
    
    sub_df$model_val <- suppressWarnings(as.numeric(as.character(sub_df[[val_col]])))
    
    if(!("CompareGrp" %in% colnames(sub_df))) {
        sub_df$CompareGrp <- sub_df[[compare_col]]
    }
    if(!("dataset_name" %in% colnames(sub_df))) {
        sub_df$dataset_name <- df_meta$dataset_name[match(sub_df$sample_id, rownames(df_meta))]
    }
    if(!("n_of_reads" %in% colnames(sub_df))) {
        sub_df$n_of_reads <- df_meta$n_of_reads[match(sub_df$sample_id, rownames(df_meta))]
    }
    
    sub_df$n_of_reads <- as.numeric(sub_df$n_of_reads)
    sub_df$days_num <- as.numeric(sub_df$days_num)
    
    # Merge Pre_FMT_Richness
    sub_df <- merge(sub_df, df_pre_richness, by = "subject_id", all.x = TRUE)
    
    # Remove rows with NA in required covariates
    if (val_col == "diversity_shannon") {
      sub_df <- sub_df[!is.na(sub_df$model_val) & !is.na(sub_df$CompareGrp) & !is.na(sub_df$n_of_reads) & !is.na(sub_df$days_num) & sub_df$n_of_reads > 0, ]
    } else {
      sub_df <- sub_df[!is.na(sub_df$model_val) & !is.na(sub_df$CompareGrp) & !is.na(sub_df$n_of_reads) & !is.na(sub_df$days_num) & sub_df$n_of_reads > 0 & !is.na(sub_df$Pre_FMT_Richness), ]
    }
    
    if (nrow(sub_df) < 3 || length(unique(sub_df$CompareGrp)) < 2) {
      res <- rbind(res, data.frame(Timepoint = t, Comparison = "Insufficient Data", P_Value = NA))
      next
    }
    
    sub_df$scaled_reads <- as.numeric(scale(log(sub_df$n_of_reads)))
    sub_df$scaled_time <- as.numeric(scale(sub_df$days_num))
    sub_df$scaled_richness <- as.numeric(scale(sub_df$Pre_FMT_Richness))
    
    has_grade3 <- any(grepl("irAEs", sub_df$CompareGrp)) || compare_col == "grade3"
    use_dataset <- !has_grade3 && length(unique(sub_df$dataset_name)) > 1
    
    if (val_col == "diversity_shannon") {
      formula_str <- if(use_dataset) {
          "model_val ~ CompareGrp + dataset_name + scaled_reads + scaled_time"
      } else {
          "model_val ~ CompareGrp + scaled_reads + scaled_time"
      }
    } else {
      formula_str <- if(use_dataset) {
          "model_val ~ CompareGrp + dataset_name + scaled_reads + scaled_time + scaled_richness"
      } else {
          "model_val ~ CompareGrp + scaled_reads + scaled_time + scaled_richness"
      }
    }
    
    if (val_col %in% c("Lost", "Donor")) {
      model <- MASS::glm.nb(as.formula(formula_str), data = sub_df)
    } else {
      model <- lm(as.formula(formula_str), data = sub_df)
    }
    
    object_emmeans <- emmeans(model, ~ CompareGrp)
    contrasts_by_visit <- contrast(object_emmeans, method = "pairwise", adjust = "none")
    df_pvals <- as.data.frame(contrasts_by_visit)
    
    for(i in 1:nrow(df_pvals)) {
      res <- rbind(res, data.frame(
        Timepoint = t,
        Comparison = as.character(df_pvals$contrast[i]),
        P_Value = df_pvals$p.value[i]
      ))
    }
  }
  return(res)
}

# --- PDF Plotting Starts ---
pdf(out_pdf, width=8, height=6)

cat("Starting #1 Bray-Curtis to Donor...\n")
# --- #1 Bray-Curtis to Donor Delta ---
otumat <- t(as(otu_table(ps), "matrix"))
bray_dist_matrix <- as.matrix(vegdist(otumat, method = "bray"))

df_1 <- df_meta[!grepl("No_measure", df_meta$group), ]

bray_delta_list <- list()
for (i in 1:nrow(df_1)) {
  sid <- rownames(df_1)[i]
  subj <- df_1$subject_id[i]
  d_id <- df_1$donor_name[i]
  
  if (is.na(d_id) || !(d_id %in% rownames(bray_dist_matrix))) next
  
  dist_val <- bray_dist_matrix[sid, d_id]
  
  b_idx <- which(df_1$subject_id == subj & df_1$group %in% c("pre-FMT", "pre-FMT-R", "pre-FMT-NR"))
  dist_base <- NA
  if (length(b_idx) > 0) {
    b_id <- rownames(df_1)[b_idx[1]]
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

df_bray$Timepoint <- sapply(df_bray$days_num, assign_timepoint)
df_bray$Timepoint[df_bray$group %in% c("pre-FMT-R", "pre-FMT-NR")] <- "Baseline"

df_bray <- df_bray[!is.na(df_bray$Timepoint), ]
df_bray$target_day <- ifelse(df_bray$Timepoint == "Baseline", 0, target_days[df_bray$Timepoint])
df_bray$dist_to_target <- abs(df_bray$days_num - df_bray$target_day)

df_bray <- df_bray %>%
  group_by(subject_id, Timepoint) %>%
  slice_min(dist_to_target, n = 1, with_ties = FALSE) %>%
  ungroup()

df_bray$Response <- factor(ifelse(grepl("-R$|^R$", df_bray$group), "R", "NR"), levels=c("R", "NR"))
df_bray$Timepoint <- factor(df_bray$Timepoint, levels=time_levels)

df_bray$dataset_name <- df_meta$dataset_name[match(df_bray$sample_id, rownames(df_meta))]
df_bray$n_of_reads <- df_meta$n_of_reads[match(df_bray$sample_id, rownames(df_meta))]

df_bray$n_of_reads <- as.numeric(df_bray$n_of_reads)
df_bray$days_num <- as.numeric(df_bray$days_num)

df_bray <- df_bray[!is.na(df_bray$n_of_reads) & !is.na(df_bray$days_num) & df_bray$n_of_reads > 0, ]

df_bray$scaled_reads <- as.numeric(scale(log(df_bray$n_of_reads)))
df_bray$scaled_time <- as.numeric(scale(df_bray$days_num))

# #1 Lineplot
df_bray_line <- df_bray[df_bray$Timepoint %in% time_levels, ]
df_bray_line$Timepoint <- factor(df_bray_line$Timepoint, levels=time_levels)

p1_line <- ggplot(df_bray_line, aes(x = Timepoint, y = bray_delta, group = subject_id, color = Response)) +
  geom_hline(yintercept = 0, linetype="dashed", color="gray50") +
  geom_line(alpha=0.3) +
  stat_summary(aes(group=Response), fun.data=mean_sd, geom="line", linewidth=1.5) +
  stat_summary(aes(group=Response), fun.data=mean_sd, geom="errorbar", width=0.2, linewidth=1) +
  stat_summary(aes(group=Response), fun.data=mean_sd, geom="point", size=3) +
  facet_wrap(~Response) +
  theme_bw() +
  scale_color_manual(values=c("R"="blue", "NR"="red")) +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  labs(title="#1 Bray-Curtis Delta_Figure2B", y="Δ Bray-Curtis dissimilarity to donor")
print(p1_line)

# Run timepoint-specific model for Bray-Curtis
df_bray_line$sample_id <- rownames(df_bray_line)
if(is.null(df_bray_line$sample_id)) {
  # in case rownames is NULL or lost, generate it or grab from original df
  df_bray_line$sample_id <- paste0("sample_", 1:nrow(df_bray_line))
}

model_results[["#1_Bray_Delta_by_Time"]] <- run_model(df_bray_line, "bray_delta", "Response", "Timepoint", "#1")

# --- Function for Sections 2-7 ---
prep_df <- function(val_col, group_filter, baseline_groups, compare_col, compare_levels) {
  df_sub <- df_meta[df_meta$group %in% group_filter, ]
  df_sub$val <- suppressWarnings(as.numeric(as.character(df_sub[[val_col]])))
  
  df_sub$Timepoint <- sapply(df_sub$days_num, assign_timepoint)
  df_sub$Timepoint[df_sub$group %in% baseline_groups] <- "Baseline"
  df_sub <- df_sub[!is.na(df_sub$Timepoint) & df_sub$Timepoint %in% time_levels, ]
  
  df_sub$target_day <- ifelse(df_sub$Timepoint == "Baseline", 0, target_days[df_sub$Timepoint])
  df_sub$dist_to_target <- abs(df_sub$days_num - df_sub$target_day)
  df_sub$dist_to_target[is.na(df_sub$dist_to_target)] <- 0
  
  df_sub <- df_sub %>%
    group_by(subject_id, Timepoint) %>%
    slice_min(dist_to_target, n = 1, with_ties = FALSE) %>%
    ungroup()
  
  df_sub$Timepoint <- factor(df_sub$Timepoint, levels=time_levels)
  df_sub$CompareGrp <- df_sub[[compare_col]]
  
  if(compare_col == "ResponseMapped") {
      df_sub$CompareGrp <- factor(ifelse(grepl("-R$|^R$", df_sub$group), "R", "NR"), levels=c("R", "NR"))
  } else if (compare_col == "grade3") {
      df_sub$CompareGrp <- factor(df_sub$CompareGrp, levels=c("No G3 irAEs", "G3 irAEs"))
  }
  
  return(df_sub)
}

plot_line <- function(df, title, y_label, color_vals) {
  p <- ggplot(df, aes(x = Timepoint, y = val, group = subject_id, color = CompareGrp)) +
    geom_line(alpha=0.3) +
    stat_summary(aes(group=CompareGrp), fun.data=mean_sd, geom="line", linewidth=1.5) +
    stat_summary(aes(group=CompareGrp), fun.data=mean_sd, geom="errorbar", width=0.2, linewidth=1) +
    facet_wrap(~CompareGrp) +
    theme_bw() +
    scale_color_manual(values=color_vals) +
    theme(axis.text.x = element_text(angle=45, hjust=1), legend.position="none") +
    labs(title=title, y=y_label)
    
  if (y_label %in% c("Strain Sharing Rate", "DoSER")) {
      p <- p + coord_cartesian(ylim=c(0, 1))
  }
  return(p)
}

# --- Sections 2-4: R vs NR ---
groups_2_4 <- c("pre-FMT-R", "pre-FMT-NR", "R", "NR")
base_2_4 <- c("pre-FMT-R", "pre-FMT-NR")
cols_r_nr <- c("R"="blue", "NR"="red")

cat("Starting #2-4...\n")
df2 <- prep_df("strain_sharing_rate", groups_2_4, base_2_4, "ResponseMapped", c("R", "NR"))
print(plot_line(df2, "#2 Strain sharing rate (R vs NR)_Figure2C", "Strain Sharing Rate", cols_r_nr))
model_results[["#2_SSR_R_vs_NR"]] <- run_model(df2, "val", "group", "Timepoint", "#2")

df3 <- prep_df("DoSER", groups_2_4, base_2_4, "ResponseMapped", c("R", "NR"))
print(plot_line(df3, "#3 DoSER (R vs NR)_Figure2D", "DoSER", cols_r_nr))
model_results[["#3_DoSER_R_vs_NR"]] <- run_model(df3, "val", "group", "Timepoint", "#3")

df4 <- prep_df("Lost", groups_2_4, base_2_4, "ResponseMapped", c("R", "NR"))
print(plot_line(df4, "#4 Lost (R vs NR)__Figure2E", "Lost", cols_r_nr))
model_results[["#4_Lost_R_vs_NR"]] <- run_model(df4, "val", "group", "Timepoint", "#4")

# --- Sections 5-7: G3 irAEs ---
groups_5_7 <- unique(df_meta$group)
base_5_7 <- c("pre-FMT-R", "pre-FMT-NR", "No_measure_pre-FMT")
cols_iraes <- c("No G3 irAEs"="#8E44AD", "G3 irAEs"="#E67E22")

cat("Starting #5-7...\n")
df5 <- prep_df("strain_sharing_rate", groups_5_7, base_5_7, "grade3", c("No G3 irAEs", "G3 irAEs"))
df5 <- df5[df5$CompareGrp %in% names(cols_iraes), ]
print(plot_line(df5, "#5 Strain sharing rate (irAEs)_Extended_Data_Figure7C", "Strain Sharing Rate", cols_iraes))
model_results[["#5_SSR_irAEs"]] <- run_model(df5, "val", "grade3", "Timepoint", "#5")

df6 <- prep_df("DoSER", groups_5_7, base_5_7, "grade3", c("No G3 irAEs", "G3 irAEs"))
df6 <- df6[df6$CompareGrp %in% names(cols_iraes), ]
print(plot_line(df6, "#6 DoSER (irAEs)_Extended_Data_Figure7C", "DoSER", cols_iraes))
model_results[["#6_DoSER_irAEs"]] <- run_model(df6, "val", "grade3", "Timepoint", "#6")

df7 <- prep_df("Lost", groups_5_7, base_5_7, "grade3", c("No G3 irAEs", "G3 irAEs"))
df7 <- df7[df7$CompareGrp %in% names(cols_iraes), ]
print(plot_line(df7, "#7 Lost (irAEs)_Extended_Data_Figure7D", "Lost", cols_iraes))
model_results[["#7_Lost_irAEs"]] <- run_model(df7, "val", "grade3", "Timepoint", "#7")

# --- Section #8: Shannon Diversity (Exclude No_measure) ---
df8_meta <- df_meta[!grepl("No_measure", df_meta$group) & df_meta$group %in% c("pre-FMT-R", "pre-FMT-NR", "R", "NR", "DN"), ]
df8_patients <- df8_meta[df8_meta$group != "DN", ]

df8_patients$Timepoint <- sapply(df8_patients$days_num, assign_timepoint)
df8_patients$Timepoint[df8_patients$group %in% c("pre-FMT-R", "pre-FMT-NR")] <- "Baseline"
df8_patients <- df8_patients[!is.na(df8_patients$Timepoint) & df8_patients$Timepoint %in% time_levels, ]

df8_patients$target_day <- ifelse(df8_patients$Timepoint == "Baseline", 0, target_days[df8_patients$Timepoint])
df8_patients$dist_to_target <- abs(df8_patients$days_num - df8_patients$target_day)

df8_patients <- df8_patients %>%
  group_by(subject_id, Timepoint) %>%
  slice_min(dist_to_target, n = 1, with_ties = FALSE) %>%
  ungroup()

df8_donors <- df8_meta[df8_meta$group == "DN", ]
df8_donors_med <- df8_donors %>%
  group_by(subject_id, dataset_name) %>%
  summarize(diversity_shannon = median(diversity_shannon, na.rm=TRUE), group="DN", .groups="drop") %>%
  mutate(Timepoint = "Donor", subject_id = paste0("Donor_", dataset_name, "_", subject_id))

df8_combined <- bind_rows(
  df8_donors_med %>% dplyr::select(subject_id, Timepoint, diversity_shannon, dataset_name, group),
  df8_patients %>% dplyr::select(subject_id, Timepoint, diversity_shannon, dataset_name, group)
)
df8_combined <- df8_combined[df8_combined$Timepoint %in% c("Donor", time_levels), ]
df8_combined$Timepoint <- factor(df8_combined$Timepoint, levels=c("Donor", time_levels))
df8_combined$PlotGrp <- factor(ifelse(df8_combined$Timepoint == "Donor", df8_combined$dataset_name, ifelse(grepl("-R$|^R$", df8_combined$group), "R", "NR")))

colors_8 <- c("R"="blue", "NR"="red", 
              "BaruchE_2020"="#8B908F", "DavarD_2021"="#D4EFDF", "LUMINATE"="#EDBB99", 
              "MIMIC"="#F5B7B1", "PERFORM"="#D7BDE2", "TACITO"="#F9E79F")

p8 <- ggplot(df8_combined, aes(x = Timepoint, y = diversity_shannon)) +
  geom_jitter(aes(color=PlotGrp), width=0.2, alpha=0.7, size=1.5) +
  stat_summary(aes(group=1), fun.data=mean_sd, geom="line", color="grey", linewidth=1.2) +
  stat_summary(aes(group=1), fun.data=mean_sd, geom="errorbar", color="grey", width=0.2, linewidth=1.2) +
  theme_bw() +
  scale_color_manual(values=colors_8) +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  labs(title="#8 Shannon Diversity_Extended_Data_Figure5D", y="Shannon")
print(p8)

# Add mapped column to df8_patients
df8_patients$PlotGrp <- factor(ifelse(grepl("-R$|^R$", df8_patients$group), "R", "NR"))
model_results[["#8_Shannon_R_vs_NR"]] <- run_model(df8_patients, "diversity_shannon", "PlotGrp", "Timepoint", "#8")

# --- Section #9: Shannon Diversity (All groups, grade3) ---
df9_patients <- df_meta[df_meta$group != "DN" & df_meta$group != "DN_No_measure", ]
df9_patients$Timepoint <- sapply(df9_patients$days_num, assign_timepoint)
df9_patients$Timepoint[df9_patients$group %in% c("pre-FMT-R", "pre-FMT-NR", "No_measure_pre-FMT")] <- "Baseline"
df9_patients <- df9_patients[!is.na(df9_patients$Timepoint) & df9_patients$Timepoint %in% time_levels, ]

df9_patients$target_day <- ifelse(df9_patients$Timepoint == "Baseline", 0, target_days[df9_patients$Timepoint])
df9_patients$dist_to_target <- abs(df9_patients$days_num - df9_patients$target_day)
df9_patients$dist_to_target[is.na(df9_patients$dist_to_target)] <- 0

df9_patients <- df9_patients %>%
  group_by(subject_id, Timepoint) %>%
  slice_min(dist_to_target, n = 1, with_ties = FALSE) %>%
  ungroup()

df9_donors <- df_meta[df_meta$group %in% c("DN", "DN_No_measure"), ]
df9_donors_med <- df9_donors %>%
  group_by(subject_id, dataset_name) %>%
  summarize(diversity_shannon = median(diversity_shannon, na.rm=TRUE), grade3 = "Donor", .groups="drop") %>%
  mutate(Timepoint = "Donor", subject_id = paste0("Donor_", dataset_name, "_", subject_id))

df9_combined <- bind_rows(
  df9_donors_med %>% dplyr::select(subject_id, Timepoint, diversity_shannon, dataset_name, grade3),
  df9_patients %>% dplyr::select(subject_id, Timepoint, diversity_shannon, dataset_name, grade3)
)
df9_combined$grade3[is.na(df9_combined$grade3)] <- "Unknown"

df9_combined <- df9_combined[df9_combined$Timepoint %in% c("Donor", time_levels), ]
df9_combined$Timepoint <- factor(df9_combined$Timepoint, levels=c("Donor", time_levels))
df9_combined$PlotGrp <- factor(ifelse(df9_combined$Timepoint == "Donor", df9_combined$dataset_name, df9_combined$grade3))

colors_9 <- c("No G3 irAEs"="#8E44AD", "G3 irAEs"="#E67E22", "Unknown"="black",
              "BaruchE_2020"="#8B908F", "DavarD_2021"="#D4EFDF", "LUMINATE"="#EDBB99", 
              "MIMIC"="#F5B7B1", "PERFORM"="#D7BDE2", "TACITO"="#F9E79F")

p9 <- ggplot(df9_combined, aes(x = Timepoint, y = diversity_shannon)) +
  geom_jitter(aes(color=PlotGrp), width=0.2, alpha=0.7, size=1.5) +
  stat_summary(aes(group=1), fun.data=mean_sd, geom="line", color="grey", linewidth=1.2) +
  stat_summary(aes(group=1), fun.data=mean_sd, geom="errorbar", color="grey", width=0.2, linewidth=1.2) +
  theme_bw() +
  scale_color_manual(values=colors_9) +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  labs(title="#9 Shannon Diversity (irAEs)_Extended_Data_Figure7A", y="Shannon")
print(p9)

df9_patients$PlotGrp <- factor(df9_patients$grade3, levels=c("No G3 irAEs", "G3 irAEs"))
model_results[["#9_Shannon_irAEs"]] <- run_model(df9_patients, "diversity_shannon", "PlotGrp", "Timepoint", "#9")


# --- Section #10: PRIMM Dataset ---
cat("Starting #10...\n")
# set your directory
df_primm <- read.csv("prim_placebo.csv")
df_primm$Timepoint <- sapply(df_primm$time_since_IO, assign_timepoint)
df_primm$Timepoint[df_primm$timepoint == "T1" | df_primm$Lost == 0] <- "Baseline"
df_primm <- df_primm[!is.na(df_primm$Timepoint) & df_primm$Timepoint %in% time_levels, ]

df_primm$target_day <- ifelse(df_primm$Timepoint == "Baseline", 0, target_days[df_primm$Timepoint])
df_primm$dist_to_target <- abs(df_primm$time_since_IO - df_primm$target_day)
df_primm$dist_to_target[is.na(df_primm$dist_to_target)] <- 0

df_primm <- df_primm %>%
  group_by(patientid, Timepoint) %>%
  slice_min(dist_to_target, n = 1, with_ties = FALSE) %>%
  ungroup()

df_primm$Timepoint <- factor(df_primm$Timepoint, levels=time_levels)
df_primm$Response <- factor(ifelse(tolower(df_primm$ORR) == "yes", "R", "NR"), levels=c("R", "NR"))

p10 <- ggplot(df_primm, aes(x = Timepoint, y = Lost, group=patientid, color=Response)) +
  geom_line(alpha=0.3) +
  stat_summary(aes(group=Response), fun.data=mean_sd, geom="line", linewidth=1.5) +
  stat_summary(aes(group=Response), fun.data=mean_sd, geom="errorbar", width=0.2, linewidth=1) +
  facet_wrap(~Response) +
  theme_bw() +
  scale_color_manual(values=c("R"="blue", "NR"="red")) +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  labs(title="#10 PRIMM Loss Count", y="Lost")
print(p10)

# --- Section #11: TACITO Dataset ---
cat("Starting #11...\n")
# set your directory
df_tacito <- read.csv("tacito_placebo.csv")
df_tacito$Timepoint <- sapply(df_tacito$time_point, assign_timepoint)
df_tacito$Timepoint[df_tacito$time_point == 0 | df_tacito$Lost == 0] <- "Baseline"
df_tacito <- df_tacito[!is.na(df_tacito$Timepoint) & df_tacito$Timepoint %in% time_levels, ]

df_tacito$target_day <- ifelse(df_tacito$Timepoint == "Baseline", 0, target_days[df_tacito$Timepoint])
df_tacito$dist_to_target <- abs(df_tacito$time_point - df_tacito$target_day)
df_tacito$dist_to_target[is.na(df_tacito$dist_to_target)] <- 0

df_tacito <- df_tacito %>%
  group_by(subject_id, Timepoint) %>%
  slice_min(dist_to_target, n = 1, with_ties = FALSE) %>%
  ungroup()

df_tacito$Timepoint <- factor(df_tacito$Timepoint, levels=time_levels)
df_tacito$Response <- factor(df_tacito$response_status, levels=c("R", "NR"))

p11 <- ggplot(df_tacito, aes(x = Timepoint, y = Lost, group=subject_id, color=Response)) +
  geom_line(alpha=0.3) +
  stat_summary(aes(group=Response), fun.data=mean_sd, geom="line", linewidth=1.5) +
  stat_summary(aes(group=Response), fun.data=mean_sd, geom="errorbar", width=0.2, linewidth=1) +
  facet_wrap(~Response) +
  theme_bw() +
  scale_color_manual(values=c("R"="blue", "NR"="red")) +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  labs(title="#11 TACITO Loss Count", y="Lost")
print(p11)

dev.off()

wb <- createWorkbook()
for (sheet_name in names(model_results)) {
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, model_results[[sheet_name]])
}
saveWorkbook(wb, out_xlsx, overwrite = TRUE)