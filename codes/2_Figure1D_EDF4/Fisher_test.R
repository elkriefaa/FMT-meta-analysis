library(readxl)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)
library(stringr)
library(scales)
library(tools)

# File paths
# set your directory
metadata_path <- "metadata.xlsx"
out_pdf <- "Fisher_test.pdf"

# Read data
data_raw <- read_excel(metadata_path, sheet = "patient_level")

# Helper function: Fisher test and bar chart
plot_fisher <- function(df, group_col, fill_col = "Response status", title_prefix, levels_order = NULL, fill_colors = c("R" = "blue", "NR" = "red", "Yes" = "#CD5C5C", "No" = "#3CB371")) {
    
    # 1. Remove missing and empty values for all target columns (exclude independently for each analysis)
    df_clean <- df %>%
        filter(!is.na(!!sym(group_col)), str_trim(as.character(!!sym(group_col))) != "",
               !is.na(!!sym(fill_col)), str_trim(as.character(!!sym(fill_col))) != "")
               
    # Explicitly remove NA or unclear values from the result variables (Response / irAE)
    if (fill_col == "Response status") {
        df_clean <- df_clean %>% filter(!!sym(fill_col) %in% c("R", "NR"))
    } else if (grepl("Grade 3", fill_col, ignore.case=TRUE)) {
        df_clean <- df_clean %>% filter(!!sym(fill_col) %in% c("Yes", "No"))
    }

    if (!is.null(levels_order)) {
        # Keep only levels that are in the data to avoid empty bars
        valid_levels <- levels_order[levels_order %in% unique(df_clean[[group_col]])]
        df_clean[[group_col]] <- factor(df_clean[[group_col]], levels = valid_levels)
        df_clean <- df_clean %>% filter(!is.na(!!sym(group_col)))
    } else {
        df_clean[[group_col]] <- factor(df_clean[[group_col]])
    }
    
    # Ensure fill_col is a factor
    if (fill_col == "Response status") {
        df_clean[[fill_col]] <- factor(df_clean[[fill_col]], levels = intersect(c("R", "NR"), unique(df_clean[[fill_col]])))
    } else if (grepl("Grade 3", fill_col, ignore.case=TRUE)) {
        df_clean[[fill_col]] <- factor(df_clean[[fill_col]], levels = intersect(c("No", "Yes"), unique(df_clean[[fill_col]])))
    } else {
        df_clean[[fill_col]] <- factor(df_clean[[fill_col]])
    }

    group_summary <- df_clean %>%
        group_by(!!sym(group_col), !!sym(fill_col)) %>%
        summarise(count = n(), .groups = "drop") %>%
        group_by(!!sym(group_col)) %>%
        mutate(percentage = count / sum(count)) %>%
        ungroup()

    tab <- table(df_clean[[group_col]], df_clean[[fill_col]])
    pvalue_text <- round(fisher.test(tab, simulate.p.value = TRUE)$p.value, 4)


    cat(paste0("[PLOT] ", title_prefix, " / Fisher's exact P: ", pvalue_text, "\n"))

    p <- ggplot(group_summary, aes(x = !!sym(group_col), y = count, fill = !!sym(fill_col))) +
        geom_bar(stat = "identity", position = "fill") +
        geom_text(aes(label = paste("n =", count, "\n", scales::percent(percentage, accuracy = 0.1))),
            position = position_fill(vjust = 0.5), color = "white", size = 3.5
        ) +
        labs(
            title = paste(title_prefix, "\nFisher's exact P:", pvalue_text),
            x = tools::toTitleCase(gsub("_", " ", group_col)),
            y = "Proportion (%)",
            fill = tools::toTitleCase(gsub("_", " ", fill_col))
        ) +
        scale_y_continuous(labels = scales::percent) +
        scale_fill_manual(values = fill_colors) +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))

    print(p)
}

# Analysis function
run_all_comparisons <- function(data, dataset_name) {
    
    # Sex
    data <- data %>%
        mutate(sex_group = Sex)
    
    
    # BMI
    data <- data %>%
        mutate(BMI_num = as.numeric(BMI),
               bmi_group = case_when(
                   BMI_num < 25 ~ "Normal weight",
                   BMI_num >= 25 ~ "Over weight",
                   TRUE ~ NA_character_
               ))
               
    # Age (median) -> Calculate median after excluding NAs
    age_clean <- data %>% filter(!is.na(as.numeric(Age))) %>% pull(Age) %>% as.numeric()
    if (length(age_clean) > 0) {
        age_med <- median(age_clean, na.rm = TRUE)
        data <- data %>%
            mutate(Age_num = as.numeric(Age),
                   age_group = case_when(
                       Age_num > age_med ~ "High",
                       Age_num <= age_med ~ "Low",
                       TRUE ~ NA_character_
                   ))
        cat(paste0("[", dataset_name, "] Calculated Median Age: ", age_med, "\n"))
    } else {
        age_med <- "NA"
    }
               
    # Number of FMT
    fmt_col <- grep("Number of FMT|Number_of_FMT", names(data), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(fmt_col)) {
        data <- data %>%
            mutate(fmt_group = case_when(
                tolower(str_trim(as.character(!!sym(fmt_col)))) == "single" ~ "Single",
                tolower(str_trim(as.character(!!sym(fmt_col)))) %in% c("multiple", "multi") ~ "Multiple",
                TRUE ~ NA_character_
            ))
    }
    
    # Line of therapy
    line_col <- grep("Line of therapy", names(data), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(line_col)) {
        data <- data %>%
            mutate(line_group = case_when(
                tolower(str_trim(as.character(!!sym(line_col)))) %in% c("naïve", "naive") ~ "1st line",
                tolower(str_trim(as.character(!!sym(line_col)))) == "refractory" ~ "2nd line",
                TRUE ~ NA_character_
            ))
    }

    # Donor type
    donor_col <- grep("Donor_type", names(data), ignore.case = TRUE, value = TRUE)[1]
    
    # Grade 3+ irAE
    irae_col <- grep("Grade 3\\+", names(data), value = TRUE)[1]

    # --- Response status analysis ---
    if ("Response status" %in% names(data)) {
        cat("\n-- Vs Response status --\n")
        plot_fisher(data, "sex_group", "Response status", paste(dataset_name, "- Response by Sex"), c("Male", "Female"))
        plot_fisher(data, "bmi_group", "Response status", paste(dataset_name, "- Response by BMI"), c("Normal weight", "Over weight"))
        
        if (length(age_clean) > 0) {
            plot_fisher(data, "age_group", "Response status", paste(dataset_name, "- Response by Age"), c("High", "Low"))
        }
        if (!is.na(fmt_col)) plot_fisher(data, "fmt_group", "Response status", paste(dataset_name, "- Response by Number of FMT"), c("Single", "Multiple"))
        if (!is.na(line_col)) plot_fisher(data, "line_group", "Response status", paste(dataset_name, "- Response by Line of therapy"), c("1st line", "2nd line"))
        
        # 1st line only
        if (!is.na(line_col) && !is.na(donor_col)) {
            data_1st <- data %>% filter(tolower(str_trim(as.character(!!sym(line_col)))) %in% c("naïve", "naive"))
            if (nrow(data_1st) > 0) {
                plot_fisher(data_1st, donor_col, "Response status", paste(dataset_name, "- Response by Donor (1st line)"), NULL)
            }
        }
        
        # Grade 3+ irAE vs Response
        if (!is.na(irae_col)) {
            plot_fisher(data, irae_col, "Response status", paste(dataset_name, "- Response by Grade 3+ irAE"), c("No", "Yes"))
        }
    }

    # --- Grade 3+ irAE analysis ---
    if (!is.na(irae_col)) {
        cat("\n-- Vs Grade 3+ irAE --\n")
        
        plot_fisher(data, "sex_group", irae_col, paste(dataset_name, "- irAE by Sex"), c("Male", "Female"))
        plot_fisher(data, "bmi_group", irae_col, paste(dataset_name, "- irAE by BMI"), c("Normal weight", "Over weight"))
        
        if (length(age_clean) > 0) {
            plot_fisher(data, "age_group", irae_col, paste(dataset_name, "- irAE by Age"), c("High", "Low"))
        }
        if (!is.na(fmt_col)) plot_fisher(data, "fmt_group", irae_col, paste(dataset_name, "- irAE by Number of FMT"), c("Single", "Multiple"))
        
        
        if (!is.na(line_col) && !is.na(donor_col)) {
            data_1st <- data %>% filter(tolower(str_trim(as.character(!!sym(line_col)))) %in% c("naïve", "naive"))
            if (nrow(data_1st) > 0) {
                plot_fisher(data_1st, donor_col, irae_col, paste(dataset_name, "- irAE by Donor (1st line)"), NULL)
            }
        }
        
        
    }
}

pdf(out_pdf, width = 6, height = 8)
run_all_comparisons(data_raw, "ALL_SAMPLES")
dev.off()