library(readxl)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(gridExtra)

# File paths
# set your directory
metadata_file <- "metadata.xlsx"
out_pdf_1month <- "correlation_lr_ssr_doser_1month.pdf"

# 1. Load data
md <- read_excel(metadata_file, sheet = "metadata")

# 2. Filter and summarize baseline by subject
df_pre <- md %>%
  filter(group %in% c("pre-FMT-R", "pre-FMT-NR")) %>%
  mutate(
    diversity_shannon = as.numeric(diversity_shannon),
    observed = as.numeric(observed)
  ) %>%
  group_by(subject_id) %>%
  summarise(
    diversity_shannon = median(diversity_shannon, na.rm = TRUE),
    observed = median(observed, na.rm = TRUE)
  ) %>%
  ungroup()

# 3. Plotting colors
my_colors <- c("R" = "blue", "NR" = "red")

# 4. Custom function for scatter plot
make_scatter_plot <- function(data, x_col, y_col, x_label, y_label, sub_title) {
  d_plot <- data %>% filter(!is.na(.data[[x_col]]) & !is.na(.data[[y_col]]) & is.finite(.data[[x_col]]) & is.finite(.data[[y_col]]))
  
  res_R <- cor.test(d_plot[d_plot$response_status == "R", ][[x_col]], d_plot[d_plot$response_status == "R", ][[y_col]], method = "spearman", exact = FALSE)
  res_NR <- cor.test(d_plot[d_plot$response_status == "NR", ][[x_col]], d_plot[d_plot$response_status == "NR", ][[y_col]], method = "spearman", exact = FALSE)
  
  fmt_p <- function(p) {
    if (p < 0.001) "p<0.001" else sprintf("p=%.3f", p)
  }
  
  annot_text <- sprintf("R: r=%.2f, %s\nNR: r=%.2f, %s", 
                        res_R$estimate, fmt_p(res_R$p.value), 
                        res_NR$estimate, fmt_p(res_NR$p.value))
  
  p <- ggplot(d_plot, aes_string(x = x_col, y = y_col, color = "response_status")) +
    geom_point(size = 2.5, alpha = 0.5) + geom_smooth(method = "lm", se = FALSE, linewidth = 1) +
    scale_color_manual(values = my_colors)
    
  p + labs(subtitle = sub_title, x = x_label, y = y_label, color = "Response") +
    theme_classic(base_size = 14) + theme(legend.position = "bottom", aspect.ratio = 1, plot.subtitle = element_text(face="bold")) +
    annotate("text", x = -Inf, y = Inf, label = annot_text, hjust = -0.1, vjust = 1.0, size = 5)
}

# 5. 1 month landmark analysis

df_post_1m <- md %>%
  filter(group %in% c("R", "NR")) %>%
  mutate(
    timepoint_days = as.numeric(timepoint_days),
    percent_lost = as.numeric(percent_lost),
    strain_sharing_rate = as.numeric(strain_sharing_rate),
    DoSER = as.numeric(DoSER)
  ) %>%
  filter(!is.na(timepoint_days)) %>%
  filter(timepoint_days >= 20 & timepoint_days <= 40) %>%
  group_by(subject_id) %>%
  mutate(diff_30 = abs(timepoint_days - 30)) %>%
  slice_min(order_by = diff_30, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(subject_id, percent_lost, strain_sharing_rate, DoSER, response_status = group) %>%
  mutate(response_status = factor(response_status, levels = c("R", "NR")))

df_subject_1m <- df_post_1m %>%
  left_join(df_pre, by = "subject_id")

cat("\nNumber of 1-month post-FMT subjects:", nrow(df_subject_1m), "\n")

plots_1m <- list()
plots_1m[[1]] <- make_scatter_plot(df_subject_1m, "strain_sharing_rate", "percent_lost", "Strain sharing rate", "Loss rate (%)", "Loss rate (%) ~ SSR")
plots_1m[[2]] <- make_scatter_plot(df_subject_1m, "DoSER", "percent_lost", "DoSER", "Loss rate (%)", "Loss rate (%) ~ DoSER")
plots_1m[[3]] <- make_scatter_plot(df_subject_1m, "diversity_shannon", "strain_sharing_rate", "Baseline Shannon", "Strain sharing rate", "SSR ~ Baseline Shannon")
plots_1m[[4]] <- make_scatter_plot(df_subject_1m, "diversity_shannon", "DoSER", "Baseline Shannon", "DoSER", "DoSER ~ Baseline Shannon")
plots_1m[[5]] <- make_scatter_plot(df_subject_1m, "diversity_shannon", "percent_lost", "Baseline Shannon", "Loss rate (%)", "Loss rate (%) ~ Baseline Shannon")
plots_1m[[6]] <- make_scatter_plot(df_subject_1m, "observed", "strain_sharing_rate", "Baseline SGB richness", "Strain sharing rate", "SSR ~ Baseline SGB richness")
plots_1m[[7]] <- make_scatter_plot(df_subject_1m, "observed", "DoSER", "Baseline SGB richness", "DoSER", "DoSER ~ Baseline SGB richness")
plots_1m[[8]] <- make_scatter_plot(df_subject_1m, "observed", "percent_lost", "Baseline SGB richness", "Loss rate (%)", "Loss rate (%) ~ Baseline SGB richness")

pdf(out_pdf_1month, width = 16, height = 12)
do.call(grid.arrange, c(plots_1m, ncol = 3))
dev.off()