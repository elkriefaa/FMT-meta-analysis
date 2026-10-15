# ============================================================================
# ROBINS-I and ROBINS-II RISK OF BIAS PLOTS
# ============================================================================
library(readxl)
library(dplyr)
library(robvis)
library(ggplot2)
library(cowplot)
# ----------------------------------------------------------------------------
# 1. LOAD DATA
# ----------------------------------------------------------------------------
# set your directory
file_path <- "ROBINS_Grade.xlsx"

# Load ROBINS-I
rob1 <- read_excel(file_path, sheet = "ROBINS-I") %>%
  filter(!is.na(Study), trimws(as.character(Study)) != "") %>%
  mutate(
    Study = trimws(as.character(Study)),
    across(D1:Overall, ~ trimws(as.character(.x))),
    Weight = suppressWarnings(as.numeric(Weight)),
    Weight = ifelse(is.na(Weight) | Weight <= 0, 1, Weight)
  )

# Load ROBINS-II (RoB 2)
rob2 <- read_excel(file_path, sheet = "ROBINS-II") %>%
  filter(!is.na(Study), trimws(as.character(Study)) != "") %>%
  mutate(
    Study = trimws(as.character(Study)),
    across(D1:Overall, ~ trimws(as.character(.x))),
    Weight = suppressWarnings(as.numeric(Weight)),
    Weight = ifelse(is.na(Weight) | Weight <= 0, 1, Weight)
  )

# ----------------------------------------------------------------------------
# 2. ROBINS-I TRAFFIC LIGHT PLOT (with compact legend)
# ----------------------------------------------------------------------------
study_names <- rob1$Study
n_studies <- length(study_names)
n_per_col <- ceiling(n_studies / 2)

rob1_num <- rob1 %>%
  mutate(Study = as.character(seq_len(n()))) %>%
  select(Study, D1:D7, Overall, Weight)

p_rob1_tl <- rob_traffic_light(
  data = rob1_num, tool = "ROBINS-I", colour = "cochrane", psize = 18
) + theme(plot.margin = margin(t = 5, r = 0, b = 5, l = 5))

legend_df <- data.frame(numero = seq_len(n_studies), etude = study_names) %>%
  mutate(
    colonne = ifelse(numero <= n_per_col, 1, 2),
    ligne = ifelse(colonne == 1, numero, numero - n_per_col),
    x = ifelse(colonne == 1, 0.00, 0.53),
    y = n_per_col - ligne + 1,
    texte = paste0(numero, "  ", etude)
  )

p_legend <- ggplot(legend_df, aes(x = x, y = y, label = texte)) +
  geom_text(hjust = 0, vjust = 0.5, size = 2.55, lineheight = 0.90) +
  annotate("text", x = 0, y = n_per_col + 1.0, label = "Studies", hjust = 0, fontface = "bold", size = 3.0) +
  coord_cartesian(xlim = c(0, 1.08), ylim = c(0.3, n_per_col + 1.35), clip = "off") +
  theme_void() +
  theme(plot.margin = margin(t = 4, r = 0, b = 4, l = 2))

p_final1_tl <- plot_grid(p_rob1_tl, p_legend, ncol = 2, rel_widths = c(4.8, 1.15), align = "h", axis = "tb")

print(p_final1_tl)

ggsave("ROBINS_I_traffic_light_right_legend.pdf", p_final1_tl, width = 12.5, height = 7.6, units = "in", device = "pdf")

# ----------------------------------------------------------------------------
# 3. ROBINS-I SUMMARY PLOT
# ----------------------------------------------------------------------------
rob1_summary_data <- rob1 %>% select(Study, D1:D7, Overall, Weight)
p_rob1_sum <- rob_summary(data = rob1_summary_data, tool = "ROBINS-I", overall = TRUE, colour = "cochrane")

print(p_rob1_sum)

ggsave("ROBINS_I_summary.pdf", p_rob1_sum, width = 10, height = 6.3, units = "in", device = "pdf")

# ----------------------------------------------------------------------------
# 4. ROBINS-II (RoB 2) TRAFFIC LIGHT PLOT
# ----------------------------------------------------------------------------
rob2_tl_data <- rob2 %>% select(Study, D1:D5, Overall, Weight)
p_rob2_tl <- rob_traffic_light(data = rob2_tl_data, tool = "ROB2", colour = "cochrane", psize = 18)

print(p_rob2_tl)

rob2_height <- max(3.2, 0.75 * nrow(rob2_tl_data) + 2.3)
ggsave("ROBINS_II_traffic_light.pdf", p_rob2_tl, width = 8.5, height = rob2_height, units = "in", device = "pdf")

# ----------------------------------------------------------------------------
# 5. ROBINS-II (RoB 2) SUMMARY PLOT
# ----------------------------------------------------------------------------
p_rob2_sum <- rob_summary(data = rob2_tl_data, tool = "ROB2", overall = TRUE, colour = "cochrane")

print(p_rob2_sum)

ggsave("ROBINS_II_summary.pdf", p_rob2_sum, width = 9, height = 5.2, units = "in", device = "pdf")