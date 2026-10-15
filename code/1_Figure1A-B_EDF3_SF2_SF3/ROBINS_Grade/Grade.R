# =============================================================================
# GRADE CERTAINTY OF EVIDENCE
# Traffic-light / evidence-profile
# =============================================================================
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)

# 1. Select Excel file
# set your directory
file_path <- "ROBINS_Grade.xlsx"

# 2. Read the "Grade" sheet
grade <- read_excel(file_path, sheet = "Grade") %>%
  filter(!is.na(Outcome), trimws(as.character(Outcome)) != "") %>%
  mutate(across(everything(), ~ trimws(as.character(.x))))

# 3. Prepare data for plotting
outcome_order <- grade$Outcome

grade_long <- grade %>%
  select(Outcome, `Risk of bias`, Inconsistency, Indirectness, Imprecision, `Publication bias`, `Overall certainty`) %>%
  pivot_longer(cols = -Outcome, names_to = "Domain", values_to = "Judgement") %>%
  mutate(
    Outcome = factor(Outcome, levels = rev(outcome_order)),
    Domain = factor(Domain, levels = c("Risk of bias", "Inconsistency", "Indirectness", "Imprecision", "Publication bias", "Overall certainty")),
    Colour_group = case_when(
      Judgement %in% c("Not serious", "Undetected", "High") ~ "Green",
      Judgement %in% c("Serious", "Moderate") ~ "Yellow",
      Judgement == "Low" ~ "Orange",
      Judgement %in% c("Very serious", "Very low", "Strongly suspected") ~ "Red",
      TRUE ~ "Grey"
    ),
    Display = case_when(
      Judgement == "Strongly suspected" ~ "Strongly\nsuspected",
      Judgement == "High" ~ "HIGH",
      Judgement == "Moderate" ~ "MODERATE",
      Judgement == "Low" ~ "LOW",
      Judgement == "Very low" ~ "VERY LOW",
      TRUE ~ Judgement
    )
  )

# 4. Create the plot
p_grade <- ggplot(grade_long, aes(x = Domain, y = Outcome, fill = Colour_group)) +
  geom_tile(colour = "white", linewidth = 1.2, width = 0.98, height = 0.88) +
  geom_text(
    aes(label = Display),
    size = 3.5,
    lineheight = 0.9,
    fontface = ifelse(grade_long$Domain == "Overall certainty", "bold", "plain")
  ) +
  scale_fill_manual(
    values = c("Green" = "#39B54A", "Yellow" = "#FFD966", "Orange" = "#F4B183", "Red" = "#D7191C", "Grey" = "#D9D9D9"),
    guide = "none"
  ) +
  scale_x_discrete(
    position = "top",
    labels = c(
      "Risk of bias" = "Risk of bias",
      "Inconsistency" = "Inconsistency",
      "Indirectness" = "Indirectness",
      "Imprecision" = "Imprecision",
      "Publication bias" = "Publication\nbias",
      "Overall certainty" = "Overall\ncertainty"
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(colour = "black", face = "bold", size = 10, margin = margin(b = 7)),
    axis.text.y = element_text(colour = "black", size = 10, hjust = 1),
    axis.ticks = element_blank(),
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5, margin = margin(b = 12)),
    plot.margin = margin(t = 15, r = 15, b = 15, l = 15)
  ) +
  labs(title = "GRADE certainty of evidence")

print(p_grade)

# 5. Save plots
ggsave(filename = "GRADE_evidence_profile.pdf", plot = p_grade, width = 11.5, height = 5.2, units = "in", device = "pdf")
