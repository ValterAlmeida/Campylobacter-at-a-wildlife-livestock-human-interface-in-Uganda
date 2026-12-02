# **Campylobacter in Uganda**

# Humans:

library(tidyverse)
library(readxl)

# Read and reshape data
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_humans_kraken2.xlsx")
data_long <- data %>%
  pivot_longer(-name, names_to = "Sample", values_to = "Abundance")

# Add group info (clinical or non-clinical)
data_long <- data_long %>%
  mutate(Group = ifelse(Sample %in% colnames(data)[2:100], "Clinical", "Non-clinical"))

# Total abundance per sample
sample_totals <- data_long %>%
  group_by(Sample, Group) %>%
  summarise(Total_Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

# Shapiro-Wilk test for normality
shapiro.test(sample_totals$Total_Abundance[sample_totals$Group == "Clinical"])
shapiro.test(sample_totals$Total_Abundance[sample_totals$Group == "Non-clinical"])

# Because the p-values are extremely small (much less than 0.05), we reject the null hypothesis of the Shapiro-Wilk test — which means the data is not normally distributed in either group.#

# Compare the groups
wilcox.test(Total_Abundance ~ Group, data = sample_totals)

# I used wilcox.test (i.e., the Wilcoxon rank-sum test, also known as the Mann–Whitney U test) because it's a non-parametric alternative to the t-test. It compares the distributions of two independent groups — in your case, clinical vs. non-clinical samples — without assuming that the data is normally distributed.#

#PLOTS:

#Barplot

species_group <- data_long %>%
  group_by(name, Group) %>%
  summarise(Total = sum(Abundance, na.rm = TRUE), .groups = "drop")

ggplot(species_group, aes(x = reorder(name, -Total), y = Total, fill = Group)) +
  geom_bar(stat = "identity", position = "dodge") +
  theme_minimal(base_size = 12) +  # Base font size increased
  coord_flip() +
  labs(x = expression(paste(italic("Campylobacter"), " species")), 
       y = "Total abundance",
       fill = "Human samples") +
  scale_fill_manual(values = c("Clinical" = "#E57373", "Non-clinical" = "#00BCD4")) +
  theme(
    axis.text = element_text(size = 12),  # Axis tick labels
    axis.title = element_text(size = 14),  # Axis titles
    legend.title = element_text(size = 14),  # Legend title
    legend.text = element_text(size = 12),  # Legend items
    axis.text.y = element_text(face = "italic", size = 12)  # Y-axis species names
  )

#### TESTS #####

# Assuming colnames(data)[2:100] are clinical and [101:ncol(data)] are non-clinical
clinical_samples <- colnames(data)[2:100]
non_clinical_samples <- colnames(data)[101:ncol(data)]

# Add Group to data_long
data_long <- data_long %>%
  mutate(Group = case_when(
    Sample %in% clinical_samples ~ "Clinical",
    Sample %in% non_clinical_samples ~ "Non-clinical",
    TRUE ~ "Unknown"
  ))

data_long <- data_long %>%
  mutate(SpeciesType = case_when(
    grepl("jejuni", name, ignore.case = TRUE) ~ "jejuni",
    grepl("coli", name, ignore.case = TRUE) ~ "coli",
    grepl("infans", name, ignore.case = TRUE) ~ "infans",
    TRUE ~ "other"
  ))

highlighted <- data_long %>%
  filter(SpeciesType %in% c("jejuni", "coli", "infans"))

ggplot(highlighted, aes(x = SpeciesType, y = Abundance, color = Group)) +
  geom_jitter(
    position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
    alpha = 0.6, 
    size = 5  # Increased point size
  ) +
  scale_color_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8"),
    guide = guide_legend(override.aes = list(alpha = 1, size = 4))  # Increased legend point size
  ) +
  scale_x_discrete(
    labels = c("coli" = "C. coli", "jejuni" = "C. jejuni", "infans" = "C. infans")
  ) +
  theme_minimal(base_size = 18) +  # Increased base size from 16 to 18
  labs(
    x = NULL,
    y = "Relative abundance (%)",
    color = "Human samples"
  ) +
  theme(
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),  # Increased from 18
    axis.text.x = element_text(size = 18, face = "italic"),  # Increased from 14
    axis.text.y = element_text(size = 16),  # Increased from 14
    legend.title = element_text(size = 18),  # Increased from 16
    legend.text = element_text(size = 16),  # Increased from 14
    panel.grid.major.x = element_blank()
  )

## Positive x Negative samples:

library(tidyverse)
library(readxl)

# Read and reshape data
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_humans_kraken2.xlsx")
data_long <- data %>%                                                                                                                                                   
  pivot_longer(-name, names_to = "Sample", values_to = "Abundance") %>%
  # Add group info (clinical or non-clinical)
  mutate(Group = ifelse(Sample %in% colnames(data)[2:100], "Clinical", "Non-clinical"))

# Target species
target_species <- c("Campylobacter coli", "Campylobacter jejuni", "Candidatus Campylobacter infans")

# Calculate positivity (using >0 as threshold)
results <- data_long %>%
  filter(name %in% target_species) %>%
  mutate(Status = if_else(Abundance > 0, "Positive", "Negative")) %>%
  count(name, Group, Status) %>%
  arrange(name, Group, Status)

# View the results
print(results, n = Inf)

# Optional: Get total sample counts per group for reference
total_samples <- data_long %>%
  distinct(Sample, Group) %>%
  count(Group)
cat("\nTotal samples per group:\n")
print(total_samples)

## Statistics:

library(tidyverse)
library(kableExtra)

# 1. Create a 2x2 contingency table for each species and perform Fisher's test
stat_results <- data_long %>%
  filter(name %in% target_species) %>%
  mutate(Positive = Abundance > 0) %>%
  group_by(name, Group, Positive) %>%
  tally() %>%
  pivot_wider(names_from = Group, values_from = n, values_fill = 0) %>%
  filter(Positive == TRUE) %>% # We only need positive counts for the test
  select(-Positive) %>%
  group_by(name) %>%
  nest() %>%
  mutate(
    # Create contingency tables
    contingency_table = map(data, ~ matrix(c(.x$Clinical, 
                                             first(total_samples$n[total_samples$Group == "Clinical"]) - .x$Clinical,
                                             .x$`Non-clinical`, 
                                             first(total_samples$n[total_samples$Group == "Non-clinical"]) - .x$`Non-clinical`), 
                                           nrow = 2)),
    # Fisher's exact test
    fisher_test = map(contingency_table, ~ fisher.test(.x)),
    # Extract p-values
    p_value = map_dbl(fisher_test, ~ .x$p.value),
    # Calculate odds ratio and confidence intervals
    odds_ratio = map_dbl(fisher_test, ~ .x$estimate),
    ci_lower = map_dbl(fisher_test, ~ .x$conf.int[1]),
    ci_upper = map_dbl(fisher_test, ~ .x$conf.int[2])
  ) %>%
  select(name, p_value, odds_ratio, ci_lower, ci_upper) %>%
  mutate(
    significance = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# 2. View statistical results
print(stat_results, n = Inf)

# 3. Optional: Merge with prevalence data for a comprehensive view
full_results <- results %>%
  pivot_wider(names_from = Status, values_from = n) %>%
  left_join(stat_results, by = "name") %>%
  mutate(
    Prevalence_Clinical = Positive / (Positive + Negative),
    Prevalence_Non_clinical = Negative / (Positive + Negative)
  )

print(full_results, n = Inf)


## Table:

library(tidyverse)
library(kableExtra)

# 1. Define target species and groups
target_species <- c("Campylobacter coli", "Campylobacter jejuni", "Candidatus Campylobacter infans")

# 2. Calculate prevalence
prevalence_data <- data_long %>%
  filter(name %in% target_species) %>%
  group_by(name, Group) %>%
  summarize(
    Positive = sum(Abundance > 0),
    Total = n(),
    Prevalence = sprintf("%.1f%%", 100 * Positive / Total),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from = Group,
    values_from = c(Positive, Total, Prevalence),
    names_glue = "{Group}_{.value}"
  )

# 3. Statistical tests (Fisher's exact tests)
stat_results <- prevalence_data %>%
  group_by(name) %>%
  mutate(
    # Create 2x2 contingency tables: [Pos_Clinical, Neg_Clinical; Pos_NonClinical, Neg_NonClinical]
    contingency_table = list(matrix(
      c(Clinical_Positive, 
        Clinical_Total - Clinical_Positive,
        `Non-clinical_Positive`, 
        `Non-clinical_Total` - `Non-clinical_Positive`),
      nrow = 2
    )),
    # Perform Fisher's exact test
    fisher_test = map(contingency_table, fisher.test),
    # Extract statistics
    p_value = map_dbl(fisher_test, ~ .x$p.value),
    odds_ratio = map_dbl(fisher_test, ~ .x$estimate),
    ci_lower = map_dbl(fisher_test, ~ .x$conf.int[1]),
    ci_upper = map_dbl(fisher_test, ~ .x$conf.int[2]),
    significance = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# 4. Create final table
final_table <- prevalence_data %>%
  left_join(stat_results %>% select(name, p_value, odds_ratio, ci_lower, ci_upper, significance), by = "name") %>%
  mutate(
    `OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", odds_ratio, ci_lower, ci_upper),
    p_value = format.pval(p_value, digits = 2, eps = 0.001)
  ) %>%
  select(
    Species = name,
    `Clinical (Pos/Total)` = Clinical_Positive,
    `Clinical Total` = Clinical_Total,
    `Clinical Prevalence` = Clinical_Prevalence,
    `Non-clinical (Pos/Total)` = `Non-clinical_Positive`,
    `Non-clinical Total` = `Non-clinical_Total`,
    `Non-clinical Prevalence` = `Non-clinical_Prevalence`,
    `P-value` = p_value,
    `OR (95% CI)`,
    ` ` = significance
  )

# 5. Generate publication-ready table
final_table %>%
  kbl(
    caption = "Prevalence and Statistical Comparison of Campylobacter Species. Note: Statistical tests were Fisher's exact tests (two-sided) with odds ratios and 95% confidence intervals.",
    align = c("l", rep("c", 9)),
    booktabs = TRUE
  ) %>%
  kable_styling(
    latex_options = c("hold_position", "striped"),
    full_width = FALSE
  ) %>%
  add_header_above(c(
    " " = 1,
    "Clinical" = 3,
    "Non-clinical" = 3,
    "Statistical Comparison" = 3
  )) %>%
  column_spec(2:4, background = "#f7f7f7") %>%
  column_spec(5:7, background = "#f7f7f7")


################### Improving the plot #########################################
################################################################################
################################################################################


# Load required packages
library(tidyverse)
library(ggpubr)
library(readxl)

# Read your data (modify path as needed)
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_humans_kraken2.xlsx")

# Rename first column to "name"
data <- data %>% rename(name = 1)

# Define clinical and non-clinical samples
clinical_samples <- colnames(data)[2:100]
non_clinical_samples <- colnames(data)[101:ncol(data)]

# Convert to long format
data_long <- data %>%
  pivot_longer(cols = -name, 
               names_to = "Sample", 
               values_to = "Abundance")

# Add Group information
data_long <- data_long %>%
  mutate(Group = case_when(
    Sample %in% clinical_samples ~ "Clinical",
    Sample %in% non_clinical_samples ~ "Non-clinical",
    TRUE ~ "Unknown"
  ))

# Classify Campylobacter species
data_long <- data_long %>%
  mutate(SpeciesType = case_when(
    grepl("jejuni", name, ignore.case = TRUE) ~ "jejuni",
    grepl("coli", name, ignore.case = TRUE) ~ "coli",
    grepl("infans", name, ignore.case = TRUE) ~ "infans",
    TRUE ~ "other"
  ))

# Filter for species of interest
highlighted <- data_long %>%
  filter(SpeciesType %in% c("jejuni", "coli", "infans"))

# Create jitter position with fixed seed for reproducibility
set.seed(123)
pos <- position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8, seed = 123)

# Generate plot with boxplots, vertical lines, and highlighted sample
campy_plot <- ggplot(highlighted, aes(x = SpeciesType, y = Abundance, color = Group)) +
  # Add vertical separation lines between species groups (matching horizontal grid style)
  geom_vline(xintercept = c(1.5, 2.5), 
             color = "gray90", 
             linetype = "solid", 
             linewidth = 0.3) +
  # Add boxplots with semi-transparent fill
  geom_boxplot(
    aes(fill = Group),
    position = position_dodge(width = 0.8),
    alpha = 0.3,
    outlier.shape = NA,
    width = 0.7
  ) +
  # Main jitter points
  geom_jitter(position = pos, alpha = 0.6, size = 5) +
  # Highlight ug347 sample with red border
  geom_point(
    data = highlighted %>% filter(Sample == "ug_347hostFilt_ug347"),
    position = pos,
    color = "red",
    fill = NA,
    size = 6.5,          # Slightly larger than regular points
    shape = 21,           # Circle shape that shows border only
    stroke = 1.5          # Border thickness
  ) +
  # Color and fill schemes
  scale_color_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8"),
    guide = guide_legend(override.aes = list(alpha = 1, size = 4))
  ) +
  scale_fill_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8"),
    guide = "none"  # Hide fill legend since color already shows groups
  ) +
  # Species labels
  scale_x_discrete(
    labels = c("coli" = "C. coli", "jejuni" = "C. jejuni", "infans" = "C. infans")
  ) +
  # Theme and styling
  theme_minimal(base_size = 18) +
  labs(
    x = NULL,
    y = "Relative abundance (%)",
    color = "Human samples"
  ) +
  theme(
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    axis.text.x = element_text(size = 18, face = "italic"),
    axis.text.y = element_text(size = 16),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.position = "right",  # Moved legend to right side
    legend.key.size = unit(1.5, "cm"),  # Increased legend key size
    panel.grid.major.x = element_blank(),  # Remove default vertical grid lines
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),  # Horizontal grid lines
    axis.line = element_line(color = "black", linewidth = 0.6),
    panel.background = element_rect(fill = "white", color = NA)
  )

# Save the plot
ggsave("human_campylobacter_species_plot.png", 
       plot = campy_plot,
       width = 12,  # Wider to accommodate legend
       height = 8,
       dpi = 300)

################### Sample highlited ###########################################

# Load required packages
library(tidyverse)
library(ggpubr)
library(readxl)

# Read your data
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_humans_kraken2.xlsx")

# Rename first column to "name"
data <- data %>% rename(name = 1)

# Define clinical and non-clinical samples
clinical_samples <- colnames(data)[2:100]
non_clinical_samples <- colnames(data)[101:ncol(data)]

# Convert to long format
data_long <- data %>%
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance")

# Add Group information
data_long <- data_long %>%
  mutate(Group = case_when(
    Sample %in% clinical_samples ~ "Clinical",
    Sample %in% non_clinical_samples ~ "Non-clinical",
    TRUE ~ "Unknown"
  ))

# Classify Campylobacter species
data_long <- data_long %>%
  mutate(SpeciesType = case_when(
    grepl("jejuni", name, ignore.case = TRUE) ~ "jejuni",
    grepl("coli", name, ignore.case = TRUE) ~ "coli",
    grepl("infans", name, ignore.case = TRUE) ~ "infans",
    TRUE ~ "other"
  ))

# Filter for species of interest
highlighted_data <- data_long %>%
  filter(SpeciesType %in% c("jejuni", "coli", "infans"))

# Add highlight flag
highlighted_data <- highlighted_data %>%
  mutate(is_highlight = ifelse(Sample == "ug347_hostFilt_ug347", "highlight", "normal"))

# Create jitter position with fixed seed
set.seed(123)
pos <- position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8, seed = 123)

# Base plot
campy_plot <- ggplot(highlighted_data, aes(x = SpeciesType, y = Abundance, color = Group)) +
  geom_vline(xintercept = c(1.5, 2.5), color = "gray90", linetype = "solid", linewidth = 0.3) +
  geom_boxplot(
    aes(fill = Group),
    position = position_dodge(width = 0.8),
    alpha = 0.3,
    outlier.shape = NA,
    width = 0.7
  ) +
  geom_jitter(position = pos, alpha = 0.6, size = 5, shape = 16) +  # all jitter points
  # Highlight sample in red, correctly dodged and transparent
  geom_point(
    data = highlighted_data %>% filter(Sample == "ug347_hostFilt_ug347"),
    aes(x = SpeciesType, y = Abundance, color = is_highlight, group = Group),
    position = pos,
    size = 5,
    shape = 16,
    alpha = 0.7
  ) +
  scale_color_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8", "highlight" = "red"),
    breaks = c("Clinical", "Non-clinical"),  # hide "highlight" from legend
    guide = guide_legend(override.aes = list(alpha = 1, size = 4))
  ) +
  scale_fill_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8"),
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c("coli" = "C. coli", "jejuni" = "C. jejuni", "infans" = "C. infans")
  ) +
  theme_minimal(base_size = 18) +
  labs(
    x = NULL,
    y = "Relative abundance (%)",
    color = "Human samples"
  ) +
  theme(
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    axis.text.x = element_text(size = 18, face = "italic"),
    axis.text.y = element_text(size = 16),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.position = "right",
    legend.key.size = unit(1.5, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    axis.line = element_line(color = "black", linewidth = 0.6),
    panel.background = element_rect(fill = "white", color = NA)
  )

# Save the plot
ggsave("human_campylobacter_species_plot.png",
       plot = campy_plot,
       width = 12,
       height = 8,
       dpi = 300)


##################### BETTER POSITION ##########################################
################################################################################
################################################################################

# Load required packages
library(tidyverse)
library(ggpubr)
library(readxl)

# Read your data
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_humans_kraken2.xlsx")

# Rename first column to "name"
data <- data %>% rename(name = 1)

# Define clinical and non-clinical samples
clinical_samples <- colnames(data)[2:100]
non_clinical_samples <- colnames(data)[101:ncol(data)]

# Convert to long format
data_long <- data %>%
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance")

# Add Group information
data_long <- data_long %>%
  mutate(Group = case_when(
    Sample %in% clinical_samples ~ "Clinical",
    Sample %in% non_clinical_samples ~ "Non-clinical",
    TRUE ~ "Unknown"
  ))

# Classify Campylobacter species
data_long <- data_long %>%
  mutate(SpeciesType = case_when(
    grepl("jejuni", name, ignore.case = TRUE) ~ "jejuni",
    grepl("coli", name, ignore.case = TRUE) ~ "coli",
    grepl("infans", name, ignore.case = TRUE) ~ "infans",
    TRUE ~ "other"
  ))

# Filter for species of interest
highlighted_data <- data_long %>%
  filter(SpeciesType %in% c("jejuni", "coli", "infans"))

# Add highlight flag
highlighted_data <- highlighted_data %>%
  mutate(is_highlight = ifelse(Sample == "ug347_hostFilt_ug347", "highlight", "normal"))

# Create jitter position with fixed seed for regular points
set.seed(123)
pos <- position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8, seed = 123)

# Create a custom dodge position for the highlighted point
highlight_pos <- position_dodge(width = 0.8)

# Base plot
campy_plot <- ggplot(highlighted_data, aes(x = SpeciesType, y = Abundance, color = Group)) +
  geom_vline(xintercept = c(1.5, 2.5), color = "gray90", linetype = "solid", linewidth = 0.3) +
  geom_boxplot(
    aes(fill = Group),
    position = position_dodge(width = 0.8),
    alpha = 0.3,
    outlier.shape = NA,
    width = 0.7
  ) +
  geom_jitter(position = pos, alpha = 0.6, size = 6, shape = 16) +  # Jitter points
  # Highlight sample in red, using dodge position with manual nudge to the right
  geom_point(
    data = highlighted_data %>% filter(Sample == "ug347_hostFilt_ug347"),
    aes(x = as.numeric(factor(SpeciesType)) + 0.1, y = Abundance, color = is_highlight, group = Group),  # Nudge right by 0.1
    position = highlight_pos,
    size = 6,
    shape = 16,
    alpha = 0.5
  ) +
  scale_color_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8", "highlight" = "red"),
    breaks = c("Clinical", "Non-clinical"),
    guide = guide_legend(override.aes = list(alpha = 1, size = 4))
  ) +
  scale_fill_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8"),
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c("coli" = "C. coli", "jejuni" = "C. jejuni", "infans" = "C. infans")
  ) +
  theme_minimal(base_size = 18) +
  labs(
    x = NULL,
    y = "Relative abundance (%)",
    color = "Human samples"
  ) +
  theme(
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    axis.text.x = element_text(size = 18, face = "italic"),
    axis.text.y = element_text(size = 16),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.position = "right",
    legend.key.size = unit(1.5, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    axis.line = element_line(color = "black", linewidth = 0.6),
    panel.background = element_rect(fill = "white", color = NA)
  )

# Save the plot
ggsave("human_campylobacter_species_plot.png",
       plot = campy_plot,
       width = 12,
       height = 8,
       dpi = 400)



### FINAL FIGURE HIGH QUALITY:

# Load required packages
library(tidyverse)
library(ggpubr)
library(readxl)

# Read your data
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_humans_kraken2.xlsx")

# Rename first column to "name"
data <- data %>% rename(name = 1)

# Define clinical and non-clinical samples
clinical_samples <- colnames(data)[2:100]
non_clinical_samples <- colnames(data)[101:ncol(data)]

# Define the list of samples to be highlighted
# NOTE: These names must exactly match the column names in your data (e.g., "ug347_hostFilt_ug347")
SAMPLES_TO_HIGHLIGHT <- c(
  "ug347_hostFilt_ug347", 
  "ug353_hostFilt_ug353", 
  "ug358_hostFilt_ug358", 
  "ug376_hostFilt_ug376", 
  "ug393_hostFilt_ug393", 
  "ug394_hostFilt_ug394", 
  "ug398_hostFilt_ug398"
)


# Convert to long format
data_long <- data %>%
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance")

# Add Group information
data_long <- data_long %>%
  mutate(Group = case_when(
    Sample %in% clinical_samples ~ "Clinical",
    Sample %in% non_clinical_samples ~ "Non-clinical",
    TRUE ~ "Unknown"
  ))

# Classify Campylobacter species
data_long <- data_long %>%
  mutate(SpeciesType = case_when(
    grepl("jejuni", name, ignore.case = TRUE) ~ "jejuni",
    grepl("coli", name, ignore.case = TRUE) ~ "coli",
    grepl("infans", name, ignore.case = TRUE) ~ "infans",
    TRUE ~ "other"
  ))

# Filter for species of interest
highlighted_data <- data_long %>%
  filter(SpeciesType %in% c("jejuni", "coli", "infans"))

# ❗ MODIFIED: Add highlight flag for all specified samples
highlighted_data <- highlighted_data %>%
  mutate(is_highlight = ifelse(Sample %in% SAMPLES_TO_HIGHLIGHT, "highlight", "normal"))

# Create jitter position with fixed seed for regular points
set.seed(123)
pos <- position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8, seed = 123)

# Create a custom dodge position for the highlighted point
highlight_pos <- position_dodge(width = 0.8)

# Base plot
campy_plot <- ggplot(highlighted_data, aes(x = SpeciesType, y = Abundance, color = Group)) +
  geom_vline(xintercept = c(1.5, 2.5), color = "gray90", linetype = "solid", linewidth = 0.3) +
  geom_boxplot(
    aes(fill = Group),
    position = position_dodge(width = 0.8),
    alpha = 0.3,
    outlier.shape = NA,
    width = 0.7
  ) +
  # Jitter points (normal samples)
  geom_jitter(
    data = highlighted_data %>% filter(is_highlight == "normal"),
    position = pos, 
    alpha = 0.6, 
    size = 6, 
    shape = 16
  ) +
  # ❗ MODIFIED: Highlight all specified samples in red
  geom_point(
    data = highlighted_data %>% filter(is_highlight == "highlight"),
    aes(
      x = as.numeric(factor(SpeciesType)) + 0.1, # Nudge right by 0.1
      y = Abundance, 
      color = is_highlight, 
      group = Group
    ),
    position = highlight_pos,
    size = 6,
    shape = 16,
    alpha = 0.5 # Increased alpha slightly for better visibility
  ) +
  scale_color_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8", "highlight" = "red"),
    breaks = c("Clinical", "Non-clinical"), # Only show original groups in the legend
    guide = guide_legend(override.aes = list(alpha = 0.7, size = 4))
  ) +
  scale_fill_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8"),
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c("coli" = expression(italic("C. coli")), 
               "jejuni" = expression(italic("C. jejuni")), 
               "infans" = expression(italic("C. infans")))
  ) +
  theme_minimal(base_size = 18) +
  labs(
    x = NULL,
    y = "Relative abundance (%)",
    color = "Human samples"
  ) +
  theme(
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    axis.text.x = element_text(size = 18), # Italic set via scale_x_discrete
    axis.text.y = element_text(size = 16),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.position = "right",
    legend.key.size = unit(1.5, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    axis.line = element_line(color = "black", linewidth = 0.6),
    panel.background = element_rect(fill = "white", color = NA)
  )

# Display plot (optional)
print(campy_plot)

# Save the plot to PNG (original command)
ggsave("human_campylobacter_species_plot.png",
       plot = campy_plot,
       width = 12,
       height = 8,
       dpi = 400)

cat("✅ Plot saved successfully to 'human_campylobacter_species_plot.png' (400 DPI).\n")

# -----------------------------------------------------------
## Save Plot in PDF Format (400 DPI)
# -----------------------------------------------------------

pdf_filename <- "human_campylobacter_species_plot.pdf"

# Save the plot using ggsave
ggsave(
  filename = pdf_filename,
  plot = campy_plot,
  device = "pdf",        # Explicitly set the device to PDF
  width = 12,            # Width in inches
  height = 8,            # Height in inches
  units = "in",
  dpi = 400              # Set the desired resolution to 400 dpi
)

cat(paste0("✅ Plot saved successfully to '", pdf_filename, "' with 400 DPI (vector format).\n"))


################################################################################
################################################################################
################################################################################
######################## RED TRIANGLE ##########################################

# Load required packages
library(tidyverse)
library(ggpubr)
library(readxl)

# Read your data
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_humans_kraken2.xlsx")

# Rename first column to "name"
data <- data %>% rename(name = 1)

# Define clinical and non-clinical samples
clinical_samples <- colnames(data)[2:100]
non_clinical_samples <- colnames(data)[101:ncol(data)]

# Define the list of samples to be highlighted
# NOTE: These names must exactly match the column names in your data (e.g., "ug347_hostFilt_ug347")
SAMPLES_TO_HIGHLIGHT_ALL <- c(
  "ug347_hostFilt_ug347", 
  "ug353_hostFilt_ug353", 
  "ug358_hostFilt_ug358", 
  "ug376_hostFilt_ug376", 
  "ug393_hostFilt_ug393", 
  "ug394_hostFilt_ug394", 
  "ug398_hostFilt_ug398"
)

# Define the list of samples to be highlighted as circles (all except ug347)
SAMPLES_TO_HIGHLIGHT_CIRCLE <- SAMPLES_TO_HIGHLIGHT_ALL[SAMPLES_TO_HIGHLIGHT_ALL != "ug347_hostFilt_ug347"]

# Define the single sample to be highlighted as a triangle
SAMPLE_TO_HIGHLIGHT_TRIANGLE <- "ug347_hostFilt_ug347"


# Convert to long format
data_long <- data %>%
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance")

# Add Group information
data_long <- data_long %>%
  mutate(Group = case_when(
    Sample %in% clinical_samples ~ "Clinical",
    Sample %in% non_clinical_samples ~ "Non-clinical",
    TRUE ~ "Unknown"
  ))

# Classify Campylobacter species
data_long <- data_long %>%
  mutate(SpeciesType = case_when(
    grepl("jejuni", name, ignore.case = TRUE) ~ "jejuni",
    grepl("coli", name, ignore.case = TRUE) ~ "coli",
    grepl("infans", name, ignore.case = TRUE) ~ "infans",
    TRUE ~ "other"
  ))

# Filter for species of interest
highlighted_data <- data_long %>%
  filter(SpeciesType %in% c("jejuni", "coli", "infans"))

# Add highlight flag
highlighted_data <- highlighted_data %>%
  mutate(is_highlight = ifelse(Sample %in% SAMPLES_TO_HIGHLIGHT_ALL, "highlight", "normal"))

# Filter out the samples that will get a special highlight layer for the main jitter layer
non_highlight_data <- highlighted_data %>%
  filter(is_highlight == "normal")

# Create jitter position with fixed seed for regular points
set.seed(123)
pos <- position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8, seed = 123)

# Create a custom dodge position for the highlighted point (to match the jitter dodge width)
highlight_pos <- position_dodge(width = 0.8)

# Base plot
campy_plot <- ggplot(highlighted_data, aes(x = SpeciesType, y = Abundance, color = Group)) +
  geom_vline(xintercept = c(1.5, 2.5), color = "gray90", linetype = "solid", linewidth = 0.3) +
  geom_boxplot(
    aes(fill = Group),
    position = position_dodge(width = 0.8),
    alpha = 0.3,
    outlier.shape = NA,
    width = 0.7
  ) +
  # 1. Jitter points (ALL non-highlighted samples)
  geom_jitter(
    data = non_highlight_data, # Use the filtered data subset
    position = pos,
    alpha = 0.6,
    size = 6,
    shape = 16
  ) +
  # 2. Highlight other specific samples as RED CIRCLES (shape 16)
  geom_point(
    data = highlighted_data %>% filter(Sample %in% SAMPLES_TO_HIGHLIGHT_CIRCLE),
    aes(
      x = as.numeric(factor(SpeciesType)) + 0.1, # Nudge right by 0.1
      y = Abundance,
      color = is_highlight,
      group = Group
    ),
    position = highlight_pos,
    size = 6,
    shape = 16, # <-- Circle
    alpha = 0.5 # Increased alpha for visibility
  ) +
  # 3. Highlight ONLY ug347 as a RED TRIANGLE (shape 17)
  geom_point(
    data = highlighted_data %>% filter(Sample == SAMPLE_TO_HIGHLIGHT_TRIANGLE),
    aes(
      x = as.numeric(factor(SpeciesType)) + 0.1, # Nudge right by 0.1 (must match above)
      y = Abundance,
      color = is_highlight,
      group = Group
    ),
    position = highlight_pos,
    size = 6,
    shape = 17, # <-- Triangle
    alpha = 0.5 # Increased alpha for visibility
  ) +
  scale_color_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8", "highlight" = "red"),
    breaks = c("Clinical", "Non-clinical"),
    guide = guide_legend(override.aes = list(alpha = 0.5, size = 4))
  ) +
  scale_fill_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8"),
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c("coli" = expression(italic("C. coli")),
               "jejuni" = expression(italic("C. jejuni")),
               "infans" = expression(italic("C. infans")))
  ) +
  theme_minimal(base_size = 18) +
  labs(
    x = NULL,
    y = "Relative abundance (%)",
    color = "Human samples"
  ) +
  theme(
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    axis.text.x = element_text(size = 18), # Italic set via scale_x_discrete
    axis.text.y = element_text(size = 16),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.position = "right",
    legend.key.size = unit(1.5, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    axis.line = element_line(color = "black", linewidth = 0.6),
    panel.background = element_rect(fill = "white", color = NA)
  )

# Display plot (optional)
print(campy_plot)

# Save the plot to PNG (original command)
ggsave("human_campylobacter_species_plot.png",
       plot = campy_plot,
       width = 12,
       height = 8,
       dpi = 400)

cat("✅ Plot saved successfully to 'human_campylobacter_species_plot.png' (400 DPI).\n")

# -----------------------------------------------------------
## Save Plot in PDF Format (400 DPI)
# -----------------------------------------------------------

pdf_filename <- "human_campylobacter_species_plot.pdf"

# Save the plot using ggsave
ggsave(
  filename = pdf_filename,
  plot = campy_plot,
  device = "pdf",         # Explicitly set the device to PDF
  width = 12,             # Width in inches
  height = 8,             # Height in inches
  units = "in",
  dpi = 400               # Set the desired resolution to 400 dpi
)

cat(paste0("✅ Plot saved successfully to '", pdf_filename, "' with 400 DPI (vector format).\n"))



############ CHANGING GROUP NAMES 27/01/2026 ###################################

######################## RED TRIANGLE ##########################################

# Load required packages
library(tidyverse)
library(ggpubr)
library(readxl)

# Read your data
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_humans_kraken2.xlsx")

# Rename first column to "name"
data <- data %>% rename(name = 1)

# Define samples based on column indices
clinical_samples <- colnames(data)[2:100]
non_clinical_samples <- colnames(data)[101:ncol(data)]

# Define the list of samples to be highlighted
SAMPLES_TO_HIGHLIGHT_ALL <- c(
  "ug347_hostFilt_ug347", 
  "ug353_hostFilt_ug353", 
  "ug358_hostFilt_ug358", 
  "ug376_hostFilt_ug376", 
  "ug393_hostFilt_ug393", 
  "ug394_hostFilt_ug394", 
  "ug398_hostFilt_ug398"
)

SAMPLES_TO_HIGHLIGHT_CIRCLE <- SAMPLES_TO_HIGHLIGHT_ALL[SAMPLES_TO_HIGHLIGHT_ALL != "ug347_hostFilt_ug347"]
SAMPLE_TO_HIGHLIGHT_TRIANGLE <- "ug347_hostFilt_ug347"

# Convert to long format
data_long <- data %>%
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance")

# Add Group information (UPDATED NAMES)
data_long <- data_long %>%
  mutate(Group = case_when(
    Sample %in% clinical_samples ~ "Human-HB",
    Sample %in% non_clinical_samples ~ "Human-CB",
    TRUE ~ "Unknown"
  ))

# Classify Campylobacter species
data_long <- data_long %>%
  mutate(SpeciesType = case_when(
    grepl("jejuni", name, ignore.case = TRUE) ~ "jejuni",
    grepl("coli", name, ignore.case = TRUE) ~ "coli",
    grepl("infans", name, ignore.case = TRUE) ~ "infans",
    TRUE ~ "other"
  ))

# Filter for species of interest
highlighted_data <- data_long %>%
  filter(SpeciesType %in% c("jejuni", "coli", "infans"))

# Add highlight flag
highlighted_data <- highlighted_data %>%
  mutate(is_highlight = ifelse(Sample %in% SAMPLES_TO_HIGHLIGHT_ALL, "highlight", "normal"))

# Filter out highlight samples for the main jitter layer
non_highlight_data <- highlighted_data %>%
  filter(is_highlight == "normal")

# Create jitter position
set.seed(123)
pos <- position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8, seed = 123)
highlight_pos <- position_dodge(width = 0.8)

# Base plot
campy_plot <- ggplot(highlighted_data, aes(x = SpeciesType, y = Abundance, color = Group)) +
  geom_vline(xintercept = c(1.5, 2.5), color = "gray90", linetype = "solid", linewidth = 0.3) +
  geom_boxplot(
    aes(fill = Group),
    position = position_dodge(width = 0.8),
    alpha = 0.3,
    outlier.shape = NA,
    width = 0.7
  ) +
  # 1. Jitter points
  geom_jitter(
    data = non_highlight_data,
    position = pos,
    alpha = 0.6,
    size = 6,
    shape = 16
  ) +
  # 2. Red Circles
  geom_point(
    data = highlighted_data %>% filter(Sample %in% SAMPLES_TO_HIGHLIGHT_CIRCLE),
    aes(
      x = as.numeric(factor(SpeciesType)) + 0.1,
      y = Abundance,
      color = is_highlight,
      group = Group
    ),
    position = highlight_pos,
    size = 6,
    shape = 16,
    alpha = 0.5
  ) +
  # 3. Red Triangle
  geom_point(
    data = highlighted_data %>% filter(Sample == SAMPLE_TO_HIGHLIGHT_TRIANGLE),
    aes(
      x = as.numeric(factor(SpeciesType)) + 0.1,
      y = Abundance,
      color = is_highlight,
      group = Group
    ),
    position = highlight_pos,
    size = 6,
    shape = 17,
    alpha = 0.5
  ) +
  # Updated Scale Manuals
  scale_color_manual(
    values = c("Human-HB" = "#3d85c6", "Human-CB" = "#9fc5e8", "highlight" = "red"),
    breaks = c("Human-HB", "Human-CB"),
    guide = guide_legend(override.aes = list(alpha = 0.5, size = 4))
  ) +
  scale_fill_manual(
    values = c("Human-HB" = "#3d85c6", "Human-CB" = "#9fc5e8"),
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c("coli" = expression(italic("C. coli")),
               "jejuni" = expression(italic("C. jejuni")),
               "infans" = expression(italic("C. infans")))
  ) +
  theme_minimal(base_size = 18) +
  labs(
    x = NULL,
    y = "Relative abundance (%)",
    color = "Human samples"
  ) +
  theme(
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 16),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.position = "right",
    legend.key.size = unit(1.5, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    axis.line = element_line(color = "black", linewidth = 0.6),
    panel.background = element_rect(fill = "white", color = NA)
  )

# Save the plot
ggsave("human_campylobacter_species_plot.png", plot = campy_plot, width = 12, height = 8, dpi = 400)
ggsave("human_campylobacter_species_plot.pdf", plot = campy_plot, device = "pdf", width = 12, height = 8, units = "in", dpi = 400)

cat("✅ Success! Files saved with updated group names: Human-HB and Human-CB.\n")



################################################################################
################################################################################

################################################################################
##################### NOW AFTER REMOVING THE READS MAPPED TO INFANS AND SP 900


################################################################################
################################################################################
################################################################################
######################## RED TRIANGLE ##########################################

######################## RED TRIANGLE - Adapted for TSV ##########################

# Load required packages
library(tidyverse) # Includes readr for read_tsv, and ggplot2
library(ggpubr) # Included for compatibility, but not explicitly used in the plotting code
library(readxl) # Retained in case it's needed elsewhere, but read_tsv is used for data loading

# --- Data Loading and Initial Prep ---

# Read your data (assuming TSV is Tab-Separated Values and the first column is the name)
# NOTE: read_tsv is part of the 'readr' package, which is loaded via 'tidyverse'.
# This command assumes no header row is present in the TSV file, or that the first column
# is correctly read as the species name. If your TSV has a header, you might need to
# adjust parameters like 'col_names = TRUE' and ensure you know the correct column index.
# Given the original script, we'll assume a standard format where the first column is
# the identifier, and subsequent columns are samples.
# Assuming the file is tab-separated and has a header row:
data <- read_excel("/Users/valter/Downloads/R/Campy_mapping/Campy_reads_orion.xlsx")

# Rename first column to "name"
# If the TSV has a header, this will rename the first column's header.
data <- data %>% rename(name = 1)

# Define clinical and non-clinical samples
# You MUST verify these column indices based on your new TSV file's structure.
# The original script used columns 2-100 for clinical and 101-end for non-clinical.
# IF YOUR NEW FILE HAS A DIFFERENT NUMBER OF SAMPLES, ADJUST THESE INDICES!
clinical_samples <- colnames(data)[2:100]
non_clinical_samples <- colnames(data)[101:ncol(data)]

# --- Highlight Definitions (Same as original) ---

# Define the list of samples to be highlighted
# NOTE: These names must exactly match the column names in your data
SAMPLES_TO_HIGHLIGHT_ALL <- c(
  "ug347_hostFilt_ug347", 
  "ug353_hostFilt_ug353", 
  "ug358_hostFilt_ug358", 
  "ug376_hostFilt_ug376", 
  "ug393_hostFilt_ug393", 
  "ug394_hostFilt_ug394", 
  "ug398_hostFilt_ug398"
)

# Define the list of samples to be highlighted as circles (all except ug347)
SAMPLES_TO_HIGHLIGHT_CIRCLE <- SAMPLES_TO_HIGHLIGHT_ALL[SAMPLES_TO_HIGHLIGHT_ALL != "ug347_hostFilt_ug347"]

# Define the single sample to be highlighted as a triangle
SAMPLE_TO_HIGHLIGHT_TRIANGLE <- "ug347_hostFilt_ug347"


# --- Data Transformation ---

# Convert to long format
data_long <- data %>%
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance")

# Add Group information
data_long <- data_long %>%
  mutate(Group = case_when(
    Sample %in% clinical_samples ~ "Clinical",
    Sample %in% non_clinical_samples ~ "Non-clinical",
    TRUE ~ "Unknown"
  ))

# Classify Campylobacter species
data_long <- data_long %>%
  mutate(SpeciesType = case_when(
    grepl("jejuni", name, ignore.case = TRUE) ~ "jejuni",
    grepl("coli", name, ignore.case = TRUE) ~ "coli",
    grepl("infans", name, ignore.case = TRUE) ~ "infans",
    TRUE ~ "other"
  ))

# Filter for species of interest
highlighted_data <- data_long %>%
  filter(SpeciesType %in% c("jejuni", "coli", "infans"))

# Add highlight flag
highlighted_data <- highlighted_data %>%
  mutate(is_highlight = ifelse(Sample %in% SAMPLES_TO_HIGHLIGHT_ALL, "highlight", "normal"))

# Filter out the samples that will get a special highlight layer for the main jitter layer
non_highlight_data <- highlighted_data %>%
  filter(is_highlight == "normal")

# Create jitter position with fixed seed for regular points
set.seed(123)
pos <- position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8, seed = 123)

# Create a custom dodge position for the highlighted point (to match the jitter dodge width)
highlight_pos <- position_dodge(width = 0.8)


# --- Plotting (Same as original) ---

# Base plot
campy_plot <- ggplot(highlighted_data, aes(x = SpeciesType, y = Abundance, color = Group)) +
  geom_vline(xintercept = c(1.5, 2.5), color = "gray90", linetype = "solid", linewidth = 0.3) +
  geom_boxplot(
    aes(fill = Group),
    position = position_dodge(width = 0.8),
    alpha = 0.3,
    outlier.shape = NA,
    width = 0.7
  ) +
  # 1. Jitter points (ALL non-highlighted samples)
  geom_jitter(
    data = non_highlight_data, # Use the filtered data subset
    position = pos,
    alpha = 0.6,
    size = 6,
    shape = 16
  ) +
  # 2. Highlight other specific samples as RED CIRCLES (shape 16)
  geom_point(
    data = highlighted_data %>% filter(Sample %in% SAMPLES_TO_HIGHLIGHT_CIRCLE),
    aes(
      x = as.numeric(factor(SpeciesType)) + 0.1, # Nudge right by 0.1
      y = Abundance,
      color = is_highlight,
      group = Group
    ),
    position = highlight_pos,
    size = 6,
    shape = 16, # <-- Circle
    alpha = 0.7 # Increased alpha for visibility
  ) +
  # 3. Highlight ONLY ug347 as a RED TRIANGLE (shape 17)
  geom_point(
    data = highlighted_data %>% filter(Sample == SAMPLE_TO_HIGHLIGHT_TRIANGLE),
    aes(
      x = as.numeric(factor(SpeciesType)) + 0.1, # Nudge right by 0.1 (must match above)
      y = Abundance,
      color = is_highlight,
      group = Group
    ),
    position = highlight_pos,
    size = 6,
    shape = 17, # <-- Triangle
    alpha = 0.7 # Increased alpha for visibility
  ) +
  scale_color_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8", "highlight" = "red"),
    breaks = c("Clinical", "Non-clinical"),
    guide = guide_legend(override.aes = list(alpha = 0.7, size = 4))
  ) +
  scale_fill_manual(
    values = c("Clinical" = "#3d85c6", "Non-clinical" = "#9fc5e8"),
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c("coli" = expression(italic("C. coli")),
               "jejuni" = expression(italic("C. jejuni")),
               "infans" = expression(italic("C. infans")))
  ) +
  theme_minimal(base_size = 18) +
  labs(
    x = NULL,
    y = "Relative abundance (%)",
    color = "Human samples"
  ) +
  theme(
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    axis.text.x = element_text(size = 18), # Italic set via scale_x_discrete
    axis.text.y = element_text(size = 16),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.position = "right",
    legend.key.size = unit(1.5, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
    axis.line = element_line(color = "black", linewidth = 0.6),
    panel.background = element_rect(fill = "white", color = NA)
  )

# Display plot (optional)
print(campy_plot)

# --- Save Plotting ---
new_filename_base <- "campy_reads_species_plot"

# Save the plot to PNG
ggsave(paste0(new_filename_base, ".png"),
       plot = campy_plot,
       width = 12,
       height = 8,
       dpi = 400)

cat(paste0("✅ Plot saved successfully to '", new_filename_base, ".png' (400 DPI).\n"))

# Save Plot in PDF Format (Vector)
pdf_filename <- paste0(new_filename_base, ".pdf")

ggsave(
  filename = pdf_filename,
  plot = campy_plot,
  device = "pdf",
  width = 12,
  height = 8,
  units = "in",
  dpi = 400
)

cat(paste0("✅ Plot saved successfully to '", pdf_filename, "' with 400 DPI (vector format).\n"))
