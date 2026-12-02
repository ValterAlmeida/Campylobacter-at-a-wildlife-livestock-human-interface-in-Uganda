# **Campylobacter in Uganda**

# Gorillas:

library(tidyverse)
library(readxl)
library(kableExtra)

# 1. Read and prepare data with corrected grouping
gorilla_data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_gorillas_kraken2.xlsx")

gorilla_long <- gorilla_data %>%
  pivot_longer(-name, names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    sample_num = as.numeric(str_extract(Sample, "\\d+")),
    Group = ifelse(sample_num <= 100, "Non-habituated", "Habituated"),
    Group = factor(Group, levels = c("Non-habituated", "Habituated"))
  )

# 2. Total Campylobacter abundance comparison
total_abundance <- gorilla_long %>%
  group_by(Sample, Group) %>%
  summarise(Total_Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

# Normality tests
shapiro.test(total_abundance$Total_Abundance[total_abundance$Group == "Non-habituated"])
shapiro.test(total_abundance$Total_Abundance[total_abundance$Group == "Habituated"])

# Wilcoxon rank-sum test
wilcox_result <- wilcox.test(Total_Abundance ~ Group, data = total_abundance)
print(wilcox_result)

# 3. Visualization of total abundance
ggplot(total_abundance, aes(x = Group, y = Total_Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
  scale_fill_manual(values = c("Non-habituated" = "#4E79A7", "Habituated" = "#F28E2B")) +
  labs(title = "Mountain gorillas",
       y = expression(paste(italic("Campylobacter"), " relative abundance")), 
       x = "") +
  theme_minimal(base_size = 18) +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5))

# 4. Species-level analysis
species_abundance <- gorilla_long %>%
  group_by(name, Group) %>%
  summarise(Total = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  filter(Total > 0) %>%
  arrange(Group, desc(Total))

# Bar plot of species abundance (top 20 species)
top_species <- species_abundance %>%
  group_by(name) %>%
  summarise(Sum = sum(Total)) %>%
  arrange(desc(Sum)) %>%
  head(20) %>%
  pull(name)

ggplot(species_abundance %>% filter(name %in% top_species), 
       aes(x = reorder(name, Total), y = Total, fill = Group)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +
  scale_fill_manual(
    values = c("Non-habituated" = "#4E79A7", "Habituated" = "#F28E2B"),
    name = "Gorillas"  # This changes the legend title from "Group" to "Gorillas"
  ) +
  labs(
    x = expression(paste(italic("Campylobacter"), " species")),  # Italic Campylobacter
    y = "Total relative abundance", 
    title = NULL  # This removes the title completely
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.y = element_text(face = "italic"),
    plot.title = element_text(hjust = 0.5),
    legend.position = "right"  # Optional: Adjust legend position if needed
  )

# 5. Prevalence analysis for all detected species
prevalence_data <- gorilla_long %>%
  group_by(name, Group) %>%
  summarise(
    Positive = sum(Abundance > 0),
    Total = n(),
    Prevalence = Positive / Total,
    .groups = "drop"
  ) %>%
  filter(Positive > 0)

# 6. Statistical tests for prevalence differences
stat_results <- prevalence_data %>%
  group_by(name) %>%
  nest() %>%
  mutate(
    contingency_table = map(data, ~ matrix(c(.x$Positive[.x$Group == "Non-habituated"],
                                             .x$Total[.x$Group == "Non-habituated"] - .x$Positive[.x$Group == "Non-habituated"],
                                             .x$Positive[.x$Group == "Habituated"],
                                             .x$Total[.x$Group == "Habituated"] - .x$Positive[.x$Group == "Habituated"]),
                                           nrow = 2)),
    fisher_test = map(contingency_table, safely(fisher.test)),
    fisher_result = map(fisher_test, "result"),
    p_value = map_dbl(fisher_result, ~ ifelse(is.null(.x), NA, .x$p.value)),
    odds_ratio = map_dbl(fisher_result, ~ ifelse(is.null(.x), NA, .x$estimate)),
    ci_lower = map_dbl(fisher_result, ~ ifelse(is.null(.x), NA, .x$conf.int[1])),
    ci_upper = map_dbl(fisher_result, ~ ifelse(is.null(.x), NA, .x$conf.int[2])),
    significance = case_when(
      is.na(p_value) ~ "NA",
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  select(name, p_value, odds_ratio, ci_lower, ci_upper, significance)

# 7. Create comprehensive results table
full_results <- prevalence_data %>%
  pivot_wider(names_from = Group, values_from = c(Positive, Total, Prevalence)) %>%
  left_join(stat_results, by = "name") %>%
  mutate(
    `OR (95% CI)` = ifelse(is.na(odds_ratio), "NA", 
                           sprintf("%.2f (%.2f-%.2f)", odds_ratio, ci_lower, ci_upper)),
    `Non-habituated Prevalence` = sprintf("%.1f%%", 100 * `Prevalence_Non-habituated`),
    `Habituated Prevalence` = sprintf("%.1f%%", 100 * `Prevalence_Habituated`),
    p_value = case_when(
      is.na(p_value) ~ "NA",
      p_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", p_value)
    )
  ) %>%
  select(
    Species = name,
    `Non-habituated (Pos/Total)` = `Positive_Non-habituated`,
    `Non-habituated Total` = `Total_Non-habituated`,
    `Non-habituated Prevalence`,
    `Habituated (Pos/Total)` = `Positive_Habituated`,
    `Habituated Total` = `Total_Habituated`,
    `Habituated Prevalence`,
    `P-value` = p_value,
    `OR (95% CI)`,
    ` ` = significance
  )

# 8. Generate publication-ready table
full_results %>%
  kbl(
    caption = "Prevalence and Statistical Comparison of Campylobacter Species in Gorillas",
    align = c("l", rep("c", 9)),
    booktabs = TRUE
  ) %>%
  kable_styling(
    latex_options = c("hold_position", "striped"),
    full_width = FALSE,
    font_size = 12
  ) %>%
  add_header_above(c(
    " " = 1,
    "Non-habituated" = 3,
    "Habituated" = 3,
    "Statistical Comparison" = 3
  )) %>%
  column_spec(2:4, background = "#f7f7f7") %>%
  column_spec(5:7, background = "#f7f7f7") %>%
  row_spec(which(full_results$` ` %in% c("*", "**", "***")), bold = TRUE)


### Updated code - Test

library(tidyverse)
library(readxl)
library(kableExtra)
library(ggrepel)

# 1. Read and prepare data
gorilla_data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_gorillas_kraken2.xlsx")

gorilla_long <- gorilla_data %>%
  pivot_longer(-name, names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    sample_num = as.numeric(str_extract(Sample, "\\d+")),
    Group = ifelse(sample_num <= 100, "Non-habituated", "Habituated"),
    Group = factor(Group, levels = c("Non-habituated", "Habituated"))
  )

# 2. Verify number of samples
sample_counts <- gorilla_long %>%
  distinct(Sample, Group) %>%
  count(Group)
cat("Sample counts by group:\n")
print(sample_counts)

# 3. Total Campylobacter abundance comparison
total_abundance <- gorilla_long %>%
  group_by(Sample, Group) %>%
  summarise(Total_Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

# 4. Visualization of total abundance
ggplot(total_abundance, aes(x = Group, y = Total_Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
  scale_fill_manual(values = c("Non-habituated" = "#4E79A7", "Habituated" = "#F28E2B")) +
  labs(title = "Mountain gorillas",
       y = expression(paste(italic("Campylobacter"), " relative abundance")), 
       x = "") +
  theme_minimal(base_size = 18) +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5))

# 5. Focus on selected species
selected_species <- c("Campylobacter lari", "Campylobacter jejuni", 
                      "Campylobacter concisus", "Campylobacter coli",
                      "Campylobacter vicugnae")

# 6. Species abundance for selected species
species_abundance <- gorilla_long %>%
  filter(name %in% selected_species) %>%
  group_by(name, Group) %>%
  summarise(Total = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    name = case_when(
      name == "Campylobacter jejuni" ~ "C. jejuni",
      name == "Campylobacter coli" ~ "C. coli",
      name == "Campylobacter concisus" ~ "C. concisus",
      name == "Campylobacter lari" ~ "C. lari",
      name == "Campylobacter vicugnae" ~ "C. vicugnae",
      TRUE ~ name
    )
  )

# 7. Bar plot for selected species - CORRECTED
ggplot(species_abundance, aes(x = reorder(name, Total), y = Total, fill = Group)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +
  scale_fill_manual(
    values = c("Non-habituated" = "#4E79A7", "Habituated" = "#F28E2B"),
    name = "Gorillas"
  ) +
  labs(
    x = expression(paste(italic("Campylobacter"), " species")),
    y = "Total relative abundance", 
    title = NULL
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.y = element_text(face = "italic"),
    plot.title = element_text(hjust = 0.5)
  )
    
    # 8. Scatter plot for selected species

# Improved scatter plot with percentage formatting and italic labels
ggplot(scatter_data, aes(x = Prevalence, y = Mean_Abundance, color = Group)) +
  geom_point(size = 6, alpha = 0.8) +
  geom_text_repel(
    aes(label = name),
    size = 6,
    box.padding = 0.5,
    show.legend = FALSE,
    fontface = "italic"  # Makes species names italic
  ) +
  scale_color_manual(
    values = c("Non-habituated" = "#008080", "Habituated" = "#808000"),
    name = "Gorillas"
  ) +
  labs(
    x = "Prevalence (proportion of positive samples)",
    y = "Mean relative abundance (%)",
    title = NULL
  ) +
  theme_minimal(base_size = 18) +
  theme(
    legend.position = "right",
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 18)
  ) +
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 1)  # Shows as percentages (e.g., 25%)
  ) +
  scale_y_continuous(
    labels = function(x) paste0(round(x * 100, 2), "%"),  # Converts to percentage
    breaks = scales::pretty_breaks(n = 5)  # Creates nice break points
  )
    
    # 9. Prevalence and statistical analysis for selected species
    prevalence_data <- gorilla_long %>%
      filter(name %in% selected_species) %>%
      group_by(name, Group) %>%
      summarise(
        Positive = sum(Abundance > 0),
        Total = n(),
        Prevalence = Positive / Total,
        .groups = "drop"
      )
    
    stat_results <- prevalence_data %>%
      group_by(name) %>%
      nest() %>%
      mutate(
        contingency_table = map(data, ~ matrix(c(.x$Positive[.x$Group == "Non-habituated"],
                                                 .x$Total[.x$Group == "Non-habituated"] - .x$Positive[.x$Group == "Non-habituated"],
                                                 .x$Positive[.x$Group == "Habituated"],
                                                 .x$Total[.x$Group == "Habituated"] - .x$Positive[.x$Group == "Habituated"]),
                                               nrow = 2)),
        fisher_test = map(contingency_table, safely(fisher.test)),
        fisher_result = map(fisher_test, "result"),
        p_value = map_dbl(fisher_result, ~ ifelse(is.null(.x), NA, .x$p.value)),
        odds_ratio = map_dbl(fisher_result, ~ ifelse(is.null(.x), NA, .x$estimate)),
        ci_lower = map_dbl(fisher_result, ~ ifelse(is.null(.x), NA, .x$conf.int[1])),
        ci_upper = map_dbl(fisher_result, ~ ifelse(is.null(.x), NA, .x$conf.int[2])),
        significance = case_when(
          is.na(p_value) ~ "NA",
          p_value < 0.001 ~ "***",
          p_value < 0.01 ~ "**",
          p_value < 0.05 ~ "*",
          TRUE ~ "ns"
        )
      ) %>%
      select(name, p_value, odds_ratio, ci_lower, ci_upper, significance)
    
    # 10. Create final results table
    final_table <- prevalence_data %>%
      pivot_wider(names_from = Group, values_from = c(Positive, Total, Prevalence)) %>%
      left_join(stat_results, by = "name") %>%
      mutate(
        name = case_when(
          name == "Campylobacter jejuni" ~ "C. jejuni",
          name == "Campylobacter coli" ~ "C. coli",
          name == "Campylobacter concisus" ~ "C. concisus",
          name == "Campylobacter lari" ~ "C. lari",
          name == "Campylobacter vicugnae" ~ "C. vicugnae",
          TRUE ~ name
        ),
        `OR (95% CI)` = ifelse(is.na(odds_ratio), "NA", 
                               sprintf("%.2f (%.2f-%.2f)", odds_ratio, ci_lower, ci_upper)),
        `Non-habituated Prevalence` = sprintf("%.1f%%", 100 * `Prevalence_Non-habituated`),
        `Habituated Prevalence` = sprintf("%.1f%%", 100 * `Prevalence_Habituated`),
        p_value = case_when(
          is.na(p_value) ~ "NA",
          p_value < 0.001 ~ "<0.001",
          TRUE ~ sprintf("%.3f", p_value)
        )
      ) %>%
      select(
        Species = name,
        `Non-habituated (Pos/Total)` = `Positive_Non-habituated`,
        `Non-habituated Total` = `Total_Non-habituated`,
        `Non-habituated Prevalence`,
        `Habituated (Pos/Total)` = `Positive_Habituated`,
        `Habituated Total` = `Total_Habituated`,
        `Habituated Prevalence`,
        `P-value` = p_value,
        `OR (95% CI)`,
        ` ` = significance
      )
    
    # 11. Generate publication-ready table

    # Generate publication-ready table (simplified without footnote)
    final_table %>%
      kbl(
        caption = "Prevalence and Statistical Comparison of Selected Campylobacter Species in Gorillas",
        align = c("l", rep("c", 9)),
        booktabs = TRUE
      ) %>%
      kable_styling(
        latex_options = c("hold_position", "striped"),
        full_width = FALSE,
        font_size = 12
      ) %>%
      add_header_above(c(
        " " = 1,
        "Non-habituated" = 3,
        "Habituated" = 3,
        "Statistical Comparison" = 3
      )) %>%
      column_spec(2:4, background = "#f7f7f7") %>%
      column_spec(5:7, background = "#f7f7f7") %>%
      row_spec(which(final_table$` ` %in% c("*", "**", "***")), bold = TRUE)
