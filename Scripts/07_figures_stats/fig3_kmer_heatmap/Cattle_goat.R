#Cattle and Goats

library(tidyverse)
library(readxl)
library(ggrepel)
library(kableExtra)

# 1. Read and clean data
livestock_data <- read_excel(
  "/Users/valter/Downloads/R/Campy_Nat/Orion_campy_livestock_kraken2.xlsx",
  .name_repair = function(x) make.unique(x, sep = "_")
) 

# 2. Prepare long-format data with accurate host classification
livestock_long <- livestock_data %>%
  pivot_longer(
    cols = -name, 
    names_to = "Sample", 
    values_to = "Abundance"
  ) %>%
  mutate(
    Host = ifelse(str_detect(Sample, "ug4|UG4|Ug4"), "Cattle", "Goat"),
    Host = factor(Host, levels = c("Cattle", "Goat"))
  )

# 3. Verify sample counts
sample_counts <- livestock_long %>%
  distinct(Sample, Host) %>%
  count(Host)
cat("Sample counts:\n")
print(sample_counts)

# 4. Total abundance analysis
total_abundance <- livestock_long %>%
  group_by(Sample, Host) %>%
  summarise(Total_Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

# Normality tests
cat("\nNormality tests:\n")
shapiro.test(total_abundance$Total_Abundance[total_abundance$Host == "Cattle"]) %>% print()
shapiro.test(total_abundance$Total_Abundance[total_abundance$Host == "Goat"]) %>% print()

# Wilcoxon test
cat("\nWilcoxon test results:\n")
wilcox.test(Total_Abundance ~ Host, data = total_abundance) %>% print()

# 5. Species detection
detected_species <- livestock_long %>%
  group_by(name) %>%
  summarise(
    TotalSamples = sum(Abundance > 0),  # Count samples where species is present
    MeanAbundance = mean(Abundance)     # Optional: track mean abundance
  ) %>%
  filter(TotalSamples > 0) %>%          # Keep species present in ≥1 sample
  arrange(desc(TotalSamples)) %>%       # Sort by prevalence
  pull(name)

cat("Detected species (n =", length(detected_species), "):\n")
print(detected_species)

# 7. Prevalence analysis
prevalence_data <- livestock_long %>%
  filter(name %in% detected_species) %>%
  group_by(name, Host) %>%
  summarise(
    Positive = sum(Abundance > 0),
    Total = n(),
    Prevalence = Positive / Total,
    .groups = "drop"
  )

# 8. Fisher's exact tests
stat_results <- prevalence_data %>%
  group_by(name) %>%
  nest() %>%
  mutate(
    test_data = map(data, ~fisher.test(matrix(c(
      .x$Positive[.x$Host == "Cattle"], 
      .x$Total[.x$Host == "Cattle"] - .x$Positive[.x$Host == "Cattle"],
      .x$Positive[.x$Host == "Goat"],
      .x$Total[.x$Host == "Goat"] - .x$Positive[.x$Host == "Goat"]
    ), nrow = 2))),
    p_value = map_dbl(test_data, ~.x$p.value),
    odds_ratio = map_dbl(test_data, ~.x$estimate)
  ) %>%
  select(name, p_value, odds_ratio)

# 9. Final results table
final_table <- prevalence_data %>%
  pivot_wider(names_from = Host, values_from = c(Positive, Total, Prevalence)) %>%
  left_join(stat_results, by = "name") %>%
  mutate(
    `OR (95% CI)` = ifelse(is.na(odds_ratio), "-", 
                           sprintf("%.2f", odds_ratio)),
    `Cattle Prev.` = sprintf("%.1f%%", 100 * Prevalence_Cattle),
    `Goat Prev.` = sprintf("%.1f%%", 100 * Prevalence_Goat),
    `P-value` = ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))
  ) %>%
  select(
    Species = name,
    `Cattle (Pos/Total)` = Positive_Cattle,
    `Cattle Total` = Total_Cattle,
    `Cattle Prev.`,
    `Goat (Pos/Total)` = Positive_Goat,
    `Goat Total` = Total_Goat,
    `Goat Prev.`,
    `P-value`,
    `OR (95% CI)`
  )

# 10. Publication-ready table
final_table %>%
  kbl(caption = "Campylobacter Species Prevalence", booktabs = TRUE) %>%
  kable_styling(latex_options = c("hold_position", "striped")) %>%
  add_header_above(c(" " = 1, "Cattle" = 3, "Goat" = 3, " " = 2))

### Dot plot

library(ggplot2)

# Calculate smart breaks for y-axis
max_abundance <- max(total_abundance$Total_Abundance * 100)
y_breaks <- c(0, 0.1, 0.5, 1, 2, 5, 10, 20, 30, 40)
y_breaks <- y_breaks[y_breaks <= ceiling(max_abundance)]

# Dot plot
ggplot(total_abundance, aes(x = Host, y = Total_Abundance * 100, color = Host)) +
  geom_jitter(
    position = position_jitter(width = 0.3, height = 0),
    size = 5,
    alpha = 0.7
  ) +
  scale_color_manual(values = c("Cattle" = "#6e2c00", "Goat" = "#f5b041")) +
  scale_y_continuous(
    breaks = y_breaks,
    trans = scales::pseudo_log_trans(sigma = 0.1),
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  labs(
    y = expression(italic(Campylobacter) * " relative abundance (%)"),
    x = NULL
  ) +
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    axis.title.y = element_text(size = 18, margin = margin(r = 10)),
    axis.text.x = element_text(size = 17, face = "bold"),
    panel.grid.major.y = element_line(color = "grey90"),
    panel.grid.minor.y = element_blank(),
    legend.position = "none"
  )


## Target species:

target_species <- c(
  "Campylobacter vicugnae", 
  "Campylobacter lanienae", 
  "Campylobacter devanensis",
  "Campylobacter porcelli"  # Added species
)

#1 - Dot Plot

livestock_long %>%
  filter(name %in% target_species) %>%  # <- Critical filter step
  ggplot(aes(x = Host, y = Abundance * 100, color = Host)) +
  geom_jitter(
    width = 0.2,       # Now correctly INSIDE geom_jitter()
    height = 0, 
    size = 4,           
    alpha = 0.7
  ) +
  facet_wrap(~name, scales = "free_y", ncol = 1) +
  scale_color_manual(values = c("Cattle" = "#6e2c00", "Goat" = "#f5b041")) +
  labs(
    y = "Relative abundance (%)", 
    x = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 18, margin = margin(r = 10)),
    axis.text.x = element_text(size = 16, face = "bold", color = "black"),
    axis.text.y = element_text(size = 14),
    strip.text = element_text(
      face = "italic", 
      size = 14,
      margin = margin(b = 10)
    )
  )

#Visualisation improvement:

target_species <- c(
  "Campylobacter vicugnae", 
  "Campylobacter lanienae", 
  "Campylobacter devanensis",
  "Campylobacter porcelli"
)

# Dot Plot with compact layout
livestock_long %>%
  filter(name %in% target_species) %>%
  ggplot(aes(x = Host, y = Abundance * 100, color = Host)) +
  geom_jitter(
    width = 0.2,
    height = 0, 
    size = 4,           
    alpha = 0.7
  ) +
  facet_wrap(~name, scales = "free_y", ncol = 1) +
  scale_color_manual(values = c("Cattle" = "#6e2c00", "Goat" = "#f5b041")) +
  labs(
    y = "Relative abundance (%)", 
    x = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 18, margin = margin(r = 5)),  # Reduced right margin
    axis.text.x = element_text(size = 16, face = "bold", color = "black"),
    axis.text.y = element_text(size = 14),
    strip.text = element_text(
      face = "italic", 
      size = 14,
      margin = margin(t = 3, b = 3)  # Reduced top/bottom margins
    ),
    panel.spacing.y = unit(0.2, "lines"),  # Reduced vertical spacing between facets
    plot.margin = margin(10, 15, 10, 15)   # Tighter overall plot margins
  )

# Test:

target_species <- c(
  "Campylobacter vicugnae", 
  "Campylobacter lanienae", 
  "Campylobacter devanensis",
  "Campylobacter porcelli"
)

livestock_long %>%
  filter(name %in% target_species) %>%
  ggplot(aes(x = Host, y = Abundance * 100, color = Host)) +
  geom_jitter(
    width = 0.2,
    height = 0, 
    size = 4,           
    alpha = 0.7
  ) +
  facet_wrap(~name, scales = "free_y", ncol = 1) +
  scale_color_manual(values = c("Cattle" = "#6e2c00", "Goat" = "#f5b041")) +
  labs(
    y = "Relative abundance (%)", 
    x = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 20, margin = margin(r = 5)),
    axis.text.x = element_text(size = 18, face = "bold", color = "black"),
    axis.text.y = element_text(size = 16),
    # Drastically reduced facet label margins
    strip.text = element_text(
      face = "italic", 
      size = 18,
      margin = margin(t = 1, b = 1.5)  # Removed vertical margins
    ),
    # Minimal space between facets
    panel.spacing.y = unit(1, "lines"),  # Reduced to near-zero
    # Tighter plot margins (top, right, bottom, left)
    plot.margin = margin(4, 30, 4, 30),
    # Remove excess space around facet headers
    strip.background = element_blank()
  )

#2 - Working

library(ggplot2)
library(viridis)

target_species <- c(
  "Campylobacter vicugnae",
  "Campylobacter lanienae", 
  "Campylobacter devanensis",
  "Campylobacter porcelli"
)

plot_data <- livestock_long %>% 
  filter(name %in% target_species, 
         !is.na(Abundance),
         Abundance > 0)

ggplot(plot_data, aes(x = Sample, y = Abundance * 100, fill = name)) +
  geom_col(position = "fill", width = 0.9) +
  facet_grid(~Host, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_viridis_d(
    option = "E",
    alpha = 0.85,
    labels = function(x) gsub("Campylobacter ", "C. ", x),
    name = "Species:"
  ) +
  labs(
    y = "Relative abundance (%)", 
    x = NULL
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.x = element_blank(),
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    strip.text.x = element_text(
      size = 18,
      face = "bold",
      margin = margin(t = 2, b = 2),  # Reduced vertical margin
      vjust = 1  # Align text to top of strip
    ),
    legend.text = element_text(face = "italic", size = 16),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.spacing.x = unit(0.5, "lines")  # Tighter between facets
  ) +
  guides(fill = guide_legend(
    title.position = "top",
    title.hjust = 0.5,
    label.position = "right",
    ncol = 1
  )) +
  geom_text(
    data = plot_data %>% distinct(Sample, Host),
    aes(x = Sample, y = -0.05, label = ""),
    inherit.aes = FALSE,
    show.legend = FALSE,
    size = 3,
    color = "grey40"
  )


### STATS

# ----------------------------
# 0. Load Libraries
# ----------------------------
library(tidyverse)
library(readxl)
library(ggpubr)

# ----------------------------
# 1. Load and Prepare Data
# ----------------------------
target_species <- c(
  "Campylobacter vicugnae",
  "Campylobacter lanienae", 
  "Campylobacter devanensis",
  "Campylobacter porcelli"
)

livestock_long <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_livestock_kraken2.xlsx") %>% 
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Host = ifelse(str_detect(Sample, "ug4|UG4|Ug4"), "Cattle", "Goat"),
    Host = factor(Host, levels = c("Cattle", "Goat"))
  )

# ----------------------------
# 2. Statistical Analysis
# ----------------------------
stats_results <- livestock_long %>%
  filter(name %in% target_species) %>%
  group_by(name) %>%
  summarise(
    wilcox_p_raw = wilcox.test(Abundance ~ Host, exact = FALSE)$p.value,
    fisher_p_raw = fisher.test(table(Abundance > 0, Host))$p.value,
    median_cattle = median(Abundance[Host == "Cattle"] * 100, na.rm = TRUE),
    median_goat = median(Abundance[Host == "Goat"] * 100, na.rm = TRUE),
    prev_cattle = mean(Abundance[Host == "Cattle"] > 0, na.rm = TRUE) * 100,
    prev_goat = mean(Abundance[Host == "Goat"] > 0, na.rm = TRUE) * 100
  ) %>%
  mutate(
    wilcox_sig = case_when(
      wilcox_p_raw < 0.001 ~ "***",
      wilcox_p_raw < 0.01 ~ "**",
      wilcox_p_raw < 0.05 ~ "*",
      TRUE ~ ""),
    wilcox_p = ifelse(wilcox_p_raw < 0.001, "<0.001", sprintf("%.3f", wilcox_p_raw)),
    fisher_p = ifelse(fisher_p_raw < 0.001, "<0.001", sprintf("%.3f", fisher_p_raw))
  )

# ----------------------------
# 3. Display Statistical Results
# ----------------------------
cat("\n=== STATISTICAL RESULTS ===\n")
stats_results %>%
  select(
    Species = name,
    `Wilcoxon p` = wilcox_p,
    `Fisher p` = fisher_p,
    Significance = wilcox_sig,
    `Median Cattle (%)` = median_cattle,
    `Median Goat (%)` = median_goat,
    `Prev. Cattle (%)` = prev_cattle,
    `Prev. Goat (%)` = prev_goat
  ) %>%
  print(n = Inf)

# Create automatic interpretation
cat("\n=== INTERPRETATION GUIDE ===\n")
stats_results %>%
  mutate(
    interpretation = paste(
      "For", name, ":",
      ifelse(wilcox_p_raw < 0.05,
             paste("Significant abundance difference (p =", wilcox_p, ")"),
             "No significant abundance difference"),
      "|",
      ifelse(fisher_p_raw < 0.05,
             paste("Significant prevalence difference (p =", fisher_p, ")"),
             "No significant prevalence difference")
    )
  ) %>%
  pull(interpretation) %>%
  walk(~cat("-", .x, "\n"))

# ----------------------------
# 4. Save Results
# ----------------------------
write_csv(stats_results, "campylobacter_species_stats.csv")
cat("\nResults saved to: campylobacter_species_stats.csv\n")

# ----------------------------
# 5. Prepare Plot Data (Corrected)
# ----------------------------
y_max <- livestock_long %>%
  filter(name %in% target_species) %>%
  group_by(name) %>%
  summarise(max_y = max(Abundance * 100, na.rm = TRUE) * 1.15)

plot_data_stats <- stats_results %>%
  left_join(y_max, by = "name")

# ----------------------------
# 6. Create Visualization
# ----------------------------
ggplot(livestock_long %>% filter(name %in% target_species), 
       aes(x = Host, y = Abundance * 100, color = Host)) +
  
  geom_jitter(width = 0.2, height = 0, size = 4, alpha = 0.7) +
  geom_boxplot(width = 0.3, alpha = 0, outlier.shape = NA) +
  
  geom_text(
    data = plot_data_stats,
    aes(x = 1.5, y = max_y, label = wilcox_sig),
    size = 8, color = "black", inherit.aes = FALSE,
    vjust = 0.5, hjust = 0.5
  ) +
  
  facet_wrap(~name, scales = "free_y", ncol = 1) +
  scale_color_manual(values = c("Cattle" = "#6e2c00", "Goat" = "#f5b041")) +
  
  labs(
    y = "Relative abundance (%)", 
    x = NULL,
    caption = "Significance: ***p < 0.001; **p < 0.01; *p < 0.05 (Wilcoxon test)"
  ) +
  theme_minimal(base_size = 16) +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 18, margin = margin(r = 15)),
    strip.text = element_text(face = "italic", size = 14, hjust = 0.05)
  )

##### TEST

# ----------------------------
# 0. Load Libraries
# ----------------------------
library(tidyverse)
library(readxl)
library(ggpubr)

# ----------------------------
# 1. Load and Prepare Data
# ----------------------------
target_species <- c(
  "Campylobacter vicugnae",
  "Campylobacter lanienae", 
  "Campylobacter devanensis",
  "Campylobacter porcelli"
)

livestock_long <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_livestock_kraken2.xlsx") %>% 
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Host = ifelse(str_detect(Sample, "ug4|UG4|Ug4"), "Cattle", "Goat"),
    Host = factor(Host, levels = c("Cattle", "Goat"))
  )

# ----------------------------
# 2. Statistical Analysis (With W Statistic)
# ----------------------------
stats_results <- livestock_long %>%
  filter(name %in% target_species) %>%
  group_by(name) %>%
  summarise(
    # Extract full Wilcoxon test results
    wilcox_test = list(wilcox.test(Abundance ~ Host, exact = FALSE)),
    # Extract W statistic (Mann-Whitney U)
    wilcox_W = wilcox_test[[1]]$statistic,
    wilcox_p_raw = wilcox_test[[1]]$p.value,
    
    # Fisher's exact test
    fisher_p_raw = fisher.test(table(Abundance > 0, Host))$p.value,
    
    # Descriptive statistics
    median_cattle = median(Abundance[Host == "Cattle"] * 100, na.rm = TRUE),
    median_goat = median(Abundance[Host == "Goat"] * 100, na.rm = TRUE),
    prev_cattle = mean(Abundance[Host == "Cattle"] > 0, na.rm = TRUE) * 100,
    prev_goat = mean(Abundance[Host == "Goat"] > 0, na.rm = TRUE) * 100
  ) %>%
  mutate(
    # Create significance labels
    wilcox_sig = case_when(
      wilcox_p_raw < 0.001 ~ "***",
      wilcox_p_raw < 0.01 ~ "**",
      wilcox_p_raw < 0.05 ~ "*",
      TRUE ~ ""
    ),
    # Format p-values for display
    wilcox_p = ifelse(wilcox_p_raw < 0.001, "<0.001", sprintf("%.3f", wilcox_p_raw)),
    fisher_p = ifelse(fisher_p_raw < 0.001, "<0.001", sprintf("%.3f", fisher_p_raw)),
    # Format W statistic
    wilcox_W = sprintf("W = %.1f", wilcox_W)
  ) %>%
  select(-wilcox_test)  # Remove temporary list column

# ----------------------------
# 3. Display Statistical Results
# ----------------------------
cat("\n=== STATISTICAL RESULTS ===\n")
stats_results %>%
  select(
    Species = name,
    `Wilcoxon W` = wilcox_W,
    `Wilcoxon p` = wilcox_p,
    `Fisher p` = fisher_p,
    Significance = wilcox_sig,
    `Median Cattle (%)` = median_cattle,
    `Median Goat (%)` = median_goat,
    `Prev. Cattle (%)` = prev_cattle,
    `Prev. Goat (%)` = prev_goat
  ) %>%
  print(n = Inf)

# ----------------------------
# 4. Save Results
# ----------------------------
write_csv(stats_results, "campylobacter_species_stats_with_W.csv")
cat("\nResults saved to: campylobacter_species_stats_with_W.csv\n")

# ----------------------------
# 5. Visualization with W Values
# ----------------------------
# (Previous plotting code remains the same, but you can modify annotations)


################################################################################
############################## NEW PLOTS #######################################
################################################################################

# ----------------------------
# 0. Load Libraries
# ----------------------------
library(tidyverse)
library(readxl)
library(ggpubr) # Required for stat_compare_means
# ----------------------------
# 1. Load and Prepare Data
# ----------------------------
target_species <- c(
  "Campylobacter vicugnae",
  "Campylobacter lanienae",
  "Campylobacter devanensis",
  "Campylobacter porcelli"
)
livestock_long <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_livestock_kraken2.xlsx") %>%
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Host = ifelse(str_detect(Sample, "ug4|UG4|Ug4"), "Cattle", "Goat"),
    Host = factor(Host, levels = c("Cattle", "Goat"))
  )

# ----------------------------
# 2. Statistical Analysis
# ----------------------------
stats_results <- livestock_long %>%
  filter(name %in% target_species) %>%
  group_by(name) %>%
  summarise(
    wilcox_p_raw = wilcox.test(Abundance ~ Host, exact = FALSE)$p.value,
    fisher_p_raw = fisher.test(table(Abundance > 0, Host))$p.value,
    median_cattle = median(Abundance[Host == "Cattle"] * 100, na.rm = TRUE),
    median_goat = median(Abundance[Host == "Goat"] * 100, na.rm = TRUE),
    prev_cattle = mean(Abundance[Host == "Cattle"] > 0, na.rm = TRUE) * 100,
    prev_goat = mean(Abundance[Host == "Goat"] > 0, na.rm = TRUE) * 100
  ) %>%
  mutate(
    wilcox_sig = case_when(
      wilcox_p_raw < 0.001 ~ "***",
      wilcox_p_raw < 0.01 ~ "**",
      wilcox_p_raw < 0.05 ~ "*",
      TRUE ~ ""
    ),
    wilcox_p = ifelse(wilcox_p_raw < 0.001, "<0.001", sprintf("%.3f", wilcox_p_raw)),
    fisher_p = ifelse(fisher_p_raw < 0.001, "<0.001", sprintf("%.3f", fisher_p_raw))
  )
# ----------------------------
# 3. Display Statistical Results
# ----------------------------
cat("\n=== STATISTICAL RESULTS ===\n")
stats_results %>%
  select(
    Species = name,
    `Wilcoxon p` = wilcox_p,
    `Fisher p` = fisher_p,
    Significance = wilcox_sig,
    `Median Cattle (%)` = median_cattle,
    `Median Goat (%)` = median_goat,
    `Prev. Cattle (%)` = prev_cattle,
    `Prev. Goat (%)` = prev_goat
  ) %>%
  print(n = Inf)
# Create automatic interpretation
cat("\n=== INTERPRETATION GUIDE ===\n")
stats_results %>%
  mutate(
    interpretation = paste(
      "For", name, ":",
      ifelse(wilcox_p_raw < 0.05,
             paste("Significant abundance difference (p =", wilcox_p, ")"),
             "No significant abundance difference"),
      "|",
      ifelse(fisher_p_raw < 0.05,
             paste("Significant prevalence difference (p =", fisher_p, ")"),
             "No significant prevalence difference")
    )
  ) %>%
  pull(interpretation) %>%
  walk(~cat("-", .x, "\n"))
# ----------------------------
# 4. Save Results
# ----------------------------
write_csv(stats_results, "campylobacter_species_stats.csv")
cat("\nResults saved to: campylobacter_species_stats.csv\n")

# ----------------------------
# 5. Prepare Plot Data (No changes needed, data is ready for ggplot)
# ----------------------------

# ----------------------------
# 6. Create Visualization
# ----------------------------
cattle_goat_plot <- ggplot(livestock_long %>% filter(name %in% target_species),
                           aes(x = Host, y = Abundance * 100 + 1, color = Host)) + # +1 for log scale, and convert to %
  
  # Add boxplot layer
  geom_boxplot(
    aes(fill = Host),       # Fill boxes by Host
    width = 0.6,            # Width of the boxes (from model)
    outlier.shape = NA,     # Hide default outliers, as geom_jitter will show individual points
    alpha = 0.8             # Transparency of boxes (from model)
  ) +
  # Add jittered points layer to show individual data points
  geom_jitter(
    width = 0.15,           # Spread points horizontally slightly (from model)
    size = 7,               # Size of points (from model)
    alpha = 0.7             # Transparency of points (from model)
  ) +
  # Add statistical comparison (Wilcoxon rank-sum test)
  stat_compare_means(
    method = "wilcox.test", # Non-parametric test
    comparisons = list(c("Cattle", "Goat")), # Specify the comparison to perform
    label = "p.format",     # Display p-value in a formatted string
    size = 6,               # Decreased size of p-value text
    bracket.size = 0.8,     # Thickness of the bracket (from model)
    tip.length = 0.02,      # Length of the tips of the bracket (from model)
    format.p.value = list(digits = 4) # Set number of decimal places for p-value formatting
  ) +
  # Set y-axis to a log10 scale
  scale_y_log10(
    breaks = c(1, 2, 11, 101), # Corresponding to original percentages: 0, 1, 10, 100
    labels = c("0", "1", "10", "100"), # Labels for original percentages
    expand = expansion(mult = c(0.05, 0.25)) # Expand y-axis limits (from model)
  ) +
  # Manually set fill colors for boxplots (NEW COLORS)
  scale_fill_manual(values = c("Cattle" = "#e69138", "Goat" = "#ffd966")) +
  # Manually set color for jittered points (NEW COLORS)
  scale_color_manual(values = c("Cattle" = "#e69138", "Goat" = "#ffd966")) +
  
  facet_wrap(~name, scales = "free_y", ncol = 1) +
  
  labs(
    y = expression("Relative abundance (%) + 1 (log"[10]*" scale)"), # Y-axis label updated for log+1
    x = NULL # No x-axis label
  ) +
  # Apply a minimal theme with adjusted base font size
  theme_minimal(base_size = 20) + # Increased base font size
  # Customize theme elements for better aesthetics and readability
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6), # From model
    axis.title.y = element_text(
      face = "bold",
      size = 22, # Increased size
      margin = margin(r = 15, l = 10) # From model
    ),
    axis.text.x = element_text(face = "bold", size = 20, color = "black"), # Increased size
    axis.text.y = element_text(color = "black", size = 20), # Increased size
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3), # From model
    panel.grid.minor = element_blank(), # From model
    plot.margin = margin(20, 20, 20, 30), # From model
    legend.position = "none", # Hide legend (already in your code)
    plot.title = element_blank(), # Removed plot title (from model)
    strip.text = element_text(face = "italic", size = 16, hjust = 0.05) # Increased size
  )

# ===== DISPLAY AND SAVE PLOT =====
# Print the plot object to display it in the R graphics device (if running interactively).
print(cattle_goat_plot)

# Save the generated plot to a PNG file.
ggsave("campylobacter_cattle_goat_abundance.png",
       plot = cattle_goat_plot,
       width = 7, height = 10, units = "in", dpi = 300)

cat("✅ Plot saved successfully to 'campylobacter_cattle_goat_abundance.png'!\n")

#### Save it in PDF format:

# -----------------------------------------------------------
## Save Plot in PDF Format (400 DPI)
# -----------------------------------------------------------

# Define the desired output file name
pdf_filename <- "campylobacter_cattle_goat_abundance.pdf"

# Save the plot using ggsave
ggsave(
  filename = pdf_filename,
  plot = cattle_goat_plot,
  device = "pdf",        # Explicitly set the device to PDF
  width = 7,             # Width in inches (match the PNG save)
  height = 10,           # Height in inches (match the PNG save)
  units = "in",
  dpi = 400              # Set the desired resolution to 400 dpi
)

cat(paste0("✅ Plot saved successfully to '", pdf_filename, "' with 400 DPI!\n"))



############################ ADJUSTMENT TO INCLUDE NUMERS 1 IN THE PLOT ########
################################################################################
################################################################################


# ----------------------------
# 0. Load Libraries
# ----------------------------
library(tidyverse)
library(readxl)
library(ggpubr) # Required for stat_compare_means

# ----------------------------
# 1. Load and Prepare Data
# ----------------------------
target_species <- c(
  "Campylobacter vicugnae",
  "Campylobacter lanienae",
  "Campylobacter devanensis",
  "Campylobacter porcelli"
)

# Note: Ensure this path is correct for your computer
livestock_long <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_livestock_kraken2.xlsx") %>%
  pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance") %>%
  mutate(
    Host = ifelse(str_detect(Sample, "ug4|UG4|Ug4"), "Cattle", "Goat"),
    Host = factor(Host, levels = c("Cattle", "Goat"))
  )

# ----------------------------
# 2. Statistical Analysis
# ----------------------------
stats_results <- livestock_long %>%
  filter(name %in% target_species) %>%
  group_by(name) %>%
  summarise(
    wilcox_p_raw = wilcox.test(Abundance ~ Host, exact = FALSE)$p.value,
    fisher_p_raw = fisher.test(table(Abundance > 0, Host))$p.value,
    median_cattle = median(Abundance[Host == "Cattle"] * 100, na.rm = TRUE),
    median_goat = median(Abundance[Host == "Goat"] * 100, na.rm = TRUE),
    prev_cattle = mean(Abundance[Host == "Cattle"] > 0, na.rm = TRUE) * 100,
    prev_goat = mean(Abundance[Host == "Goat"] > 0, na.rm = TRUE) * 100
  ) %>%
  mutate(
    wilcox_sig = case_when(
      wilcox_p_raw < 0.001 ~ "***",
      wilcox_p_raw < 0.01 ~ "**",
      wilcox_p_raw < 0.05 ~ "*",
      TRUE ~ ""
    ),
    wilcox_p = ifelse(wilcox_p_raw < 0.001, "<0.001", sprintf("%.3f", wilcox_p_raw)),
    fisher_p = ifelse(fisher_p_raw < 0.001, "<0.001", sprintf("%.3f", fisher_p_raw))
  )

# ----------------------------
# 3. Display and Save Statistical Results
# ----------------------------
cat("\n=== STATISTICAL RESULTS ===\n")
print(stats_results, n = Inf)

write_csv(stats_results, "campylobacter_species_stats.csv")
cat("\nResults saved to: campylobacter_species_stats.csv\n")

# ----------------------------
# 4. Create Visualization
# ----------------------------
cattle_goat_plot <- ggplot(livestock_long %>% filter(name %in% target_species),
                           aes(x = Host, y = Abundance * 100 + 1, color = Host)) + 
  
  geom_boxplot(
    aes(fill = Host),       
    width = 0.6,            
    outlier.shape = NA,     
    alpha = 0.8             
  ) +
  
  geom_jitter(
    width = 0.15,           
    size = 7,               
    alpha = 0.7             
  ) +
  
  stat_compare_means(
    method = "wilcox.test", 
    comparisons = list(c("Cattle", "Goat")), 
    label = "p.format",     
    size = 6,               
    bracket.size = 0.8,     
    tip.length = 0.02,      
    format.p.value = list(digits = 4) 
  ) +
  
  # Set y-axis to fixed scale to ensure '1' (1%) is visible for all species
  scale_y_log10(
    breaks = c(1, 2, 11, 101), 
    labels = c("0", "1", "10", "100"), 
    limits = c(0.9, 150),       # Expanded range to prevent "Removed rows" warnings
    oob = scales::squish        # Keeps points on the boundary instead of deleting them
  ) +
  
  scale_fill_manual(values = c("Cattle" = "#e69138", "Goat" = "#ffd966")) +
  scale_color_manual(values = c("Cattle" = "#e69138", "Goat" = "#ffd966")) +
  
  facet_wrap(~name, scales = "fixed", ncol = 1) +
  
  labs(
    y = expression("Relative abundance (%) + 1 (log"[10]*" scale)"), 
    x = NULL 
  ) +
  
  theme_minimal(base_size = 20) + 
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6), 
    axis.title.y = element_text(face = "bold", size = 22, margin = margin(r = 15, l = 10)),
    axis.text.x = element_text(face = "bold", size = 20, color = "black"), 
    axis.text.y = element_text(color = "black", size = 20), 
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3), 
    panel.grid.minor = element_blank(), 
    plot.margin = margin(20, 20, 20, 30), 
    legend.position = "none", 
    strip.text = element_text(face = "italic", size = 16, hjust = 0.05) 
  )

# ----------------------------
# 5. Display and Save Plot (PNG & PDF)
# ----------------------------
print(cattle_goat_plot)

# Save as PNG
ggsave("campylobacter_cattle_goat_abundance.png",
       plot = cattle_goat_plot,
       width = 7, height = 12, units = "in", dpi = 300)

# Save as PDF (Vector format - best for publications)
ggsave("campylobacter_cattle_goat_abundance.pdf",
       plot = cattle_goat_plot,
       width = 7, height = 12, units = "in", 
       device = "pdf", useDingbats = FALSE)

cat("✅ Plot saved as PNG and PDF successfully!\n")


########################## stocked bars abun ###################################
################################################################################
################################################################################

# 2 - Working (Updated with Magma palette)

library(ggplot2)
library(viridis)
library(tidyverse) # Ensure tidyverse is loaded for %>% and filter, mutate, etc.
library(readxl)    # Ensure readxl is loaded for read_excel

# Assuming 'livestock_long' is already loaded from previous steps.
# If not, you would need to load it here:
# livestock_long <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_livestock_kraken2.xlsx") %>%
#   pivot_longer(cols = -name, names_to = "Sample", values_to = "Abundance") %>%
#   mutate(
#     Host = ifelse(str_detect(Sample, "ug4|UG4|Ug4"), "Cattle", "Goat"),
#     Host = factor(Host, levels = c("Cattle", "Goat"))
#   )

target_species <- c(
  "Campylobacter vicugnae",
  "Campylobacter lanienae",
  "Campylobacter devanensis",
  "Campylobacter porcelli"
)

plot_data <- livestock_long %>%
  filter(name %in% target_species,
         !is.na(Abundance),
         Abundance > 0)

# Create the stacked bar plot with the Magma palette
stacked_bar_plot <- ggplot(plot_data, aes(x = Sample, y = Abundance * 100, fill = name)) +
  geom_col(position = "fill", width = 0.9) +
  facet_grid(~Host, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_viridis_d(
    option = "B", # Changed to "B" for the Magma palette
    alpha = 0.85,
    labels = function(x) gsub("Campylobacter ", "C. ", x),
    name = "Species:"
  ) +
  labs(
    y = "Relative abundance (%)",
    x = NULL
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.x = element_blank(),
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    strip.text.x = element_text(
      size = 18,
      face = "bold",
      margin = margin(t = 2, b = 2), # Reduced vertical margin
      vjust = 1 # Align text to top of strip
    ),
    legend.text = element_text(face = "italic", size = 16),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.spacing.x = unit(0.5, "lines") # Tighter between facets
  ) +
  guides(fill = guide_legend(
    title.position = "top",
    title.hjust = 0.5,
    label.position = "right",
    ncol = 1
  )) +
  geom_text(
    data = plot_data %>% distinct(Sample, Host), # Filter to get unique Sample-Host pairs
    aes(x = Sample, y = -0.05, label = ""), # This geom_text currently adds no visible labels
    inherit.aes = FALSE,
    show.legend = FALSE,
    size = 3,
    color = "grey40"
  )

# Display the plot
print(stacked_bar_plot)

# You might want to save this plot as well
ggsave("campylobacter_stacked_abundance_magma.png",
       plot = stacked_bar_plot,
       width = 10, height = 7, units = "in", dpi = 300)

cat("✅ Stacked bar plot saved successfully with Magma palette!\n")

