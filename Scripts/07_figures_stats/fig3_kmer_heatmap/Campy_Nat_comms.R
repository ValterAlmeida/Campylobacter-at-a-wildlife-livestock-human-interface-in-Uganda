# Load the libraries
library(ggplot2)
library(reshape2)
library(pheatmap)
library(readxl)

# Read the Excel file
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_gorillas_kraken2.xlsx")

# Convert the data to long format
data_long <- melt(data, id.vars = "name", variable.name = "Sample", value.name = "Abundance")

# View the reshaped data
head(data_long)

# Convert the data to a matrix
data_matrix <- as.matrix(data[,-1])
rownames(data_matrix) <- data$name

# View the matrix
head(data_matrix)

# Create a heatmap using ggplot2
ggplot(data_long, aes(x = Sample, y = name, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Samples", y = "Campylobacter Species", fill = "Abundance")

# Create a heatmap using pheatmap
pheatmap(data_matrix, 
         color = colorRampPalette(c("white", "blue"))(50), 
         cluster_rows = TRUE, 
         cluster_cols = TRUE, 
         show_rownames = TRUE, 
         show_colnames = TRUE, 
         angle_col = 45)

#Scatter:

# Load necessary libraries
library(ggplot2)

# Convert data to long format (if not already done)
data_long <- melt(data, id.vars = "name", variable.name = "Sample", value.name = "Abundance")

# Scatter plot comparing two samples (e.g., ug001 and ug002)
ggplot(data_long, aes(x = `ug001_hostFilt_ug001`, y = `ug002_hostFilt_ug002`)) +
  geom_point(aes(color = name), size = 3, alpha = 0.7) +
  theme_minimal() +
  labs(x = "Sample ug001", y = "Sample ug002", color = "Campylobacter Species") +
  ggtitle("Scatter Plot of Abundance in Two Samples")

# Bar plot:

# Filter data for a single sample (e.g., ug001)
single_sample <- data_long[data_long$Sample == "ug001_hostFilt_ug001", ]

# Bar plot for a single sample
ggplot(single_sample, aes(x = name, y = Abundance)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Campylobacter Species", y = "Abundance", title = "Abundance in Sample ug001")

#Boxplot

# Boxplot of abundance by species
ggplot(data_long, aes(x = name, y = Abundance)) +
  geom_boxplot(fill = "lightblue", outlier.color = "red") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Campylobacter Species", y = "Abundance", title = "Distribution of Abundance by Species")

#Violin

# Violin plot of abundance by species
ggplot(data_long, aes(x = name, y = Abundance)) +
  geom_violin(fill = "lightgreen", trim = FALSE) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Campylobacter Species", y = "Abundance", title = "Distribution of Abundance by Species (Violin Plot)")

# Line plot

# Line plot for a specific species (e.g., Campylobacter jejuni)
jejuni_data <- data_long[data_long$name == "Campylobacter jejuni", ]

ggplot(jejuni_data, aes(x = Sample, y = Abundance, group = 1)) +
  geom_line(color = "blue") +
  geom_point(color = "red") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Abundance", title = "Abundance of Campylobacter jejuni Across Samples")

#Stacked Bar Plot #######

# Stacked bar plot
ggplot(data_long, aes(x = Sample, y = Abundance, fill = name)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Abundance", fill = "Campylobacter Species", title = "Stacked Bar Plot of Abundance by Sample")

#Faceted Plot

# Faceted plot by species
ggplot(data_long, aes(x = Sample, y = Abundance)) +
  geom_bar(stat = "identity", fill = "orange") +
  facet_wrap(~ name, scales = "free_y") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Abundance", title = "Abundance by Species (Faceted)")

# Dot Plot

# Dot plot ######
ggplot(data_long, aes(x = Sample, y = name, size = Abundance, color = Abundance)) +
  geom_point() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Campylobacter Species", size = "Abundance", color = "Abundance")

#### TEST 1 ###

# Dot Plot

# Dot plot with increased font sizes, italicized species names, and removed x-axis sample names
ggplot(data_long, aes(x = Sample, y = name, size = Abundance, color = Abundance)) +
  geom_point() +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis sample names
    axis.ticks.x = element_blank(), # Remove x-axis ticks (optional)
    axis.text.y = element_text(face = "italic", size = 16),  # Italicize and increase font size for y-axis text
    axis.title.x = element_text(size = 18),                 # Increase font size for x-axis title
    axis.title.y = element_text(size = 18),                 # Increase font size for y-axis title
    legend.title = element_text(size = 16),                 # Increase font size for legend title
    legend.text = element_text(size = 14)                   # Increase font size for legend text
  ) +
  labs(x = "Gorilla faecal samples", y = "Campylobacter Species", size = "Abundance", color = "Abundance")

# Bubble plot

# Bubble plot
ggplot(data_long, aes(x = Sample, y = name, size = Abundance, color = name)) +
  geom_point(alpha = 0.7) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Campylobacter Species", size = "Abundance", color = "Species", title = "Bubble Plot of Abundance")

#

# Load GGally for pairwise scatter plots
library(GGally)

# Select a subset of samples for pairwise comparison
sample_subset <- data[, c("ug001_hostFilt_ug001", "ug002_hostFilt_ug002", "ug003_hostFilt_ug003", "ug004_hostFilt_ug004")]

# Create pairwise scatter plot matrix
ggpairs(sample_subset) +
  theme_minimal() +
  labs(title = "Pairwise Scatter Plot Matrix of Samples")

#### HUMANS ####

# Read the Excel file
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_humans_kraken2.xlsx")

# Convert the data to long format
data_long <- melt(data, id.vars = "name", variable.name = "Sample", value.name = "Abundance")

# View the reshaped data
head(data_long)

# Convert the data to a matrix
data_matrix <- as.matrix(data[,-1])
rownames(data_matrix) <- data$name

# View the matrix
head(data_matrix)

# Create a heatmap using ggplot2
ggplot(data_long, aes(x = Sample, y = name, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Samples", y = "Campylobacter Species", fill = "Abundance")

### TEST 1 ###

# Create a heatmap with increased font sizes, italicized species names, and removed x-axis sample names
ggplot(data_long, aes(x = Sample, y = name, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),  # Remove x-axis sample names
    axis.ticks.x = element_blank(), # Remove x-axis ticks (optional)
    axis.text.y = element_text(face = "italic", size = 16),  # Italicize and increase font size for y-axis text
    axis.title.x = element_text(size = 18),                 # Increase font size for x-axis title
    axis.title.y = element_text(size = 18),                 # Increase font size for y-axis title
    legend.title = element_text(size = 16),                 # Increase font size for legend title
    legend.text = element_text(size = 14)                   # Increase font size for legend text
  ) +
  labs(x = "Human faecal samples", y = "Campylobacter Species", fill = "Abundance")


# Create a heatmap using pheatmap
pheatmap(data_matrix, 
         color = colorRampPalette(c("white", "blue"))(50), 
         cluster_rows = TRUE, 
         cluster_cols = TRUE, 
         show_rownames = TRUE, 
         show_colnames = TRUE, 
         angle_col = 45)

#Scatter:

# Load necessary libraries
library(ggplot2)

# Convert data to long format (if not already done)
data_long <- melt(data, id.vars = "name", variable.name = "Sample", value.name = "Abundance")

# Scatter plot comparing two samples (e.g., ug001 and ug002)
ggplot(data_long, aes(x = `ug001_hostFilt_ug001`, y = `ug002_hostFilt_ug002`)) +
  geom_point(aes(color = name), size = 3, alpha = 0.7) +
  theme_minimal() +
  labs(x = "Sample ug001", y = "Sample ug002", color = "Campylobacter Species") +
  ggtitle("Scatter Plot of Abundance in Two Samples")

# Bar plot:

# Filter data for a single sample (e.g., ug001)
single_sample <- data_long[data_long$Sample == "ug001_hostFilt_ug001", ]

# Bar plot for a single sample
ggplot(single_sample, aes(x = name, y = Abundance)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Campylobacter Species", y = "Abundance", title = "Abundance in Sample ug001")

#Boxplot

# Boxplot of abundance by species
ggplot(data_long, aes(x = name, y = Abundance)) +
  geom_boxplot(fill = "lightblue", outlier.color = "red") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Campylobacter Species", y = "Abundance", title = "Distribution of Abundance by Species")

#Violin

# Violin plot of abundance by species
ggplot(data_long, aes(x = name, y = Abundance)) +
  geom_violin(fill = "lightgreen", trim = FALSE) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Campylobacter Species", y = "Abundance", title = "Distribution of Abundance by Species (Violin Plot)")

# Line plot

# Line plot for a specific species (e.g., Campylobacter jejuni)
jejuni_data <- data_long[data_long$name == "Campylobacter jejuni", ]

ggplot(jejuni_data, aes(x = Sample, y = Abundance, group = 1)) +
  geom_line(color = "blue") +
  geom_point(color = "red") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Abundance", title = "Abundance of Campylobacter jejuni Across Samples")

#Stacked Bar Plot #######

# Stacked bar plot
ggplot(data_long, aes(x = Sample, y = Abundance, fill = name)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Abundance", fill = "Campylobacter Species", title = "Stacked Bar Plot of Abundance by Sample")

#Faceted Plot

# Faceted plot by species
ggplot(data_long, aes(x = Sample, y = Abundance)) +
  geom_bar(stat = "identity", fill = "orange") +
  facet_wrap(~ name, scales = "free_y") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Abundance", title = "Abundance by Species (Faceted)")

# Dot Plot

# Dot plot ######
ggplot(data_long, aes(x = Sample, y = name, size = Abundance, color = Abundance)) +
  geom_point() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Campylobacter Species", size = "Abundance", color = "Abundance", title = "Dot Plot of Abundance")

# Bubble plot

# Bubble plot
ggplot(data_long, aes(x = Sample, y = name, size = Abundance, color = name)) +
  geom_point(alpha = 0.7) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Campylobacter Species", size = "Abundance", color = "Species", title = "Bubble Plot of Abundance")

#### LIVESTOCK ####

# Read the Excel file
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/Orion_campy_livestock_kraken2.xlsx")

# Convert the data to long format
data_long <- melt(data, id.vars = "name", variable.name = "Sample", value.name = "Abundance")

# View the reshaped data
head(data_long)

# Convert the data to a matrix
data_matrix <- as.matrix(data[,-1])
rownames(data_matrix) <- data$name

# View the matrix
head(data_matrix)

# Create a heatmap using ggplot2
ggplot(data_long, aes(x = Sample, y = name, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Samples", y = "Campylobacter Species", fill = "Abundance")

# Create a heatmap using pheatmap
pheatmap(data_matrix, 
         color = colorRampPalette(c("white", "blue"))(50), 
         cluster_rows = TRUE, 
         cluster_cols = TRUE, 
         show_rownames = TRUE, 
         show_colnames = TRUE, 
         angle_col = 45)

#Scatter:

# Load necessary libraries
library(ggplot2)

# Convert data to long format (if not already done)
data_long <- melt(data, id.vars = "name", variable.name = "Sample", value.name = "Abundance")

# Scatter plot comparing two samples (e.g., ug001 and ug002)
ggplot(data_long, aes(x = `ug001_hostFilt_ug001`, y = `ug002_hostFilt_ug002`)) +
  geom_point(aes(color = name), size = 3, alpha = 0.7) +
  theme_minimal() +
  labs(x = "Sample ug001", y = "Sample ug002", color = "Campylobacter Species") +
  ggtitle("Scatter Plot of Abundance in Two Samples")

# Bar plot:

# Filter data for a single sample (e.g., ug001)
single_sample <- data_long[data_long$Sample == "ug001_hostFilt_ug001", ]

# Bar plot for a single sample
ggplot(single_sample, aes(x = name, y = Abundance)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Campylobacter Species", y = "Abundance", title = "Abundance in Sample ug001")

#Boxplot

# Boxplot of abundance by species
ggplot(data_long, aes(x = name, y = Abundance)) +
  geom_boxplot(fill = "lightblue", outlier.color = "red") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Campylobacter Species", y = "Abundance", title = "Distribution of Abundance by Species")

#Violin

# Violin plot of abundance by species
ggplot(data_long, aes(x = name, y = Abundance)) +
  geom_violin(fill = "lightgreen", trim = FALSE) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Campylobacter Species", y = "Abundance", title = "Distribution of Abundance by Species (Violin Plot)")

# Line plot

# Line plot for a specific species (e.g., Campylobacter jejuni)
jejuni_data <- data_long[data_long$name == "Campylobacter jejuni", ]

ggplot(jejuni_data, aes(x = Sample, y = Abundance, group = 1)) +
  geom_line(color = "blue") +
  geom_point(color = "red") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Abundance", title = "Abundance of Campylobacter jejuni Across Samples")

#Stacked Bar Plot #######

# Stacked bar plot
ggplot(data_long, aes(x = Sample, y = Abundance, fill = name)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Abundance", fill = "Campylobacter Species", title = "Stacked Bar Plot of Abundance by Sample")

#Faceted Plot

# Faceted plot by species
ggplot(data_long, aes(x = Sample, y = Abundance)) +
  geom_bar(stat = "identity", fill = "orange") +
  facet_wrap(~ name, scales = "free_y") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Abundance", title = "Abundance by Species (Faceted)")

# Dot Plot

# Dot plot ######
ggplot(data_long, aes(x = Sample, y = name, size = Abundance, color = Abundance)) +
  geom_point() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Campylobacter Species", size = "Abundance", color = "Abundance", title = "Dot Plot of Abundance")

# Bubble plot

# Bubble plot
ggplot(data_long, aes(x = Sample, y = name, size = Abundance, color = name)) +
  geom_point(alpha = 0.7) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Sample", y = "Campylobacter Species", size = "Abundance", color = "Species", title = "Bubble Plot of Abundance")


#### AGRF ALL ####

# Read the Excel file
data <- read_excel("/Users/valter/Downloads/R/Campy_Nat/agrf_all_hosts.xlsx")

# Convert the data to long format
data_long <- melt(data, id.vars = "name", variable.name = "Sample", value.name = "Abundance")

# View the reshaped data
head(data_long)

# Convert the data to a matrix
data_matrix <- as.matrix(data[,-1])
rownames(data_matrix) <- data$name

# View the matrix
head(data_matrix)

# Create a heatmap using ggplot2
ggplot(data_long, aes(x = Sample, y = name, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Samples", y = "Campylobacter Species", fill = "Abundance")

#Improving the plot:

#Step 1:

# Create heatmap with a custom color palette
ggplot(data_long, aes(x = Sample, y = name, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradientn(
    colours = c("white", "lightblue", "blue", "darkblue"), # Multi-step gradient
    values = scales::rescale(c(0, 0.1, 0.5, 1)), # Map colors to specific value ranges
    na.value = "white"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(face = "italic"),
    axis.title.y = element_text(face = "italic")
  ) +
  labs(x = "Samples", y = "Campylobacter Species", fill = "Abundance")

#Another test (FINAL VERSION):

library(dplyr)
library(ggplot2)
library(scales)

# Add grouping column and enforce sample order
data_long <- data_long %>%
  mutate(
    # Convert Sample to factor with numeric ordering (UG_DNA_01, UG_DNA_02...)
    Sample = factor(Sample, levels = paste0("UG_DNA_", sprintf("%02d", 1:30))),
    # Create groups with explicit ordering
    Group = case_when(
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 5 ~ "N-hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 10 ~ "Hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 15 ~ "H-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 20 ~ "H-non-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 25 ~ "Cattle",
      TRUE ~ "Goats"
    ) %>% factor(levels = c("N-hab gorillas", "Hab gorillas",
                            "H-clinical", "H-non-clinical",
                            "Cattle", "Goats"))
  )

ggplot(data_long, aes(x = Sample, y = name, fill = Abundance)) +
  geom_tile() +
  # Custom color gradient
  scale_fill_gradientn(
    colours = c("white", "lightblue", "blue", "darkblue"),
    values = rescale(c(0, 0.1, 0.5, 1)),
    na.value = "white"
  ) +
  # Group labeling and formatting
  facet_grid(~ Group, scales = "free_x", space = "free_x", switch = "x") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),          # Hide individual sample names
    axis.ticks.x = element_blank(),         # Remove x-axis ticks
    axis.text.y = element_text(face = "italic"),
    axis.title.y = element_text(face = "italic"),
    strip.placement = "outside",            # Place group labels below
    strip.text.x = element_text(
      angle = 0, 
      hjust = 0.5, 
      vjust = 1, 
      face = "bold",
      size = 10
    ),
    panel.spacing = unit(0, "lines")        # Remove space between groups
  ) +
  labs(x = "Sample groups", y = "Campylobacter Species", fill = "Abundance")


################################################################################
################################################################################
########################## Target species ######################################

library(dplyr)
library(ggplot2)
library(scales)

# Define target species with original names
target_species <- c(
  "Candidatus Campylobacter infans",
  "Campylobacter vicugnae",
  "Campylobacter jejuni",
  "Campylobacter devanensis",
  "Campylobacter coli"
)

# Create explicit ordering for species (top to bottom)
species_order <- rev(c(
  "Candidatus Campylobacter infans",  # Top position
  "Campylobacter vicugnae",
  "Campylobacter jejuni",
  "Campylobacter devanensis",
  "Campylobacter coli"               # Bottom position
))

# Add grouping column and enforce sample order
data_long <- data_long %>%
  mutate(
    # Convert Sample to factor with numeric ordering
    Sample = factor(Sample, levels = paste0("UG_DNA_", sprintf("%02d", 1:30))),
    # Create groups with explicit ordering
    Group = case_when(
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 5 ~ "N-hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 10 ~ "Hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 15 ~ "H-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 20 ~ "H-non-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 25 ~ "Cattle",
      TRUE ~ "Goats"
    ) %>% factor(levels = c("N-hab gorillas", "Hab gorillas",
                            "H-clinical", "H-non-clinical",
                            "Cattle", "Goats"))
  ) %>%
  # Filter to target species only
  filter(name %in% target_species) %>%
  # Reorder species with explicit ordering
  mutate(name = factor(name, levels = species_order))

# Create display names mapping
display_names <- c(
  "Candidatus Campylobacter infans" = "C. infans",
  "Campylobacter vicugnae" = "C. vicugnae",
  "Campylobacter jejuni" = "C. jejuni",
  "Campylobacter devanensis" = "C. devanensis",
  "Campylobacter coli" = "C. coli"
)

# Create the heatmap
ggplot(data_long, aes(x = Sample, y = name, fill = Abundance)) +
  geom_tile(color = "white", linewidth = 0.5) +
  # Blue color gradient with percentage formatting
  scale_fill_gradientn(
    colours = c("white", "lightblue", "blue", "darkblue"),
    values = rescale(c(0, 0.1, 0.5, 1)),
    na.value = "white",
    labels = scales::percent_format(accuracy = 0.1),
    name = "Relative Abundance (%)"
  ) +
  # Group labeling and formatting
  facet_grid(~ Group, scales = "free_x", space = "free_x", switch = "x") +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(face = "italic", size = 16),
    axis.title = element_blank(),
    strip.placement = "outside",
    strip.text.x = element_text(
      angle = 0, 
      hjust = 0.5, 
      vjust = 1, 
      face = "bold",
      size = 16,
      margin = margin(b = 10)
    ),
    panel.spacing = unit(0, "lines"),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.key.height = unit(2.5, "cm"),
    legend.key.width = unit(0.8, "cm"),
    legend.title = element_text(face = "bold", size = 16),
    legend.text = element_text(size = 14),
    plot.margin = margin(20, 20, 20, 20),
    legend.margin = margin(l = 15)
  ) +
  # Add group separation lines
  geom_vline(
    xintercept = seq(5.5, 25.5, by = 5), 
    color = "gray80", 
    linewidth = 0.8
  ) +
  # Apply display names to y-axis labels
  scale_y_discrete(labels = function(x) display_names[x])

# Save the plot
ggsave("campylobacter_species_heatmap_final.png", 
       width = 14,  # Wider to accommodate 30 samples
       height = 8,   # Height for 5 species
       dpi = 300)

################################################################################
################################################################################

# Another test (FINAL VERSION):

library(dplyr)
library(ggplot2)
library(scales)

# Add grouping column and enforce sample order
data_long <- data_long %>%
  mutate(
    # Convert Sample to factor with numeric ordering (UG_DNA_01, UG_DNA_02...)
    Sample = factor(Sample, levels = paste0("UG_DNA_", sprintf("%02d", 1:30))),
    # Create groups with explicit ordering
    Group = case_when(
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 5 ~ "N-hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 10 ~ "Hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 15 ~ "H-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 20 ~ "H-non-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 25 ~ "Cattle",
      TRUE ~ "Goats"
    ) %>% factor(levels = c("N-hab gorillas", "Hab gorillas",
                            "H-clinical", "H-non-clinical",
                            "Cattle", "Goats"))
  )

# --- SUGGESTED ADDITION: Abundance Cut-off ---

# Option 1: Filter based on a global minimum abundance across all data points
# This will remove any (species, sample) pair where abundance is below the threshold.
# If a species has at least one high abundance, it will remain in the dataset.
# data_long_filtered <- data_long %>%
#   filter(Abundance >= 0.0001) # Example: keep only abundances >= 0.01%

# Option 2: Filter out species that *never* exceed a certain abundance in *any* sample.
# This often makes more sense for "species detected".
# First, find the maximum abundance for each species across all samples
species_max_abundance <- data_long %>%
  group_by(name) %>%
  summarise(MaxAbundance = max(Abundance, na.rm = TRUE))

# Now, filter data_long to keep only species whose maximum abundance is above your threshold
# Let's try a threshold of 0.001 (0.1%) as a starting point.
abundance_cutoff <- 0.0005 # This means 0.1% relative abundance

species_to_keep <- species_max_abundance %>%
  filter(MaxAbundance >= abundance_cutoff) %>%
  pull(name)

data_long_filtered <- data_long %>%
  filter(name %in% species_to_keep)

# --- End of Suggested Addition ---

ggplot(data_long_filtered, aes(x = Sample, y = name, fill = Abundance)) + # Use data_long_filtered
  geom_tile() +
  # Custom color gradient
  scale_fill_gradientn(
    colours = c("white", "lightblue", "blue", "darkblue"),
    values = rescale(c(0, 0.1, 0.5, 1)),
    na.value = "white"
  ) +
  # Group labeling and formatting
  facet_grid(~ Group, scales = "free_x", space = "free_x", switch = "x") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),           # Hide individual sample names
    axis.ticks.x = element_blank(),          # Remove x-axis ticks
    axis.text.y = element_text(face = "italic"),
    axis.title.y = element_text(face = "italic"),
    strip.placement = "outside",             # Place group labels below
    strip.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      vjust = 1,
      face = "bold",
      size = 10
    ),
    panel.spacing = unit(0, "lines")         # Remove space between groups
  ) +
  labs(x = "Sample groups", y = "Campylobacter Species", fill = "Abundance")



####### Final version - High Quality ##########

# Another test (FINAL VERSION - BLACK FONTS, ADJUSTED LEGEND):

library(dplyr)
library(ggplot2)
library(scales)
library(readxl)

# --- Assuming 'data_long' is already loaded and processed from previous steps ---

# Add grouping column and enforce sample order
data_long <- data_long %>%
  mutate(
    Sample = factor(Sample, levels = paste0("UG_DNA_", sprintf("%02d", 1:30))),
    Group = case_when(
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 5 ~ "N-hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 10 ~ "Hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 15 ~ "H-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 20 ~ "H-non-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 25 ~ "Cattle",
      TRUE ~ "Goats"
    ) %>% factor(levels = c("N-hab gorillas", "Hab gorillas",
                            "H-clinical", "H-non-clinical",
                            "Cattle", "Goats"))
  )

# --- Abundance Cut-off ---
species_max_abundance <- data_long %>%
  group_by(name) %>%
  summarise(MaxAbundance = max(Abundance, na.rm = TRUE))
abundance_cutoff <- 0.0005
species_to_keep <- species_max_abundance %>%
  filter(MaxAbundance >= abundance_cutoff) %>%
  pull(name)
data_long_filtered <- data_long %>%
  filter(name %in% species_to_keep)

# --- Species Name Abbreviation ---
data_long_filtered <- data_long_filtered %>%
  mutate(
    PlotName = gsub("^Campylobacter\\s", "C. ", name, ignore.case = TRUE)
  )

# --- GGPLOT CODE (Black Fonts & Adjusted Legend) ---
max_abundance <- max(data_long_filtered$Abundance, na.rm = TRUE)

campy_heatmap <- ggplot(data_long_filtered, aes(x = Sample, y = PlotName, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradientn(
    colours = c("white", "lightblue", "blue", "darkblue"),
    values = rescale(c(0, max_abundance * 0.1, max_abundance * 0.5, max_abundance)),
    na.value = "white",
    labels = percent, 
    guide = guide_colorbar(
      title = "Abundance", 
      # ❗ MODIFIED: Font color to black ❗
      title.theme = element_text(size = 14, face = "bold", colour = "black"), 
      # ❗ MODIFIED: Font color to black, reduced bar size to help with label spacing ❗
      label.theme = element_text(size = 10, colour = "black"),
      barwidth = unit(8, "cm"), # Keep it reasonably wide
      barheight = unit(0.5, "cm")
    )
  ) +
  facet_grid(~ Group, scales = "free_x", space = "free_x", switch = "x") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(), 
    axis.ticks.x = element_blank(),
    
    # ❗ MODIFIED: Font color to black ❗
    axis.text.y = element_text(face = "italic", size = 12, colour = "black"), 
    
    axis.title.y = element_blank(),
    axis.title.x = element_blank(),
    
    strip.placement = "outside",
    strip.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      vjust = 1,
      face = "bold",
      size = 12,
      colour = "black" # ❗ MODIFIED: Font color to black ❗
    ),
    
    panel.spacing = unit(0, "lines"),
    
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    legend.position = "bottom",
    # ❗ MODIFIED: Font color to black ❗
    legend.title = element_text(size = 14, face = "bold", colour = "black"),
    legend.text = element_text(size = 10, colour = "black") # Handled by guide_colorbar label.theme
  ) +
  labs(fill = "Abundance") 

# Display the plot
print(campy_heatmap)

# -----------------------------------------------------------
## Save Plot in PDF Format (400 DPI)
# -----------------------------------------------------------

pdf_filename <- "campylobacter_heatmap_final_400dpi.pdf"

# Save the plot using ggsave
ggsave(
  filename = pdf_filename,
  plot = campy_heatmap,
  device = "pdf",
  width = 14,            
  height = 8,           
  units = "in",
  dpi = 400
)

cat(paste0("✅ Heatmap saved successfully to '", pdf_filename, "' with all final adjustments.\n"))



######### FINAL VERSION #######

####### Final version - High Quality ##########

# Another test (FINAL VERSION - BLACK FONTS, ADJUSTED LEGEND):

library(dplyr)
library(ggplot2)
library(scales)
library(readxl)

# --- Assuming 'data_long' is already loaded and processed from previous steps ---

# Add grouping column and enforce sample order
data_long <- data_long %>%
  mutate(
    Sample = factor(Sample, levels = paste0("UG_DNA_", sprintf("%02d", 1:30))),
    Group = case_when(
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 5 ~ "N-hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 10 ~ "Hab gorillas",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 15 ~ "H-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 20 ~ "H-non-clinical",
      as.numeric(gsub("UG_DNA_", "", Sample)) <= 25 ~ "Cattle",
      TRUE ~ "Goats"
    ) %>% factor(levels = c("N-hab gorillas", "Hab gorillas",
                            "H-clinical", "H-non-clinical",
                            "Cattle", "Goats"))
  )

# --- Abundance Cut-off ---
species_max_abundance <- data_long %>%
  group_by(name) %>%
  summarise(MaxAbundance = max(Abundance, na.rm = TRUE))
abundance_cutoff <- 0.0005
species_to_keep <- species_max_abundance %>%
  filter(MaxAbundance >= abundance_cutoff) %>%
  pull(name)
data_long_filtered <- data_long %>%
  filter(name %in% species_to_keep)

# --- Species Name Abbreviation ---
data_long_filtered <- data_long_filtered %>%
  mutate(
    PlotName = gsub("^Campylobacter\\s", "C. ", name, ignore.case = TRUE)
  )

# --- GGPLOT CODE (Increased Fonts, Wider Margins) ---
max_abundance <- max(data_long_filtered$Abundance, na.rm = TRUE)

campy_heatmap <- ggplot(data_long_filtered, aes(x = Sample, y = PlotName, fill = Abundance)) +
  geom_tile() +
  scale_fill_gradientn(
    colours = c("white", "lightblue", "blue", "darkblue"),
    values = rescale(c(0, max_abundance * 0.1, max_abundance * 0.5, max_abundance)),
    na.value = "white",
    labels = percent, 
    guide = guide_colorbar(
      title = "Abundance", 
      # ❗ MODIFIED: Font size increased from 16 to 17 ❗
      title.theme = element_text(size = 17, face = "bold", colour = "black"), 
      # ❗ MODIFIED: Font size increased from 12 to 13 ❗
      label.theme = element_text(size = 13, colour = "black"),
      barwidth = unit(9, "cm"), 
      barheight = unit(0.7, "cm")
    )
  ) +
  facet_grid(~ Group, scales = "free_x", space = "free_x", switch = "x") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(), 
    axis.ticks.x = element_blank(),
    
    # ❗ MODIFIED: Font size increased from 14 to 15 ❗
    axis.text.y = element_text(face = "italic", size = 15, colour = "black"), 
    
    axis.title.y = element_blank(),
    axis.title.x = element_blank(),
    
    strip.placement = "outside",
    strip.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      vjust = 1,
      face = "bold",
      # ❗ MODIFIED: Font size increased from 14 to 15 ❗
      size = 15, 
      colour = "black"
    ),
    
    panel.spacing = unit(0, "lines"),
    
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    legend.position = "bottom",
    # ❗ MODIFIED: Font size increased from 16 to 17 ❗
    legend.title = element_text(size = 17, face = "bold", colour = "black"),
    legend.text = element_text(size = 13, colour = "black"), # Also increased for consistency
    
    # ❗ MODIFIED: Increased all margins from 1.5 cm to 2 cm ❗
    plot.margin = unit(c(2, 2, 2, 2), "cm") 
  ) +
  labs(fill = "Abundance")  

# Display the plot
print(campy_heatmap)

# -----------------------------------------------------------
## Save Plot in PDF Format (400 DPI)
# -----------------------------------------------------------

pdf_filename <- "campylobacter_heatmap_final_400dpi_v3.pdf"

# Keep dimensions for proportional tile size
ggsave(
  filename = pdf_filename,
  plot = campy_heatmap,
  device = "pdf",
  width = 12,           
  height = 8,           
  units = "in",
  dpi = 400
)

cat(paste0("✅ Heatmap saved successfully to '", pdf_filename, "' with slightly increased font sizes and wider margins.\n"))


