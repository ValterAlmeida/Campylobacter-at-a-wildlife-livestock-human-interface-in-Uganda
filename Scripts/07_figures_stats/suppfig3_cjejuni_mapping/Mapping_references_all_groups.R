# 1. Install and Load Packages
# You only need to run install.packages() once.
# install.packages("tidyverse")
library(tidyverse)
library(scales) # For formatting the y-axis labels

setwd("/Users/valter/Downloads/R/Campy_mapping")

# --- FILE LOADING AND TIDYING ---

# 2. Read the tab-separated file
# Use read_tsv, which handles the tab separation and is part of the tidyverse.
data_path <- "campy_species_read_counts_human_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# 3. Tidy the data (Convert from Wide to Long format)
campy_long <- campy_counts %>%
  # Pivot the count columns to a single column named 'Count'
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  # Clean up the species names for plotting (e.g., C_jejuni_Count -> C_jejuni)
  mutate(
    Species = gsub("_Count", "", Species)
  )

# 4. Summarize Data: Calculate the Total Count for each Species
species_summary <- campy_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  # Reorder the Species factor level by Total_Count in descending order
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# --- PLOT CREATION ---

# 5. Create the Bar Plot
bar_plot <- species_summary %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  # Use geom_col for data that already has its y-value calculated (Total_Count)
  geom_col() + 
  
  # Add value labels on top of the bars
  geom_text(
    aes(label = comma(Total_Count)), # Format labels with commas
    vjust = -0.5, 
    size = 4
  ) +
  
  # Customization
  labs(
    x = "Campylobacter Species",
    y = "Total mapped read count (across all individual samples)",
    fill = "Species"
  ) +
  
  # Use comma formatting for the Y-axis
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # Clean theme
  theme_minimal(base_size = 14) +
  
  # Rotate X-axis labels if species names were longer (not needed here, but good practice)
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none" # Hide legend since fill color is redundant with x-axis
  )

# 6. Display the plot
print(bar_plot)

# 7. Optional: Save the plot to your disk
# ggsave("campy_species_total_counts_barplot.png", plot = bar_plot, width = 7, height = 5)

########################### INDIVIDUAL BAR PLOT ################################
################################################################################
################################################################################

# Assuming you have already run the setwd() command successfully
# and the campy_long dataframe has been created from the previous script.

# --- 1. Load Tidyverse (if not already loaded) ---
# library(tidyverse)
# library(scales) # Needed for comma formatting

# --- 2. Create the Grouped Bar Plot (Individual Sample Breakdown) ---

individual_bar_plot <- campy_long %>%
  # Filter out samples where the count is zero if you want a cleaner plot, 
  # but we'll include them to show full sample set.
  
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # Use geom_col for the bar plot
  geom_col(position = position_dodge(width = 0.8), # Ensures bars for one sample are side-by-side
           width = 0.7) +
  
  # Customization
  labs(
    x = "Sample ID",
    y = "Mapped Read Count",
    fill = "Species"
  ) +
  
  # Use comma formatting for the Y-axis and set expansion for better look
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # Clean theme
  theme_minimal(base_size = 12) +
  
  # Improve readability for many samples:
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), # Rotate sample names
    panel.grid.major.x = element_blank() # Remove vertical grid lines for cleaner look
  )

# 3. Display the plot
print(individual_bar_plot)

# 4. Optional: Save the plot (recommended for high-quality export)
# ggsave("campy_individual_sample_counts_barplot.png", plot = individual_bar_plot, width = 12, height = 6)


################################################################################
################################################################################
########################## GORILLAS ############################################

# 1. Install and Load Packages
# You only need to run install.packages() once.
# install.packages("tidyverse")
library(tidyverse)
library(scales) # For formatting the y-axis labels

setwd("/Users/valter/Downloads/R/Campy_mapping")

# --- FILE LOADING AND TIDYING ---

# 2. Read the tab-separated file
# Use read_tsv, which handles the tab separation and is part of the tidyverse.
data_path <- "species_read_counts_gorillas_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# 3. Tidy the data (Convert from Wide to Long format)
campy_long <- campy_counts %>%
  # Pivot the count columns to a single column named 'Count'
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  # Clean up the species names for plotting (e.g., C_jejuni_Count -> C_jejuni)
  mutate(
    Species = gsub("_Count", "", Species)
  )

# 4. Summarize Data: Calculate the Total Count for each Species
species_summary <- campy_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  # Reorder the Species factor level by Total_Count in descending order
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# --- PLOT CREATION ---

# 5. Create the Bar Plot
bar_plot <- species_summary %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  # Use geom_col for data that already has its y-value calculated (Total_Count)
  geom_col() + 
  
  # Add value labels on top of the bars
  geom_text(
    aes(label = comma(Total_Count)), # Format labels with commas
    vjust = -0.5, 
    size = 4
  ) +
  
  # Customization
  labs(
    title = "Total Mapped Reads per Campylobacter Species",
    x = "Campylobacter Species",
    y = "Total Mapped Read Count (across all samples)",
    fill = "Species"
  ) +
  
  # Use comma formatting for the Y-axis
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # Clean theme
  theme_minimal(base_size = 14) +
  
  # Rotate X-axis labels if species names were longer (not needed here, but good practice)
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none" # Hide legend since fill color is redundant with x-axis
  )

# 6. Display the plot
print(bar_plot)

# 7. Optional: Save the plot to your disk
# ggsave("campy_species_total_counts_barplot.png", plot = bar_plot, width = 7, height = 5)

########################### INDIVIDUAL BAR PLOT ################################
################################################################################
################################################################################

# Assuming you have already run the setwd() command successfully
# and the campy_long dataframe has been created from the previous script.

# --- 1. Load Tidyverse (if not already loaded) ---
# library(tidyverse)
# library(scales) # Needed for comma formatting

# --- 2. Create the Grouped Bar Plot (Individual Sample Breakdown) ---

individual_bar_plot <- campy_long %>%
  # Filter out samples where the count is zero if you want a cleaner plot, 
  # but we'll include them to show full sample set.
  
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # Use geom_col for the bar plot
  geom_col(position = position_dodge(width = 0.8), # Ensures bars for one sample are side-by-side
           width = 0.7) +
  
  # Customization
  labs(
    x = "Sample ID",
    y = "Mapped Read Count",
    fill = "Species"
  ) +
  
  # Use comma formatting for the Y-axis and set expansion for better look
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # Clean theme
  theme_minimal(base_size = 12) +
  
  # Improve readability for many samples:
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), # Rotate sample names
    panel.grid.major.x = element_blank() # Remove vertical grid lines for cleaner look
  )

# 3. Display the plot
print(individual_bar_plot)

# 4. Optional: Save the plot (recommended for high-quality export)
# ggsave("campy_individual_sample_counts_barplot.png", plot = individual_bar_plot, width = 12, height = 6)


################################################################################
################################################################################
########################## LIVESTOCK ###########################################

########################## LIVESTOCK - TOTAL COUNTS ##############################

# 1. Install and Load Packages
# You only need to run install.packages() once.
# install.packages("tidyverse")
# install.packages("scales") 
library(tidyverse)
library(scales) # For formatting the y-axis labels

# !!! IMPORTANT: SET YOUR WORKING DIRECTORY !!!
# Change the path below to the actual location of your data file.
setwd("/Users/valter/Downloads/R/Campy_mapping") 

# --- FILE LOADING AND TIDYING ---

# 2. Read the tab-separated file - ADAPTED FILENAME
data_path <- "livestock_species_read_counts_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# 3. Tidy the data (Convert from Wide to Long format)
campy_long <- campy_counts %>%
  # Pivot the count columns to a single column named 'Count'
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  # Clean up the species names for plotting (e.g., C_jejuni_Count -> C_jejuni)
  mutate(
    Species = gsub("_Count", "", Species)
  )

# 4. Summarize Data: Calculate the Total Count for each Species
species_summary <- campy_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  # Reorder the Species factor level by Total_Count in descending order
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# --- PLOT CREATION ---

# 5. Create the Total Counts Bar Plot
bar_plot <- species_summary %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  # Use geom_col for data that already has its y-value calculated (Total_Count)
  geom_col() + 
  
  # Add value labels on top of the bars
  geom_text(
    aes(label = comma(Total_Count)), # Format labels with commas
    vjust = -0.5, 
    size = 4
  ) +
  
  # Customization - ADAPTED TITLE
  labs(
    title = "Total Mapped Reads per Campylobacter Species (Livestock)",
    x = "Campylobacter Species",
    y = "Total Mapped Read Count (across all samples)",
    fill = "Species"
  ) +
  
  # Use comma formatting for the Y-axis
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # Clean theme
  theme_minimal(base_size = 14) +
  
  # Rotate X-axis labels to prevent overlap if you have many species
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1), # Rotated for better readability
    legend.position = "none" # Hide legend
  )

# 6. Display the plot
print(bar_plot)
# 
# 7. Optional: Save the plot to your disk
# ggsave("campy_species_total_counts_livestock_barplot.png", plot = bar_plot, width = 8, height = 6)

########################### LIVESTOCK - INDIVIDUAL BAR PLOT #####################
################################################################################
################################################################################

# Assuming you have run the previous steps and the campy_long dataframe 
# from the livestock data has been created.

# --- 2. Create the Grouped Bar Plot (Individual Sample Breakdown) ---

individual_bar_plot <- campy_long %>%
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # Use geom_col for the bar plot
  geom_col(position = position_dodge(width = 0.8), # Ensures bars for one sample are side-by-side
           width = 0.7) +
  
  # Customization - ADAPTED TITLE
  labs(
    title = "Mapped Read Counts per Campylobacter Species by Individual Sample (Livestock)",
    x = "Sample ID",
    y = "Mapped Read Count",
    fill = "Species"
  ) +
  
  # Use comma formatting for the Y-axis and set expansion for better look
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # Clean theme
  theme_minimal(base_size = 12) +
  
  # Improve readability for many samples:
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), # Rotate sample names
    panel.grid.major.x = element_blank() # Remove vertical grid lines for cleaner look
  )

# 3. Display the plot
print(individual_bar_plot)
# 
# 4. Optional: Save the plot (recommended for high-quality export)
# ggsave("campy_individual_sample_counts_livestock_barplot.png", plot = individual_bar_plot, width = 12, height = 6)


##################### DIFFERENT COLOURS #############################


########################## LIVESTOCK - TOTAL COUNTS ##############################

# 1. Install and Load Packages
# You only need to run install.packages() once.
# install.packages("tidyverse")
# install.packages("scales")
# install.packages("RColorBrewer") # Install if you haven't used Brewer palettes before
library(tidyverse)
library(scales) # For formatting the y-axis labels
library(RColorBrewer) # For Brewer color palettes

# !!! IMPORTANT: SET YOUR WORKING DIRECTORY !!!
# Change the path below to the actual location of your data file.
setwd("/Users/valter/Downloads/R/Campy_mapping")

# --- FILE LOADING AND TIDYING ---

# 2. Read the tab-separated file - ADAPTED FILENAME
data_path <- "livestock_species_read_counts_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# 3. Tidy the data (Convert from Wide to Long format)
campy_long <- campy_counts %>%
  # Pivot the count columns to a single column named 'Count'
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  # Clean up the species names for plotting (e.g., C_jejuni_Count -> C_jejuni)
  mutate(
    Species = gsub("_Count", "", Species)
  )

# 4. Summarize Data: Calculate the Total Count for each Species
species_summary <- campy_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  # Reorder the Species factor level by Total_Count in descending order
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# --- PLOT CREATION ---

# 5. Create the Total Counts Bar Plot
bar_plot <- species_summary %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  # Use geom_col for data that already has its y-value calculated (Total_Count)
  geom_col() +
  
  # Add value labels on top of the bars
  geom_text(
    aes(label = comma(Total_Count)), # Format labels with commas
    vjust = -0.5,
    size = 4
  ) +
  
  # Customization - ADAPTED TITLE
  labs(
    title = "Total Mapped Reads per Campylobacter Species (Livestock)",
    x = "Campylobacter Species",
    y = "Total Mapped Read Count (across all samples)",
    fill = "Species"
  ) +
  
  # Use comma formatting for the Y-axis
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # --- COLOR CHANGE ADDED HERE ---
  # Using a Brewer palette, e.g., "Set3", "Dark2", "Paired", "Spectral".
  # You can choose a different one or use scale_fill_manual for specific colors.
  scale_fill_brewer(palette = "Paired") + 
  # If you want specific colors:
  # scale_fill_manual(values = c("C_jejuni" = "red", "C_coli" = "blue", "C_lari" = "green", ...)) +
  
  # Clean theme
  theme_minimal(base_size = 14) +
  
  # Rotate X-axis labels to prevent overlap if you have many species
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1), # Rotated for better readability
    legend.position = "none" # Hide legend
  )

# 6. Display the plot
print(bar_plot)
#
# 7. Optional: Save the plot to your disk
# ggsave("campy_species_total_counts_livestock_barplot.png", plot = bar_plot, width = 8, height = 6)

########################### LIVESTOCK - INDIVIDUAL BAR PLOT #####################
################################################################################
################################################################################

# Assuming you have run the previous steps and the campy_long dataframe
# from the livestock data has been created.

# --- 2. Create the Grouped Bar Plot (Individual Sample Breakdown) ---

individual_bar_plot <- campy_long %>%
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # Use geom_col for the bar plot
  geom_col(position = position_dodge(width = 0.8), # Ensures bars for one sample are side-by-side
           width = 0.7) +
  
  # Customization - ADAPTED TITLE
  labs(
    title = "Mapped Read Counts per Campylobacter Species by Individual Sample (Livestock)",
    x = "Sample ID",
    y = "Mapped Read Count",
    fill = "Species"
  ) +
  
  # Use comma formatting for the Y-axis and set expansion for better look
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # --- COLOR CHANGE ADDED HERE ---
  scale_fill_brewer(palette = "Dark2") + # Using a different Brewer palette here
  # If you want specific colors (make sure to list all species):
  # scale_fill_manual(values = c("C_jejuni" = "#FF5733", "C_coli" = "#337DFF", "C_lani" = "#33FF57", ...)) +
  
  # Clean theme
  theme_minimal(base_size = 12) +
  
  # Improve readability for many samples:
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), # Rotate sample names
    panel.grid.major.x = element_blank() # Remove vertical grid lines for cleaner look
  )

# 3. Display the plot
print(individual_bar_plot)
#
# 4. Optional: Save the plot (recommended for high-quality export)
# ggsave("campy_individual_sample_counts_livestock_barplot.png", plot = individual_bar_plot, width = 12, height = 6)

