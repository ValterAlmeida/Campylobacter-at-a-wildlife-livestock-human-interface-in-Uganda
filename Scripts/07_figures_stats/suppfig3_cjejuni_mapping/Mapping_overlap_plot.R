#### Campy - Mapping:

####### HUMAN SAMPLES:

#### 🧬 Campylobacter Read Count Analysis and Visualization 📊

# 1. Install and Load Packages
# You only need to run install.packages() once for each package.
# install.packages("tidyverse")
# install.packages("scales")
library(tidyverse)
library(scales) # For formatting the axis labels (e.g., comma, percent)

# Set the working directory to where your data file is located
setwd("/Users/valter/Downloads/R/Campy_mapping")

# ----------------------------------------------------------------------
# 2. FILE LOADING AND TIDYING
# ----------------------------------------------------------------------

# Read the tab-separated file
data_path <- "campy_species_read_counts_human_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# Tidy the data (Convert from Wide to Long format)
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

# ----------------------------------------------------------------------
# 3. BAR PLOT 1: TOTAL READS PER SPECIES (Summary Plot)
# ----------------------------------------------------------------------

# Summarize Data: Calculate the Total Count for each Species
species_summary <- campy_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  # Reorder the Species factor level by Total_Count in descending order
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# Create the Total Counts Bar Plot
bar_plot <- species_summary %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  geom_col() + 
  
  # Add value labels on top of the bars
  geom_text(
    aes(label = comma(Total_Count)), 
    vjust = -0.5, 
    size = 4
  ) +
  
  labs(
    title = "Total Mapped Reads per Campylobacter Species",
    x = "Campylobacter Species",
    y = "Total Mapped Read Count (across all samples)",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none"
  )

print(bar_plot)
# ggsave("campy_species_total_counts_barplot.png", plot = bar_plot, width = 7, height = 5)

# ----------------------------------------------------------------------
# 4. BAR PLOT 2: INDIVIDUAL SAMPLE BREAKDOWN (Grouped Plot)
# ----------------------------------------------------------------------

individual_bar_plot <- campy_long %>%
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # Ensures bars for one sample are side-by-side
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  
  labs(
    title = "Mapped Read Count for Each Species per Individual Sample",
    x = "Sample ID",
    y = "Mapped Read Count",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.grid.major.x = element_blank()
  )

print(individual_bar_plot)
# ggsave("campy_individual_sample_counts_barplot.png", plot = individual_bar_plot, width = 12, height = 6)


# ----------------------------------------------------------------------
# 5. FINAL DENSITY PLOT: Abundance Distribution (Customized)
# ----------------------------------------------------------------------

# --- A. Define Custom Colors (Using your requested colours) ---
custom_colors <- c(
  "C_infans" = "#45818e",  # Your Teal
  "C_sp900"  = "#d9ead3",  # Your Light Green
  "C_jejuni" = "#F5E5DC",  # Vibrant Purple (Changed for clarity)
  "C_coli"   = "#912C04"   # Darker Gold/Yellow (Ensures visibility)
)

# --- B. Define Legend Labels with Mixed Italics ---
legend_labels <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = "C. sp900539255", # Plain text
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli"))
)

# --- C. Create the Standard Density Plot ---
final_density_plot <- campy_long %>%
  filter(Count > 0) %>%
  
  # aes: X is the Count, Y is the Scaled Density (highest peak = 1)
  ggplot(aes(x = Count, y = after_stat(scaled), fill = Species, color = Species)) +
  
  # Density Layer with Transparency
  geom_density(alpha = 0.6, linewidth = 0.8) +
  
  # --- COLORS & LEGEND ORDER ---
  scale_fill_manual(
    values = custom_colors,
    labels = legend_labels,
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli") # Set the desired order
  ) +
  
  scale_color_manual(
    values = custom_colors,
    labels = legend_labels,
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli")
  ) +
  
  # --- AXIS FORMATTING & LABELS ---
  scale_x_continuous(labels = scales::comma) + 
  
  labs(
    title = "Abundance Distribution of Campylobacter Species",
    x = "Mapped read count of Campylobacter species in human samples", # Bottom Axis
    y = "Relative density (scaled)", # Side Axis
    fill = "Species",
    color = "Species"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    legend.text.align = 0
  )

print(final_density_plot)
# ggsave("campy_final_density_plot.png", plot = final_density_plot, width = 9, height = 6)


#####################################

############## WITHOUT SCALED)


#### 🧬 Campylobacter Read Count Analysis and Visualization 📊

# 1. Install and Load Packages
library(tidyverse)
library(scales) # For formatting the axis labels (e.g., comma, percent)

# Set the working directory to where your data file is located
setwd("/Users/valter/Downloads/R/Campy_mapping")

# ----------------------------------------------------------------------
# 2. FILE LOADING AND TIDYING
# ----------------------------------------------------------------------

# Read the tab-separated file
data_path <- "campy_species_read_counts_human_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# Tidy the data (Convert from Wide to Long format)
campy_long <- campy_counts %>%
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  mutate(
    Species = gsub("_Count", "", Species)
  )

# ... (Bar Plot 1 and 2 code omitted for brevity but remain unchanged) ...

# ----------------------------------------------------------------------
# 5. FINAL DENSITY PLOT: Abundance Distribution (Raw Density)
# ----------------------------------------------------------------------

# --- A. Define Custom Colors (Using your requested colours) ---
custom_colors <- c(
  "C_infans" = "#45818e",  # Your Teal
  "C_sp900"  = "#d9ead3",  # Your Light Green
  "C_jejuni" = "#F5E5DC",  # Vibrant Purple (Your choice)
  "C_coli"   = "#912C04"   # Darker Gold/Yellow (Your choice)
)

# --- B. Define Legend Labels with Mixed Italics ---
legend_labels <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = "C. sp900539255", 
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli"))
)

# --- C. Create the Standard Density Plot (Raw Density) ---
final_density_plot_raw <- campy_long %>%
  filter(Count > 0) %>%
  
  # **CRITICAL CHANGE HERE: Removed y = after_stat(scaled).**
  # Y defaults to raw probability density.
  ggplot(aes(x = Count, fill = Species, color = Species)) +
  
  geom_density(alpha = 0.6, linewidth = 0.8) +
  
  # --- COLORS & LEGEND ORDER ---
  scale_fill_manual(
    values = custom_colors,
    labels = legend_labels,
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli")
  ) +
  
  scale_color_manual(
    values = custom_colors,
    labels = legend_labels,
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli")
  ) +
  
  # --- AXIS FORMATTING & LABELS ---
  scale_x_continuous(labels = scales::comma) + 
  
  labs(
    x = "Mapped read count of Campylobacter species in human samples",
    # **Y-AXIS LABEL CHANGE**
    y = "Probability density", 
    fill = "Species",
    color = "Species"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    legend.text.align = 0
  )

print(final_density_plot_raw)
# ggsave("campy_final_density_plot_raw.png", plot = final_density_plot_raw, width = 9, height = 6)



###### IMPROVING THE PLOT - 27/06/2026 #########################################


#### 🧬 Campylobacter Read Count Analysis and Visualization 📊

# 1. Install and Load Packages
library(tidyverse)
library(scales) 

# Set working directory
setwd("/Users/valter/Downloads/R/Campy_mapping")

# ----------------------------------------------------------------------
# 2. FILE LOADING AND TIDYING
# ----------------------------------------------------------------------
data_path <- "campy_species_read_counts_human_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

campy_long <- campy_counts %>%
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  mutate(
    Species = gsub("_Count", "", Species)
  )

# ----------------------------------------------------------------------
# 5. FINAL DENSITY PLOT: Abundance Distribution (Raw Density)
# ----------------------------------------------------------------------

# --- A. Define Custom Colors ---
custom_colors <- c(
  "C_infans" = "#45818e", 
  "C_sp900"  = "#d9ead3", 
  "C_jejuni" = "#F5E5DC", 
  "C_coli"   = "#912C04" 
)

# --- B. Define Legend Labels with Mixed Italics ---
legend_labels <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = expression(italic("C.")~"sp900539255"), # Added italics here for consistency
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli"))
)

# --- C. Create the Standard Density Plot ---
final_density_plot_raw <- campy_long %>%
  filter(Count > 0) %>%
  ggplot(aes(x = Count, fill = Species, color = Species)) +
  
  geom_density(alpha = 0.6, linewidth = 1.0) + # Slightly thicker line for visibility
  
  # --- COLORS & LEGEND ORDER ---
  scale_fill_manual(
    values = custom_colors,
    labels = legend_labels,
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli")
  ) +
  
  scale_color_manual(
    values = custom_colors,
    labels = legend_labels,
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli")
  ) +
  
  # --- AXIS FORMATTING & LABELS ---
  scale_x_continuous(labels = scales::comma) + 
  
  labs(
    # ITALICIZED Campylobacter HERE:
    x = expression("Mapped read count of"~italic("Campylobacter")~"species in human samples"),
    y = "Probability density", 
    fill = "Species",
    color = "Species"
  ) +
  
  # --- THEME AND FONT ADJUSTMENTS ---
  theme_minimal(base_size = 20) + # Increased base font size significantly
  theme(
    legend.text.align = 0,
    axis.title.x = element_text(size = 22, margin = margin(t = 15)),
    axis.title.y = element_text(size = 22, margin = margin(r = 15)),
    legend.title = element_text(size = 20, face = "bold"),
    panel.grid.minor = element_blank() # Cleaned up background
  )

# 3. Display the plot
print(final_density_plot_raw)

# 4. Save the plot - "SHORTER" ASPECT RATIO
# By increasing width and decreasing height, the plot appears "flatter/shorter"
ggsave("campy_final_density_plot_shorter.png", 
       plot = final_density_plot_raw, 
       width = 12, 
       height = 5, 
       dpi = 400)















################################################################################
################################################################################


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


# 1. Define Custom Colors
# I adjusted C. coli to a Darker Gold (#DAA520) so it is visible on white paper
custom_colors <- c(
  "C_sp900"  = "#d9ead3",  # Your Light Green
  "C_infans" = "#45818e",  # Your Teal
  "C_jejuni" = "#F5E5DC",  # Vibrant Purple
  "C_coli"   = "#912C04"   # Goldenrod (Darker yellow, much easier to see)
)

# 2. Define Legend Labels with Mixed Italics
# We use expression() to mix italic and plain text
legend_labels <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = "C. sp900539255", # Plain text
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli"))
)

# 3. Create the Standard Density Plot (Mountains)
final_plot <- campy_long %>%
  filter(Count > 0) %>%
  
  # aes: X is the Count, Y is the Scaled Density
  ggplot(aes(x = Count, y = after_stat(scaled), fill = Species, color = Species)) +
  
  # Density Layer
  geom_density(alpha = 0.6, linewidth = 0.8) +
  
  # --- COLORS & LEGEND ORDER ---
  scale_fill_manual(
    values = custom_colors,
    labels = legend_labels,
    # This forces the legend order exactly as you asked
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli")
  ) +
  
  scale_color_manual(
    values = custom_colors,
    labels = legend_labels,
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli")
  ) +
  
  # --- AXIS FORMATTING ---
  scale_x_continuous(labels = scales::comma) + 
  
  # --- LABELS ---
  labs(
    # Bottom Axis
    x = "Mapped read count of Campylobacter species in human samples", 
    # Side Axis
    y = "Relative density (scaled)",
    fill = "Species",
    color = "Species"
  ) +
  
  theme_minimal(base_size = 14) +
  
  # Ensure the legend text aligns correctly despite the expressions
  theme(
    legend.text.align = 0
  )

print(final_plot)




################################################################################
################################################################################


# Define custom colors mapped to specific Species names
campy_colors <- c(
  "C_sp900"  = "#d9ead3", # Light Green (Your request)
  "C_infans" = "#45818e", # Teal/Blue (Your request)
  "C_jejuni" = "#8e44ad", # Purple (Standard "Wisteria" purple)
  "C_coli"   = "#f1c40f"  # Yellow (Standard "Sunflower" yellow - easier to read than pure yellow)
)


# Assuming you have the campy_long dataframe.

density_plot <- campy_long %>%
  # Filter out zero counts for a cleaner distribution shape
  filter(Count > 0) %>%
  
  ggplot(aes(x = Count, fill = Species, color = Species)) +
  
  # Use geom_density to visualize the distribution
  geom_density(alpha = 0.4, linewidth = 0.8) +
  
  # Use the raw scale on X-axis (as determined by diagnosis)
  scale_x_continuous(labels = scales::comma) +
  
  # Customization
  labs(
    title = "Overlaid Abundance Distribution of Campylobacter Species",
    x = "Mapped Read Count",
    y = "Density",
    fill = "Species",
    color = "Species"
  ) +
  
  theme_minimal(base_size = 14)

print(density_plot)

################################################################################
################################################################################

# install.packages("ggridges")
library(ggridges)

# Assuming you have the campy_long dataframe.

ridge_plot <- campy_long %>%
  # Filter out zero counts
  filter(Count > 0) %>%
  
  ggplot(aes(x = Count, y = Species, fill = Species)) +
  
  # Use geom_density_ridges
  geom_density_ridges(
    alpha = 0.8,
    scale = 3, # Controls how much the distributions overlap
    rel_min_height = 0.005 # Hides tiny tails
  ) +
  
  # Use the raw scale on X-axis
  scale_x_continuous(labels = scales::comma, expand = c(0, 0)) +
  
  # Customization
  labs(
    title = "Density Ridge Plot of Campylobacter Species Abundances",
    subtitle = "Comparing the concentration and spread of read counts",
    x = "Mapped Read Count",
    y = "Campylobacter Species"
  ) +
  
  theme_ridges() + # Specific theme for ggridges plots
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5))

print(ridge_plot)


################################################################################



# 1. Prepare data with Total Sample Count and Dominant Species
campy_depth_dominant <- campy_long %>%
  # Calculate total reads for the sample
  group_by(Sample) %>%
  mutate(Total_Reads = sum(Count)) %>%
  ungroup() %>%
  
  # Find dominant species (re-run this block if needed)
  group_by(Sample) %>%
  slice_max(Count) %>%
  ungroup() %>%
  select(Sample, Dominant = Species, Total_Reads) %>%
  
  # Clean up the dominant species name
  mutate(Dominant = gsub("_Count", "", Dominant)) %>%
  
  # Keep only unique rows per sample (since we only care about the sample's total count and its dominant species)
  distinct(Sample, .keep_all = TRUE)


# 2. Plotting: Density Ridge Plot of Total Reads (X-axis) vs. Dominant Species (Y-axis)
# You still need the 'ggridges' package loaded: library(ggridges)

ridge_plot_total_reads <- campy_depth_dominant %>%
  ggplot(aes(x = Total_Reads, y = Dominant, fill = Dominant)) +
  
  geom_density_ridges(
    alpha = 0.8,
    scale = 2, 
    rel_min_height = 0.01 
  ) +
  
  # Use raw count labels for the Total Reads on the X-axis
  scale_x_continuous(labels = scales::comma) +
  
  # Customization
  labs(
    title = "Distribution of Total Sample Read Depth by Dominant Species",
    subtitle = "X-axis is the total number of mapped reads in the human sample",
    x = "Total Mapped Read Count (Sum of all 4 species)",
    y = "Dominant Campylobacter Species"
  ) +
  
  theme_ridges() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5))

print(ridge_plot_total_reads)



################################################################################
################################################################################

########## GORILLA SAMPLES

#### 🦍 Campylobacter Read Count Analysis and Visualization (Gorilla Samples) 📊

# 1. Install and Load Packages
# You only need to run install.packages() once for each package.
# install.packages("tidyverse")
# install.packages("scales")
library(tidyverse)
library(scales) # For formatting the axis labels (e.g., comma, percent)

# Set the working directory to where your data file is located
setwd("/Users/valter/Downloads/R/Campy_mapping")

# ----------------------------------------------------------------------
# 2. FILE LOADING AND TIDYING
# ----------------------------------------------------------------------

# **CRITICAL CHANGE: Use the gorilla data file path**
data_path <- "species_read_counts_gorillas_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# Tidy the data (Convert from Wide to Long format)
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

# ----------------------------------------------------------------------
# 3. BAR PLOT 1: TOTAL READS PER SPECIES (Summary Plot)
# ----------------------------------------------------------------------

# Summarize Data: Calculate the Total Count for each Species
species_summary <- campy_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  # Reorder the Species factor level by Total_Count in descending order
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# Create the Total Counts Bar Plot
bar_plot <- species_summary %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  geom_col() + 
  
  # Add value labels on top of the bars
  geom_text(
    aes(label = comma(Total_Count)), 
    vjust = -0.5, 
    size = 4
  ) +
  
  labs(
    # **TITLE CHANGE: Gorilla Samples**
    title = "Total Mapped Reads per Campylobacter Species (Gorilla Samples)",
    x = "Campylobacter Species",
    y = "Total Mapped Read Count (across all samples)",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none"
  )

print(bar_plot)
# ggsave("campy_species_total_counts_gorilla_barplot.png", plot = bar_plot, width = 7, height = 5)

# ----------------------------------------------------------------------
# 4. BAR PLOT 2: INDIVIDUAL SAMPLE BREAKDOWN (Grouped Plot)
# ----------------------------------------------------------------------

individual_bar_plot <- campy_long %>%
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # Ensures bars for one sample are side-by-side
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  
  labs(
    # **TITLE CHANGE: Gorilla Samples**
    title = "Mapped Read Count for Each Species per Individual Gorilla Sample",
    x = "Gorilla Sample ID",
    y = "Mapped Read Count",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.grid.major.x = element_blank()
  )

print(individual_bar_plot)
# ggsave("campy_individual_gorilla_counts_barplot.png", plot = individual_bar_plot, width = 12, height = 6)


# ----------------------------------------------------------------------
# 5. FINAL DENSITY PLOT: Abundance Distribution (Customized)
# ----------------------------------------------------------------------

# --- A. Define Custom Colors (Using your exact requested colours for this run) ---
custom_colors <- c(
  "C_infans" = "#45818e",   # Your Teal
  "C_sp900"  = "#d9ead3",   # Your Light Green
  "C_jejuni" = "#6B4812",   # Your Light/Vibrant Purple
  "C_coli"   = "#B38642"    # Your Dark Brown/Red
)

# --- B. Define Legend Labels with Mixed Italics ---
legend_labels <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = "C. sp900539255", 
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli"))
)

# --- C. Create the Standard Density Plot ---
final_density_plot <- campy_long %>%
  filter(Count > 0) %>%
  
  # aes: X is the Count, Y is the Scaled Density (highest peak = 1)
  ggplot(aes(x = Count, y = after_stat(scaled), fill = Species, color = Species)) +
  
  # Density Layer with Transparency
  geom_density(alpha = 0.6, linewidth = 0.8) +
  
  # --- COLORS & LEGEND ORDER ---
  scale_fill_manual(
    values = custom_colors,
    labels = legend_labels,
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli") # Set the desired order
  ) +
  
  scale_color_manual(
    values = custom_colors,
    labels = legend_labels,
    breaks = c("C_infans", "C_sp900", "C_jejuni", "C_coli")
  ) +
  
  # --- AXIS FORMATTING & LABELS ---
  scale_x_continuous(labels = scales::comma) + 
  
  labs(
    title = "Abundance Distribution of Campylobacter Species (Gorilla Samples)",
    # **X-AXIS CHANGE: Gorilla Samples**
    x = "Mapped read count of Campylobacter species in gorilla samples", 
    y = "Relative density (scaled)",
    fill = "Species",
    color = "Species"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    legend.text.align = 0
  )

print(final_density_plot)
# ggsave("campy_final_gorilla_density_plot.png", plot = final_density_plot, width = 9, height = 6)



############## LIVESTOCK SAMPLES:

#### 🐑 Campylobacter Read Count Analysis and Visualization (Livestock Samples) 📊

# 1. Install and Load Packages
library(tidyverse)
library(scales) # For formatting the axis labels (e.g., comma, percent)

# Set the working directory to where your data file is located
setwd("/Users/valter/Downloads/R/Campy_mapping")

# ----------------------------------------------------------------------
# 2. FILE LOADING AND TIDYING
# ----------------------------------------------------------------------

# **CRITICAL CHANGE: Use the livestock data file path**
data_path <- "livestock_species_read_counts_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# Tidy the data (Convert from Wide to Long format) - Handles 8 species automatically
campy_long <- campy_counts %>%
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  # Clean up the species names for plotting
  mutate(
    Species = gsub("_Count", "", Species)
  )

# ----------------------------------------------------------------------
# 3. BAR PLOT 1: TOTAL READS PER SPECIES (Summary Plot)
# ----------------------------------------------------------------------

# Summarize Data: Calculate the Total Count for each Species
species_summary <- campy_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  # Reorder the Species factor level by Total_Count in descending order
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# Create the Total Counts Bar Plot
bar_plot <- species_summary %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  geom_col() + 
  
  geom_text(
    aes(label = comma(Total_Count)), 
    vjust = -0.5, 
    size = 4
  ) +
  
  labs(
    # **TITLE CHANGE: Livestock Samples**
    title = "Total Mapped Reads per Campylobacter Species (Livestock Samples)",
    x = "Campylobacter Species",
    y = "Total Mapped Read Count (across all samples)",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1), # Rotate for 8 species
    legend.position = "none"
  )

print(bar_plot)
# ggsave("campy_species_total_counts_livestock_barplot.png", plot = bar_plot, width = 10, height = 6)

# ----------------------------------------------------------------------
# 4. BAR PLOT 2: INDIVIDUAL SAMPLE BREAKDOWN (Grouped Plot)
# ----------------------------------------------------------------------

individual_bar_plot <- campy_long %>%
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  
  labs(
    # **TITLE CHANGE: Livestock Samples**
    title = "Mapped Read Count for Each Species per Individual Livestock Sample",
    x = "Livestock Sample ID",
    y = "Mapped Read Count",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.grid.major.x = element_blank()
  )

print(individual_bar_plot)
# ggsave("campy_individual_livestock_counts_barplot.png", plot = individual_bar_plot, width = 12, height = 6)


# ----------------------------------------------------------------------
# 5. FINAL DENSITY PLOT: Abundance Distribution (Customized)
# ----------------------------------------------------------------------

# --- A. Define Custom Colors (Using required colours + complementary ones) ---
custom_colors <- c(
  "C_vicugnae"      = "#cc0000",  # Your Required Red
  "C_017"           = "#ea9999",  # Your Required Light Red/Pink
  "C_jejuni"        = "#F5E5DC",  # Your Light/Vibrant Purple
  "C_coli"          = "#912C04",  # Your Dark Brown/Red
  "C_porcelli"      = "#4a86e8",  # Blue (New)
  "C_lanienae"      = "#6aa84f",  # Dark Green (New)
  "C_vicugnae_go30" = "#ff9900",  # Orange (New)
  "C_devanensis"    = "#8e7cc3"   # Lavender (New)
)

# --- B. Define Legend Labels with Mixed Italics ---
legend_labels <- c(
  "C_porcelli"      = expression(italic("C. porcelli")),
  "C_017"           = "C. sp017646085",
  "C_coli"          = expression(italic("C. coli")),
  "C_jejuni"        = expression(italic("C. jejuni")),
  "C_lanienae"      = expression(italic("C. lanienae")),
  "C_vicugnae"      = expression(italic("C. vicugnae")),
  "C_devanensis"    = expression(italic("C. devanensis")),
  "C_vicugnae_go30" = expression(italic("C. vicugnae")~plain("go30"))
)

# --- C. Create the Standard Density Plot ---
final_density_plot <- campy_long %>%
  filter(Count > 0) %>%
  
  ggplot(aes(x = Count, y = after_stat(scaled), fill = Species, color = Species)) +
  
  geom_density(alpha = 0.6, linewidth = 0.8) +
  
  # --- COLORS & LEGEND ORDER (Defined by the order of the custom_colors vector) ---
  scale_fill_manual(
    values = custom_colors,
    labels = legend_labels
    # Breaks is not strictly needed if labels/values are named correctly
  ) +
  
  scale_color_manual(
    values = custom_colors,
    labels = legend_labels
  ) +
  
  # --- AXIS FORMATTING & LABELS ---
  scale_x_continuous(labels = scales::comma) + 
  
  labs(
    title = "Abundance Distribution of Campylobacter Species (Livestock Samples)",
    x = "Mapped read count of Campylobacter species in livestock samples", 
    y = "Relative density (scaled)",
    fill = "Species",
    color = "Species"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    legend.text.align = 0
  )

print(final_density_plot)
# ggsave("campy_final_livestock_density_plot.png", plot = final_density_plot, width = 10, height = 6)

