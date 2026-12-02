# Mapping scripts - C. jejuni investigation:

# 1. Load Packages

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

# 4. Summarize Data, Calculate Total Count, and **Define Custom Labels**

# A. Define Custom Colors (Using your requested colours)
# NOTE: The keys must match the exact values in your 'Species' column before labeling.
custom_colors <- c(
  "C_infans" = "#45818e",   # Your Teal
  "C_sp900"  = "#d9ead3",   # Your Light Green
  "C_jejuni" = "#F5E5DC",   # Your choice
  "C_coli"   = "#912C04"    # Your choice
)

# B. Define Custom Labels with Italics for plotting
custom_labels <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = expression(italic("C.")~"sp900539255"), # Use ~ for space between italic and non-italic
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli"))
)

# C. Summarize data and apply factor reordering (Species is still the original name)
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
  
  # Customization: --- CHANGE IS HERE ---
  labs(
    # Use expression() and the tilde (~) to combine italic and regular text
    x = expression(italic("Campylobacter")~"species - Human individual samples"),
    y = "Total mapped read count",
    fill = "Species"
  ) +
  
  # --- CUSTOMIZATION CHANGES START HERE ---
  
  # Apply the custom colors defined earlier
  scale_fill_manual(values = custom_colors, name = "Species") +
  
  # Apply the custom labels defined earlier to the X-axis. 
  # This uses the 'expression()' objects for proper italic rendering.
  scale_x_discrete(labels = custom_labels) +
  
  # Use comma formatting for the Y-axis
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # Clean theme
  theme_minimal(base_size = 14) +
  
  # Rotate X-axis labels to avoid overlap if names were long, 
  # and use a larger margin to accommodate the expression labels.
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5), # Labels are not long, so no rotation needed
    legend.position = "none" # Hide legend since fill color is redundant with x-axis
  )

# --- CUSTOMIZATION CHANGES END HERE ---

# 6. Display the plot
print(bar_plot)

# 7. Optional: Save the plot to your disk
# ggsave("campy_species_total_counts_barplot_custom.png", plot = bar_plot, width = 7, height = 5)

####################### IMPRVOING THE PLOT 27/01/2026 ##########################

# Mapping scripts - C. jejuni investigation:

# 1. Load Packages
library(tidyverse)
library(scales) 

setwd("/Users/valter/Downloads/R/Campy_mapping")

# --- FILE LOADING AND TIDYING ---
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

# --- DEFINE COLORS AND LABELS ---
custom_colors <- c(
  "C_infans" = "#45818e",
  "C_sp900"  = "#d9ead3",
  "C_jejuni" = "#F5E5DC",
  "C_coli"   = "#912C04"
)

custom_labels <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = expression(italic("C.")~"sp900539255"),
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli"))
)

species_summary <- campy_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# --- PLOT CREATION ---

bar_plot <- species_summary %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  # ADJUST BAR WIDTH: 0.6 makes the bars thinner/smaller
  geom_col(width = 0.6) + 
  
  # INCREASE FONT: Label on top of bars
  geom_text(
    aes(label = comma(Total_Count)), 
    vjust = -0.8, 
    size = 6  # Increased size
  ) +
  
  labs(
    x = expression(italic("Campylobacter")~"species - Human individual samples"),
    y = "Total mapped read count"
  ) +
  
  scale_fill_manual(values = custom_colors) +
  scale_x_discrete(labels = custom_labels) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.15))) +
  
  # --- THEME ADJUSTMENTS ---
  # base_size = 18 increases all text (axes, titles, etc.)
  theme_minimal(base_size = 18) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 16, color = "black"),
    axis.text.y = element_text(size = 16, color = "black"),
    axis.title.x = element_text(size = 20, margin = margin(t = 20)),
    axis.title.y = element_text(size = 20, margin = margin(r = 15)),
    legend.position = "none",
    panel.grid.major.x = element_blank() # Cleans up look for bar charts
  )

# 6. Display the plot
print(bar_plot)

# 7. Save the plot
# Using a larger width/height ratio also helps the bars look more elegant
ggsave("campy_species_total_counts_updated.png", plot = bar_plot, width = 10, height = 7, dpi = 300)


########################### INDIVIDUAL BAR PLOT ################################
################################################################################
################################################################################

# --- 1. Define Custom Colors and Labels (reused from previous script) ---

# A. Define Custom Colors
custom_colors <- c(
  "C_infans" = "#45818e",   
  "C_sp900"  = "#d9ead3",   
  "C_jejuni" = "#F5E5DC",   
  "C_coli"   = "#912C04"    
)

# B. Define Custom Labels with Italics for plotting (for the legend)
custom_labels <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = expression(italic("C.")~"sp900539255"),
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli"))
)

# C. Define the desired order for the species (using the original data names)
desired_order <- c(
  "C_sp900",
  "C_infans",
  "C_jejuni",
  "C_coli"
)

# --- 1.5. DATA MANIPULATION (NEW STEP) ---
# Ensure the Species factor in campy_long follows the desired order.

# Assuming 'campy_long' is the tidy data frame created earlier (Step 3 from first script)
campy_long <- campy_long %>%
  mutate(
    Species = factor(Species, levels = desired_order)
  )

# --- 2. Create the Grouped Bar Plot (Individual Sample Breakdown) ---

individual_bar_plot <- campy_long %>%
  
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # Use geom_col for the bar plot
  geom_col(position = position_dodge(width = 0.8), 
           width = 0.7) +
  
  # Customization
  labs(
    x = "Human samples", 
    y = "Mapped read count per sample",
    fill = "Species"
  ) +
  
  # Apply custom colors and italicized names to the legend (fill scale)
  # NOTE: When using scale_fill_manual, the order of the items in 'values' 
  # and 'labels' should implicitly follow the factor level order defined above.
  scale_fill_manual(
    values = custom_colors[desired_order], # Ensure colors are also ordered!
    labels = custom_labels[desired_order], # Ensure labels are also ordered!
    name = expression(italic("Campylobacter")~"species") 
  ) +
  
  # Use comma formatting for the Y-axis and set expansion for better look
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # Clean theme
  theme_minimal(base_size = 12) +
  
  # Improve readability for many samples:
  theme(
    axis.text.x = element_blank(), 
    axis.ticks.x = element_blank(),
    
    panel.grid.major.x = element_blank(),
    legend.title = element_text(face = "bold") 
  )

# 3. Display the plot
print(individual_bar_plot)


############ IMPROVING THE PLOT - 27/01/2026 ###################################

# --- 1. Define Custom Colors and Labels (reused) ---

custom_colors <- c(
  "C_infans" = "#45818e",   
  "C_sp900"  = "#d9ead3",   
  "C_jejuni" = "#F5E5DC",   
  "C_coli"   = "#912C04"    
)

custom_labels <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = expression(italic("C.")~"sp900539255"),
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli"))
)

desired_order <- c("C_sp900", "C_infans", "C_jejuni", "C_coli")

# --- 1.5. DATA MANIPULATION ---
campy_long <- campy_long %>%
  mutate(
    Species = factor(Species, levels = desired_order)
  )

# --- 2. Create the Grouped Bar Plot ---

individual_bar_plot <- campy_long %>%
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # INCREASED BAR SIZE: 
  # width = 0.9 makes individual bars wider.
  # position_dodge(width = 0.9) keeps them aligned with the new width.
  geom_col(position = position_dodge(width = 0.9), 
           width = 0.9) +
  
  labs(
    x = "Human samples", 
    y = "Mapped read count per sample",
    fill = "Species"
  ) +
  
  scale_fill_manual(
    values = custom_colors[desired_order],
    labels = custom_labels[desired_order],
    name = expression(italic("Campylobacter")~"species") 
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  # --- INCREASED FONT SIZES ---
  theme_minimal(base_size = 18) + # Global increase from 12 to 18
  theme(
    axis.text.x = element_blank(), 
    axis.ticks.x = element_blank(),
    axis.title.x = element_text(size = 22, margin = margin(t = 15)),
    axis.title.y = element_text(size = 22, margin = margin(r = 15)),
    axis.text.y = element_text(size = 16),
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 16),
    legend.key.size = unit(1.2, "cm"), # Larger legend boxes for better visibility
    panel.grid.major.x = element_blank()
  )

# 3. Display the plot
print(individual_bar_plot)

# Optional: Save with dimensions that favor a wider view
# ggsave("individual_samples_large_font.png", width = 14, height = 8, dpi = 300)











