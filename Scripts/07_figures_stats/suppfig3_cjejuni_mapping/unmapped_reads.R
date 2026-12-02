#### 🧬 Campylobacter Read Count Analysis and Visualization 📊

# 1. Install and Load Packages (Same as your original script)
library(tidyverse)
library(scales) 
# Set the working directory to where your data file is located (Remember to set this!)

setwd("/Users/valter/Downloads/R/Campy_mapping") 

# ----------------------------------------------------------------------
# 2. FILE LOADING AND TIDYING (Original Data - UNCHANGED)
# ----------------------------------------------------------------------

# Read the tab-separated file for original data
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

# ----------------------------------------------------------------------
# 3. NEW FILE LOADING AND TIDYING (Unmapped Reads)
# ----------------------------------------------------------------------

# Read the tab-separated file for unmapped reads
data_path_unmapped <- "species_unmapped_to_jeju_individual.tsv"
campy_unmapped_counts <- readr::read_tsv(data_path_unmapped)

# Tidy the unmapped data to match the 'campy_long' structure
campy_unmapped_long <- campy_unmapped_counts %>%
  pivot_longer(
    cols = c("C_jejuni_Count", "C_coli_Count"), # Only pivot the new count columns
    names_to = "Target_Species_Count",
    values_to = "Count"
  ) %>%
  mutate(
    # 1. Extract Target Species (e.g., C_jejuni)
    Target_Species = gsub("_Count", "", Target_Species_Count),
    
    # 2. Extract Source Species (e.g., C_infans) from the end of Unmapped_reads
    # This assumes the format 'SampleID_SourceSpecies' where SourceSpecies is the part after the last underscore
    Source_Species = sub(".*_([A-Za-z0-9]+_[A-Za-z0-9]+)$", "\\1", Unmapped_reads),
    
    # 3. Create a unique Species identifier for plotting
    Species = paste0(Target_Species, "_from_", Source_Species, "_unmapped")
  ) %>%
  select(Species, Count) # Keep only the necessary columns for combining

# ----------------------------------------------------------------------
# 4. DATA COMBINATION
# ----------------------------------------------------------------------

# Combine the original and new data
campy_combined_long <- bind_rows(campy_long, campy_unmapped_long)


# ----------------------------------------------------------------------
# 5. FINAL DENSITY PLOT: Abundance Distribution (Raw Density)
# ----------------------------------------------------------------------

# --- A. Define Custom Colors (Combined Original + Grey/Black Shades) ---
custom_colors_combined <- c(
  "C_infans" = "#45818e",       # Original Teal
  "C_sp900"  = "#d9ead3",       # Original Light Green
  "C_jejuni" = "#F5E5DC",       # Original Vibrant Purple
  "C_coli"   = "#912C04",       # Original Darker Gold/Yellow
  
  # New Shades of Grey/Black
  "C_jejuni_from_C_infans_unmapped" = "#000000", # Dark Grey (C. jejuni from C. infans unmapped)
  "C_jejuni_from_C_sp900_unmapped"  = "#333333", # Medium Grey (C. jejuni from C. sp900 unmapped)
  "C_coli_from_C_infans_unmapped"   = "#CFCFCF", # Black (C. coli from C. infans unmapped)
  "C_coli_from_C_sp900_unmapped"    = "#bfbfbf"  # Light Grey (C. coli from C. sp900 unmapped)
)

# --- B. Define Legend Labels with Mixed Italics ---
legend_labels_combined <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = "C. sp900539255",
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli")),
  
  # New Labels indicating the unmapped source
  "C_jejuni_from_C_infans_unmapped" = expression(italic("C. jejuni")~"(unmapped from"~italic("C. infans")~")"),
  "C_jejuni_from_C_sp900_unmapped"  = expression(italic("C. jejuni")~"(unmapped from C. sp900539255)"),
  "C_coli_from_C_infans_unmapped"   = expression(italic("C. coli")~"(unmapped from"~italic("C. infans")~")"),
  "C_coli_from_C_sp900_unmapped"    = expression(italic("C. coli")~"(unmapped from C. sp900539255)")
)

# --- C. Define Legend Breaks (Order the species logically) ---
legend_breaks_combined <- c(
  "C_infans",
  "C_sp900",
  "C_jejuni",
  "C_jejuni_from_C_infans_unmapped",
  "C_jejuni_from_C_sp900_unmapped",
  "C_coli",
  "C_coli_from_C_infans_unmapped",
  "C_coli_from_C_sp900_unmapped"
)

# --- D. Create the Standard Density Plot (Raw Density) ---
final_density_plot_raw_combined <- campy_combined_long %>%
  filter(Count > 0) %>%
  
  ggplot(aes(x = Count, fill = Species, color = Species)) +
  
  geom_density(alpha = 0.6, linewidth = 0.8) +
  
  # --- COLORS & LEGEND ORDER (USING COMBINED OBJECTS) ---
  scale_fill_manual(
    values = custom_colors_combined,
    labels = legend_labels_combined,
    breaks = legend_breaks_combined
  ) +
  
  scale_color_manual(
    values = custom_colors_combined,
    labels = legend_labels_combined,
    breaks = legend_breaks_combined
  ) +
  
  # --- AXIS FORMATTING & LABELS (UNCHANGED) ---
  scale_x_continuous(labels = scales::comma) + 
  
  labs(
    x = "Mapped read count of Campylobacter species in human samples",
    y = "Probability density", 
    fill = "Species",
    color = "Species"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    legend.text.align = 0
  )

print(final_density_plot_raw_combined)
# ggsave("campy_final_density_plot_raw_combined.png", plot = final_density_plot_raw_combined, width = 12, height = 8)

################################################################################

############# IMPROVING THE PLOT - 27/01/2026 ##################################

#### 🧬 Campylobacter Read Count Analysis: Final Layout & Nomenclature Fix 📊

# 1. Load Packages
library(tidyverse)
library(scales) 

# Set working directory
setwd("/Users/valter/Downloads/R/Campy_mapping") 

# ----------------------------------------------------------------------
# 2. DATA LOADING AND PREPARATION
# ----------------------------------------------------------------------

# Load primary mapped counts
data_path <- "campy_species_read_counts_human_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

campy_long <- campy_counts %>%
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  mutate(Species = gsub("_Count", "", Species))

# Load unmapped reads data
data_path_unmapped <- "species_unmapped_to_jeju_individual.tsv"
campy_unmapped_counts <- readr::read_tsv(data_path_unmapped)

campy_unmapped_long <- campy_unmapped_counts %>%
  pivot_longer(
    cols = c("C_jejuni_Count", "C_coli_Count"), 
    names_to = "Target_Species_Count",
    values_to = "Count"
  ) %>%
  mutate(
    Target_Species = gsub("_Count", "", Target_Species_Count),
    Source_Species = sub(".*_([A-Za-z0-9]+_[A-Za-z0-9]+)$", "\\1", Unmapped_reads),
    Species = paste0(Target_Species, "_from_", Source_Species, "_unmapped")
  ) %>%
  select(Species, Count)

# Combine datasets
campy_combined_long <- bind_rows(campy_long, campy_unmapped_long)

# ----------------------------------------------------------------------
# 3. DEFINE AESTHETICS (Italicized C. and Original Colors)
# ----------------------------------------------------------------------

custom_colors_combined <- c(
  "C_infans" = "#45818e",       
  "C_sp900"  = "#d9ead3",       
  "C_jejuni" = "#F5E5DC",       
  "C_coli"   = "#912C04",       
  "C_jejuni_from_C_infans_unmapped" = "#000000", 
  "C_jejuni_from_C_sp900_unmapped"  = "#333333", 
  "C_coli_from_C_infans_unmapped"   = "#CFCFCF", 
  "C_coli_from_C_sp900_unmapped"    = "#bfbfbf"  
)

# LEGEND LABELS: Now with italicized "C." for sp900
legend_labels_combined <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = expression(italic("C.")~"sp900539255"),
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli")),
  
  "C_jejuni_from_C_infans_unmapped" = expression(italic("C. jejuni")~"(from"~italic("C. infans")~"unmapped)"),
  "C_jejuni_from_C_sp900_unmapped"  = expression(italic("C. jejuni")~"(from"~italic("C.")~"sp900539255 unmapped)"),
  "C_coli_from_C_infans_unmapped"   = expression(italic("C. coli")~"(from"~italic("C. infans")~"unmapped)"),
  "C_coli_from_C_sp900_unmapped"    = expression(italic("C. coli")~"(from"~italic("C.")~"sp900539255 unmapped)")
)

legend_breaks_combined <- c(
  "C_infans", "C_sp900", "C_jejuni", "C_jejuni_from_C_infans_unmapped",
  "C_jejuni_from_C_sp900_unmapped", "C_coli", "C_coli_from_C_infans_unmapped",
  "C_coli_from_C_sp900_unmapped"
)

# ----------------------------------------------------------------------
# 4. CREATE FINAL PLOT
# ----------------------------------------------------------------------

final_density_plot <- campy_combined_long %>%
  filter(Count > 0) %>%
  ggplot(aes(x = Count, fill = Species, color = Species)) +
  
  geom_density(alpha = 0.6, linewidth = 1.0) +
  
  scale_fill_manual(values = custom_colors_combined, labels = legend_labels_combined, breaks = legend_breaks_combined) +
  scale_color_manual(values = custom_colors_combined, labels = legend_labels_combined, breaks = legend_breaks_combined) +
  scale_x_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.05))) + 
  
  labs(
    x = expression("Mapped read count of"~italic("Campylobacter")~"species in human samples"),
    y = "Probability density",
    fill = "Species",
    color = "Species"
  ) +
  
  theme_minimal(base_size = 20) + 
  theme(
    legend.text.align = 0,
    axis.title.x = element_text(size = 22, margin = margin(t = 20)),
    axis.title.y = element_text(size = 22, margin = margin(r = 25)), # Increased internal margin
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 14),
    panel.grid.minor = element_blank(),
    
    # --- INCREASED MARGINS ---
    # margin(top, right, bottom, left)
    # Increased left margin (l = 60) to prevent y-axis title cutting
    plot.margin = margin(t = 20, r = 20, b = 40, l = 70) 
  )

# ----------------------------------------------------------------------
# 5. DISPLAY AND SAVE
# ----------------------------------------------------------------------

print(final_density_plot)

# Save with a 14x6 ratio
ggsave("campy_final_density_publication_ready.png", 
       plot = final_density_plot, 
       width = 14, 
       height = 6, 
       dpi = 400)

ggsave("campy_final_density_publication_ready.pdf", 
       plot = final_density_plot, 
       width = 14, 
       height = 6)

################################################################################


# --- DATA LOADING AND COMBINATION (Execute this section first!) ---

# 1. Read the tab-separated file for original data
data_path <- "campy_species_read_counts_human_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# Tidy the original data
campy_long <- campy_counts %>%
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  mutate(
    Species = gsub("_Count", "", Species)
  )

# 2. Read the tab-separated file for unmapped reads
data_path_unmapped <- "species_unmapped_to_jeju_individual.tsv"
campy_unmapped_counts <- readr::read_tsv(data_path_unmapped)

# Tidy the unmapped data, extracting the source from the 'Unmapped_reads' column
campy_unmapped_long <- campy_unmapped_counts %>%
  pivot_longer(
    cols = c("C_jejuni_Count", "C_coli_Count"),
    names_to = "Target_Species_Count",
    values_to = "Count"
  ) %>%
  mutate(
    Target_Species = gsub("_Count", "", Target_Species_Count),
    # The first part of Unmapped_reads is the Sample ID (e.g., ug201)
    Sample = sub("_(C_infans|C_sp900)$", "", Unmapped_reads), 
    Source_Species = sub(".*_([A-Za-z0-9]+_[A-Za-z0-9]+)$", "\\1", Unmapped_reads),
    Species = paste0(Target_Species, "_from_", Source_Species, "_unmapped")
  ) %>%
  select(Species, Count, Sample) # Need 'Sample' for the individual plot!

# 3. Combine the original and new data
# NOTE: The original campy_long needs a 'Sample' column for a complete comparison.
# Let's assume the sample IDs were originally in the first column of campy_counts 
# before pivoting, and we extract them now to ensure consistency.

campy_long_with_sample <- campy_counts %>%
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  mutate(
    # The first column name of the original file is usually the sample ID. 
    # Assuming it's named 'Sample' in the wide format. If not, replace 'Sample'
    # with the actual name of your sample ID column in campy_counts.
    Species = gsub("_Count", "", Species),
    Sample = campy_counts[[1]][match(row_number(), seq_along(campy_counts[[1]]))][1] 
    # ***CAUTION***: This line is a guess based on typical R data structure. 
    # Replace the `mutate(Sample = ...)` line with the correct way to get the sample ID.
    # A simpler approach is to assume the sample ID is the column NOT ending in "_Count".
    # Let's adjust campy_long creation to handle the sample column more generally:
    # We need the name of the Sample ID column, which is the column NOT ending in "_Count".
  )

# A more robust re-creation of campy_long that preserves the Sample ID column:
sample_col_name <- setdiff(names(campy_counts), grep("_Count$", names(campy_counts), value = TRUE))

campy_long_robust <- campy_counts %>%
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  mutate(Species = gsub("_Count", "", Species)) %>%
  rename(Sample = all_of(sample_col_name[1])) # Rename the sample ID column to 'Sample'

# Now combine the robustly prepared data frames
campy_combined_long <- bind_rows(campy_long_robust, campy_unmapped_long)

# Define combined color and label sets (from previous answer)
custom_colors_combined <- c(
  "C_infans" = "#45818e",       
  "C_sp900"  = "#d9ead3",       
  "C_jejuni" = "#F5E5DC",       
  "C_coli"   = "#912C04",       
  "C_jejuni_from_C_infans_unmapped" = "#000000", # Dark Grey (C. jejuni from C. infans unmapped)
  "C_jejuni_from_C_sp900_unmapped"  = "#333333", # Medium Grey (C. jejuni from C. sp900 unmapped)
  "C_coli_from_C_infans_unmapped"   = "#CFCFCF", # Black (C. coli from C. infans unmapped)
  "C_coli_from_C_sp900_unmapped"    = "#bfbfbf"  # Light Grey (C. coli from C. sp900 unmapped)
)
legend_labels_combined <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = "C. sp900539255",
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli")),
  "C_jejuni_from_C_infans_unmapped" = expression(italic("C. jejuni")~"(unmapped from"~italic("C. infans")~")"),
  "C_jejuni_from_C_sp900_unmapped"  = expression(italic("C. jejuni")~"(unmapped from C. sp900539255)"),
  "C_coli_from_C_infans_unmapped"   = expression(italic("C. coli")~"(unmapped from"~italic("C. infans")~")"),
  "C_coli_from_C_sp900_unmapped"    = expression(italic("C. coli")~"(unmapped from C. sp900539255)")
)
legend_breaks_combined <- c(
  "C_infans",
  "C_sp900",
  "C_jejuni",
  "C_jejuni_from_C_infans_unmapped",
  "C_jejuni_from_C_sp900_unmapped",
  "C_coli",
  "C_coli_from_C_infans_unmapped",
  "C_coli_from_C_sp900_unmapped"
)

# ----------------------------------------------------------------------
# 2. MODIFIED TOTAL BAR PLOT (Total Mapped/Unmapped Counts)
# ----------------------------------------------------------------------

# 4. Summarize Data: Calculate the Total Count for each Species (using combined data)
species_summary_combined <- campy_combined_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  # Reorder the Species factor level by Total_Count in descending order
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# 5. Create the Total Bar Plot
bar_plot_combined <- species_summary_combined %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  geom_col() + 
  
  # Add value labels on top of the bars
  geom_text(
    aes(label = comma(Total_Count)), # Format labels with commas
    vjust = -0.5, 
    size = 3.5,
    check_overlap = TRUE # Prevent overlapping labels for close values
  ) +
  
  # --- CUSTOMIZATION: Use Combined Scales ---
  scale_fill_manual(
    values = custom_colors_combined,
    labels = legend_labels_combined,
    breaks = legend_breaks_combined
  ) +
  
  labs(
    title = "Total Read Counts per Campylobacter Species (Mapped and Unmapped)",
    x = "Campylobacter Species",
    y = "Total Read Count (across all samples)",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.15))) + # Increased expansion for labels
  
  theme_minimal(base_size = 14) +
  
  theme(
    axis.text.x = element_blank(), # Hide X-axis text, as the legend is the primary identifier
    axis.title.x = element_blank(),
    legend.position = "right", 
    legend.text.align = 0
  )

# 6. Display the plot
print(bar_plot_combined)

##### IMPROVING PLOT - 27/01/2026 ##############################################

# ----------------------------------------------------------------------
# 2. MODIFIED TOTAL BAR PLOT (Total Mapped/Unmapped Counts)
# ----------------------------------------------------------------------

# 4. Summarize Data
species_summary_combined <- campy_combined_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  mutate(Species = fct_reorder(Species, Total_Count, .desc = TRUE))

# 5. Create the Total Bar Plot
bar_plot_combined <- species_summary_combined %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  geom_col() + 
  
  # --- VERTICAL LABELS ---
  geom_text(
    aes(label = scales::comma(Total_Count)), 
    angle = 90,          # Rotates the text 90 degrees
    vjust = 0.5,         # Centers the text vertically relative to the point
    hjust = -0.2,        # Pushes the text slightly above the top of the bar
    size = 5.5,          
    fontface = "bold",   
    check_overlap = TRUE 
  ) +
  
  scale_fill_manual(
    values = custom_colors_combined,
    labels = legend_labels_combined,
    breaks = levels(species_summary_combined$Species)
  ) +
  
  labs(
    title = NULL,
    x = "Mapped read count of Campylobacter species in human samples",
    y = "Total read count",
    fill = "Species"
  ) +
  
  # Increased mult to 0.3 to make room for the vertical text height
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.3))) + 
  
  theme_minimal(base_size = 18) +
  
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_text(size = 20, margin = margin(t = 20)), 
    axis.title.y = element_text(size = 20, margin = margin(r = 20)),
    axis.text.y  = element_text(size = 16),
    legend.title = element_text(size = 18, face = "bold"),
    legend.text  = element_text(size = 16),
    legend.position = "right", 
    legend.text.align = 0,
    panel.grid.major.x = element_blank()
  )

# 6. Display the plot
print(bar_plot_combined)

# 7. Save the plot to PDF
# Note: PDF is vector-based, so it stays sharp regardless of DPI.
# We set the width and height to ensure the large fonts fit the page.

ggsave(
  filename = "campy_read_counts_plot.pdf", 
  plot = bar_plot_combined,
  device = "pdf",
  width = 12,        # Width in inches
  height = 8,        # Height in inches
  units = "in"
)

# If you specifically need a high-res RASTER image (like a PNG) at 400 DPI:
# ggsave(
#   filename = "campy_read_counts_plot.png",
#   plot = bar_plot_combined,
#   dpi = 400,
#   width = 12,
#   height = 8
# )


################################# SPECIES IN ITALICS LEGEND ####################

# Update the labels to include italic C. for sp900
legend_labels_combined <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = expression(italic("C.")~"sp900539255"), # Updated this line
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli")),
  "C_jejuni_from_C_infans_unmapped" = expression(italic("C. jejuni")~"(unmapped from"~italic("C. infans")~")"),
  "C_jejuni_from_C_sp900_unmapped"  = expression(italic("C. jejuni")~"(unmapped from"~italic("C.")~"sp900539255)"), # And this one
  "C_coli_from_C_infans_unmapped"   = expression(italic("C. coli")~"(unmapped from"~italic("C. infans")~")"),
  "C_coli_from_C_sp900_unmapped"    = expression(italic("C. coli")~"(unmapped from"~italic("C.")~"sp900539255)") # And this one
)

# ----------------------------------------------------------------------
# 2. MODIFIED TOTAL BAR PLOT (Updated with Italicized C.)
# ----------------------------------------------------------------------

bar_plot_combined <- species_summary_combined %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  geom_col() + 
  geom_text(
    aes(label = scales::comma(Total_Count)), 
    angle = 90,          
    vjust = 0.5,         
    hjust = -0.2,        
    size = 5.5,          
    fontface = "bold",   
    check_overlap = TRUE 
  ) +
  scale_fill_manual(
    values = custom_colors_combined,
    labels = legend_labels_combined,
    breaks = levels(species_summary_combined$Species)
  ) +
  labs(
    title = NULL,
    x = "Mapped read count of Campylobacter species in human samples",
    y = "Total read count",
    fill = "Species"
  ) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.3))) + 
  theme_minimal(base_size = 18) +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_text(size = 20, margin = margin(t = 20)), 
    axis.title.y = element_text(size = 20, margin = margin(r = 20)),
    axis.text.y  = element_text(size = 16),
    legend.title = element_text(size = 18, face = "bold"),
    legend.text  = element_text(size = 16),
    legend.position = "right", 
    legend.text.align = 0,
    panel.grid.major.x = element_blank()
  )

# 6. Display and Save
print(bar_plot_combined)

ggsave(
  filename = "campy_read_counts_final.pdf", 
  plot = bar_plot_combined,
  device = "pdf",
  width = 12,        
  height = 8,        
  units = "in"
)

################################################################################
################################################################################


# ----------------------------------------------------------------------
# 3. MODIFIED INDIVIDUAL BAR PLOT (Grouped Mapped/Unmapped Counts)
# ----------------------------------------------------------------------

# --- 2. Create the Grouped Bar Plot (Individual Sample Breakdown) ---
# Now using 'campy_combined_long'

individual_bar_plot_combined <- campy_combined_long %>%
  # Filter out zeros for cleaner visualization, especially if many samples have zero unmapped reads
  filter(Count > 0) %>% 
  
  # Reorder the Sample factor for consistency (optional, but good practice)
  mutate(Sample = fct_inorder(Sample)) %>% 
  
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # Use position_dodge to show side-by-side bars for each sample
  geom_col(position = position_dodge(width = 0.8), 
           width = 0.7) +
  
  # --- CUSTOMIZATION: Use Combined Scales ---
  scale_fill_manual(
    values = custom_colors_combined,
    labels = legend_labels_combined,
    breaks = legend_breaks_combined
  ) +
  
  labs(
    title = "Read Count Breakdown per Individual Sample (Mapped and Unmapped)",
    x = "Sample ID",
    y = "Read Count",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  theme_minimal(base_size = 12) +
  
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), 
    panel.grid.major.x = element_blank(),
    legend.position = "right",
    legend.text.align = 0
  )

# 3. Display the plot
print(individual_bar_plot_combined)


################################################################################
################################################################################
########################### ALL INCLUDED #######################################
################################################################################
################################################################################

#### 🧬 Campylobacter Read Count Analysis and Visualization 📊

# 1. Install and Load Packages (Same as your original script)
library(tidyverse)
library(scales)

# Set the working directory to where your data file is located (Remember to set this!)
setwd("/Users/valter/Downloads/R/Campy_mapping")

# ----------------------------------------------------------------------
# 2. FILE LOADING AND TIDYING (Original Data - UNCHANGED)
# ----------------------------------------------------------------------

# Read the tab-separated file for original data
data_path <- "campy_species_read_counts_human_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

# A robust re-creation of campy_long that preserves the Sample ID column:
sample_col_name <- setdiff(names(campy_counts), grep("_Count$", names(campy_counts), value = TRUE))

campy_long_robust <- campy_counts %>%
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  mutate(Species = gsub("_Count", "", Species)) %>%
  rename(Sample = all_of(sample_col_name[1])) # Rename the sample ID column to 'Sample'

# ----------------------------------------------------------------------
# 3. NEW FILE LOADING AND TIDYING (Unmapped Reads from C. infans/sp900)
# ----------------------------------------------------------------------

# Read the tab-separated file for unmapped reads
data_path_unmapped <- "species_unmapped_to_jeju_individual.tsv"
campy_unmapped_counts <- readr::read_tsv(data_path_unmapped)

# Tidy the unmapped data to match the 'campy_long' structure
campy_unmapped_long <- campy_unmapped_counts %>%
  pivot_longer(
    cols = c("C_jejuni_Count", "C_coli_Count"), # Only pivot the new count columns
    names_to = "Target_Species_Count",
    values_to = "Count"
  ) %>%
  mutate(
    Target_Species = gsub("_Count", "", Target_Species_Count),
    # Extract Sample and Source Species
    Sample = sub("_(C_infans|C_sp900)$", "", Unmapped_reads),
    Source_Species = sub(".*_([A-Za-z0-9]+_[A-Za-z0-9]+)$", "\\1", Unmapped_reads),
    # Create a unique Species identifier for plotting
    Species = paste0(Target_Species, "_from_", Source_Species, "_unmapped")
  ) %>%
  select(Species, Count, Sample)

# ----------------------------------------------------------------------
# 4. THIRD FILE LOADING AND TIDYING (C. jejuni from the second unmapped step)
# ----------------------------------------------------------------------

data_path_third <- "C_jejuni_counts_from_unmap.tsv"
campy_third_counts <- readr::read_tsv(data_path_third)

# Tidy the third data file
campy_third_long <- campy_third_counts %>%
  rename(
    Sample = Sample, # Assuming 'Sample' is the correct sample ID column
    Count = Mapped_to_Jejuni_after_C_infans_and_C_sp900
  ) %>%
  # Create a unique Species identifier for plotting
  mutate(
    Species = "C_jejuni_from_second_unmap_step",
    # Target and Source/Sub-Source are not explicitly needed but Sample is crucial
    Target_Species = "C_jejuni"
  ) %>%
  select(Species, Count, Sample) # Keep only the necessary columns

# ----------------------------------------------------------------------
# 5. DATA COMBINATION
# ----------------------------------------------------------------------

# Combine all three data sets: Original, Unmapped Step 1, Unmapped Step 2
campy_combined_long <- bind_rows(campy_long_robust, campy_unmapped_long, campy_third_long)

# ----------------------------------------------------------------------
# 6. UPDATED COLOR, LABELS, AND BREAKS
# ----------------------------------------------------------------------

# --- A. Define Custom Colors (Combined Original + Grey/Black Shades + New Purple) ---
custom_colors_combined_final <- c(
  "C_infans" = "#45818e",                  # Original Teal
  "C_sp900"  = "#d9ead3",                  # Original Light Green
  "C_jejuni" = "#F5E5DC",                  # Original Placeholder Color (now very light, but retained)
  "C_coli"   = "#912C04",                  # Original Darker Gold/Yellow
  
  # Unmapped Shades of Grey/Black
  "C_jejuni_from_C_infans_unmapped" = "#000000", # Dark Grey (C. jejuni from C. infans unmapped)
  "C_jejuni_from_C_sp900_unmapped"  = "#333333", # Medium Grey (C. jejuni from C. sp900 unmapped)
  "C_coli_from_C_infans_unmapped"   = "#CFCFCF", # Black (C. coli from C. infans unmapped)
  "C_coli_from_C_sp900_unmapped"    = "#bfbfbf", # Light Grey (C. coli from C. sp900 unmapped)
  
  # New Purple Color for the third dataset
  "C_jejuni_from_second_unmap_step" = "#5b0f5b" # New Deep Purple
)

# --- B. Define Legend Labels with Mixed Italics ---
legend_labels_combined_final <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = "C. sp900539255",
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli")),
  
  # Unmapped Labels
  "C_jejuni_from_C_infans_unmapped" = expression(italic("C. jejuni")~"(unmapped from"~italic("C. infans")~")"),
  "C_jejuni_from_C_sp900_unmapped"  = expression(italic("C. jejuni")~"(unmapped from C. sp900539255)"),
  "C_coli_from_C_infans_unmapped"   = expression(italic("C. coli")~"(unmapped from"~italic("C. infans")~")"),
  "C_coli_from_C_sp900_unmapped"    = expression(italic("C. coli")~"(unmapped from C. sp900539255)"),
  
  # New Label for the third dataset
  "C_jejuni_from_second_unmap_step" = expression(italic("C. jejuni")~"(unmapped reads from both C. infans and sp900)")
)

# --- C. Define Legend Breaks (Order the species logically) ---
legend_breaks_combined_final <- c(
  "C_infans",
  "C_sp900",
  "C_jejuni",
  "C_jejuni_from_C_infans_unmapped",
  "C_jejuni_from_C_sp900_unmapped",
  "C_jejuni_from_second_unmap_step", # Insert the new species after the other C. jejuni entries
  "C_coli",
  "C_coli_from_C_infans_unmapped",
  "C_coli_from_C_sp900_unmapped"
)

# ----------------------------------------------------------------------
# 7. FINAL DENSITY PLOT: Abundance Distribution (Raw Density)
# ----------------------------------------------------------------------

final_density_plot_raw_combined_final <- campy_combined_long %>%
  filter(Count > 0) %>%
  
  ggplot(aes(x = Count, fill = Species, color = Species)) +
  
  geom_density(alpha = 0.6, linewidth = 0.8) +
  
  # --- COLORS & LEGEND ORDER (USING FINAL COMBINED OBJECTS) ---
  scale_fill_manual(
    values = custom_colors_combined_final,
    labels = legend_labels_combined_final,
    breaks = legend_breaks_combined_final
  ) +
  
  scale_color_manual(
    values = custom_colors_combined_final,
    labels = legend_labels_combined_final,
    breaks = legend_breaks_combined_final
  ) +
  
  # --- AXIS FORMATTING & LABELS (UNCHANGED) ---
  scale_x_continuous(labels = scales::comma) +
  
  labs(
    x = "Mapped read count of Campylobacter species in human samples",
    y = "Probability density",
    fill = "Species",
    color = "Species"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    legend.text.align = 0
  )

print(final_density_plot_raw_combined_final)

# ggsave("campy_final_density_plot_raw_combined_final.png", plot = final_density_plot_raw_combined_final, width = 14, height = 8)

# ----------------------------------------------------------------------
# 8. MODIFIED TOTAL BAR PLOT (Total Mapped/Unmapped Counts)
# ----------------------------------------------------------------------

# Summarize Data: Calculate the Total Count for each Species (using combined data)
species_summary_combined_final <- campy_combined_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  # Reorder the Species factor level by Total_Count in descending order
  mutate(Species = factor(Species, levels = legend_breaks_combined_final)) # Order by the defined breaks

# Create the Total Bar Plot
bar_plot_combined_final <- species_summary_combined_final %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  geom_col() +
  
  # Add value labels on top of the bars
  geom_text(
    aes(label = comma(Total_Count)), # Format labels with commas
    vjust = -0.5,
    size = 3.5,
    check_overlap = TRUE
  ) +
  
  # --- CUSTOMIZATION: Use Final Combined Scales ---
  scale_fill_manual(
    values = custom_colors_combined_final,
    labels = legend_labels_combined_final,
    breaks = legend_breaks_combined_final
  ) +
  
  labs(
    title = "Total Read Counts per Campylobacter Species (All Mapping Steps)",
    x = "Campylobacter Species",
    y = "Total Read Count (across all samples)",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.15))) +
  
  theme_minimal(base_size = 14) +
  
  theme(
    axis.text.x = element_blank(), # Hide X-axis text, as the legend is the primary identifier
    axis.title.x = element_blank(),
    legend.position = "right",
    legend.text.align = 0
  )

# Display the plot
print(bar_plot_combined_final)

####################### IMPROVING - 27/01/2026 #################################

#### 🧬 Campylobacter Read Count Analysis and Visualization 📊

# 1. Install and Load Packages
library(tidyverse)
library(scales)

# Set working directory
setwd("/Users/valter/Downloads/R/Campy_mapping")

# ----------------------------------------------------------------------
# 2. FILE LOADING AND TIDYING
# ----------------------------------------------------------------------

# Data set 1: Original
data_path <- "campy_species_read_counts_human_individual.tsv"
campy_counts <- readr::read_tsv(data_path)

sample_col_name <- setdiff(names(campy_counts), grep("_Count$", names(campy_counts), value = TRUE))

campy_long_robust <- campy_counts %>%
  pivot_longer(
    cols = ends_with("_Count"),
    names_to = "Species",
    values_to = "Count"
  ) %>%
  mutate(Species = gsub("_Count", "", Species)) %>%
  rename(Sample = all_of(sample_col_name[1]))

# Data set 2: Unmapped Step 1
data_path_unmapped <- "species_unmapped_to_jeju_individual.tsv"
campy_unmapped_counts <- readr::read_tsv(data_path_unmapped)

campy_unmapped_long <- campy_unmapped_counts %>%
  pivot_longer(
    cols = c("C_jejuni_Count", "C_coli_Count"),
    names_to = "Target_Species_Count",
    values_to = "Count"
  ) %>%
  mutate(
    Target_Species = gsub("_Count", "", Target_Species_Count),
    Sample = sub("_(C_infans|C_sp900)$", "", Unmapped_reads),
    Source_Species = sub(".*_([A-Za-z0-9]+_[A-Za-z0-9]+)$", "\\1", Unmapped_reads),
    Species = paste0(Target_Species, "_from_", Source_Species, "_unmapped")
  ) %>%
  select(Species, Count, Sample)

# Data set 3: Unmapped Step 2
data_path_third <- "C_jejuni_counts_from_unmap.tsv"
campy_third_counts <- readr::read_tsv(data_path_third)

campy_third_long <- campy_third_counts %>%
  rename(
    Sample = Sample,
    Count = Mapped_to_Jejuni_after_C_infans_and_C_sp900
  ) %>%
  mutate(
    Species = "C_jejuni_from_second_unmap_step",
    Target_Species = "C_jejuni"
  ) %>%
  select(Species, Count, Sample)

# Combine Data
campy_combined_long <- bind_rows(campy_long_robust, campy_unmapped_long, campy_third_long)

# ----------------------------------------------------------------------
# 3. COLORS, LABELS, AND BREAKS
# ----------------------------------------------------------------------

custom_colors_combined_final <- c(
  "C_infans" = "#45818e",
  "C_sp900"  = "#d9ead3",
  "C_jejuni" = "#F5E5DC",
  "C_coli"   = "#912C04",
  "C_jejuni_from_C_infans_unmapped" = "#000000",
  "C_jejuni_from_C_sp900_unmapped"  = "#333333",
  "C_coli_from_C_infans_unmapped"   = "#CFCFCF",
  "C_coli_from_C_sp900_unmapped"    = "#bfbfbf",
  "C_jejuni_from_second_unmap_step" = "#5b0f5b"
)

# UPDATED: Italicized 'C.' for sp900 strain
legend_labels_combined_final <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = expression(italic("C.")~"sp900539255"),
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli")),
  "C_jejuni_from_C_infans_unmapped" = expression(italic("C. jejuni")~"(unmapped from"~italic("C. infans")~")"),
  "C_jejuni_from_C_sp900_unmapped"  = expression(italic("C. jejuni")~"(unmapped from"~italic("C.")~"sp900539255)"),
  "C_coli_from_C_infans_unmapped"   = expression(italic("C. coli")~"(unmapped from"~italic("C. infans")~")"),
  "C_coli_from_C_sp900_unmapped"    = expression(italic("C. coli")~"(unmapped from"~italic("C.")~"sp900539255)"),
  "C_jejuni_from_second_unmap_step" = expression(italic("C. jejuni")~"(unmapped reads from both"~italic("C. infans")~"and sp900)")
)

legend_breaks_combined_final <- c(
  "C_infans", "C_sp900", "C_jejuni", 
  "C_jejuni_from_C_infans_unmapped", "C_jejuni_from_C_sp900_unmapped", 
  "C_jejuni_from_second_unmap_step", "C_coli", 
  "C_coli_from_C_infans_unmapped", "C_coli_from_C_sp900_unmapped"
)

# ----------------------------------------------------------------------
# 4. FINAL TOTAL BAR PLOT (Updated with all styling)
# ----------------------------------------------------------------------

species_summary_combined_final <- campy_combined_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  mutate(Species = factor(Species, levels = legend_breaks_combined_final))

bar_plot_combined_final <- species_summary_combined_final %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  geom_col() +
  
  # Vertical number labels (size increased, not bold)
  geom_text(
    aes(label = comma(Total_Count)), 
    angle = 90, 
    vjust = 0.5, 
    hjust = -0.2, 
    size = 5
  ) +
  
  scale_fill_manual(
    values = custom_colors_combined_final,
    labels = legend_labels_combined_final,
    breaks = legend_breaks_combined_final
  ) +
  
  # Deleted title, updated X-axis with italics, updated Y-axis
  labs(
    title = NULL,
    x = expression("Mapped read counts of"~italic("Campylobacter")~"species in human samples"),
    y = "Total read count",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.3))) +
  
  # Theme with increased font sizes
  theme_minimal(base_size = 18) +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_text(size = 20, margin = margin(t = 20)),
    axis.title.y = element_text(size = 20),
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 18),
    legend.text.align = 0,
    panel.grid.major.x = element_blank()
  )

# ----------------------------------------------------------------------
# 5. PRINT AND SAVE
# ----------------------------------------------------------------------

# Save as PDF
ggsave(
  "campy_total_read_counts_final.pdf", 
  plot = bar_plot_combined_final, 
  width = 16, 
  height = 10, 
  device = "pdf"
)

print(bar_plot_combined_final)






################################################################################

#### 🧬 Campylobacter Total Counts: Final Adjusted Publication Layout 📊

# ----------------------------------------------------------------------
# 1. UPDATE LEGEND LABELS (Italicized C. for sp900)
# ----------------------------------------------------------------------
# Ensure this list is defined before running the plot code
legend_labels_combined_final <- c(
  "C_infans" = expression(italic("C. infans")),
  "C_sp900"  = expression(italic("C.")~"sp900539255"),
  "C_jejuni" = expression(italic("C. jejuni")),
  "C_coli"   = expression(italic("C. coli")),
  
  "C_jejuni_from_C_infans_unmapped" = expression(italic("C. jejuni")~"(from"~italic("C. infans")~"unmapped)"),
  "C_jejuni_from_C_sp900_unmapped"  = expression(italic("C. jejuni")~"(from"~italic("C.")~"sp900539255 unmapped)"),
  "C_coli_from_C_infans_unmapped"   = expression(italic("C. coli")~"(from"~italic("C. infans")~"unmapped)"),
  "C_coli_from_C_sp900_unmapped"    = expression(italic("C. coli")~"(from"~italic("C.")~"sp900539255 unmapped)")
)

# ----------------------------------------------------------------------
# 2. SUMMARIZE DATA
# ----------------------------------------------------------------------
species_summary_combined_final <- campy_combined_long %>%
  group_by(Species) %>%
  summarise(Total_Count = sum(Count), .groups = 'drop') %>%
  mutate(Species = factor(Species, levels = legend_breaks_combined_final))

# ----------------------------------------------------------------------
# 3. CREATE THE TOTAL BAR PLOT
# ----------------------------------------------------------------------
bar_plot_combined_final <- species_summary_combined_final %>%
  ggplot(aes(x = Species, y = Total_Count, fill = Species)) +
  
  geom_col(width = 0.8) + 
  
  # --- VERTICAL NUMBER LABELS (Normal font weight) ---
  geom_text(
    aes(label = comma(Total_Count)), 
    angle = 90,        
    hjust = -0.2,      
    vjust = 0.5,       
    size = 7,          
    fontface = "plain" # Changed from "bold" to "plain" for normal font
  ) +
  
  # --- CUSTOMIZATION: Final Scales ---
  scale_fill_manual(
    values = custom_colors_combined_final,
    labels = legend_labels_combined_final,
    breaks = legend_breaks_combined_final
  ) +
  
  labs(
    x = expression("Mapped read count of"~italic("Campylobacter")~"species in human samples"),
    y = "Total read count",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.45))) +
  
  theme_minimal(base_size = 24) + 
  theme(
    axis.text.x = element_blank(), 
    axis.ticks.x = element_blank(),
    
    axis.title.x = element_text(size = 28, margin = margin(t = 30), face = "bold"),
    axis.title.y = element_text(size = 28, margin = margin(r = 30), face = "bold"),
    
    legend.title = element_text(size = 24, face = "bold"),
    legend.text = element_text(size = 20),
    legend.position = "right",
    legend.text.align = 0,
    
    panel.grid.major.x = element_blank(),
    plot.margin = margin(t = 40, r = 40, b = 100, l = 200) 
  )

# ----------------------------------------------------------------------
# 4. SAVE
# ----------------------------------------------------------------------
print(bar_plot_combined_final)

ggsave("campy_total_counts_final_refined.png", 
       plot = bar_plot_combined_final, 
       width = 22, height = 8, dpi = 400)

ggsave("campy_total_counts_final_refined.pdf", 
       plot = bar_plot_combined_final, 
       width = 22, height = 8)


################################################################################
################################################################################


# ----------------------------------------------------------------------
# 9. MODIFIED INDIVIDUAL BAR PLOT (Grouped Mapped/Unmapped Counts)
# ----------------------------------------------------------------------

# Create the Grouped Bar Plot (Individual Sample Breakdown)
individual_bar_plot_combined_final <- campy_combined_long %>%
  # Filter out zeros for cleaner visualization
  filter(Count > 0) %>%
  
  # Ensure the species order is controlled
  mutate(Species = factor(Species, levels = legend_breaks_combined_final)) %>%
  
  # Reorder the Sample factor for consistency (optional)
  mutate(Sample = fct_inorder(Sample)) %>%
  
  ggplot(aes(x = Sample, y = Count, fill = Species)) +
  
  # Use position_dodge to show side-by-side bars for each sample
  geom_col(position = position_dodge(width = 0.8),
           width = 0.7) +
  
  # --- CUSTOMIZATION: Use Final Combined Scales ---
  scale_fill_manual(
    values = custom_colors_combined_final,
    labels = legend_labels_combined_final,
    breaks = legend_breaks_combined_final
  ) +
  
  labs(
    title = "Read Count Breakdown per Individual Sample (All Mapping Steps)",
    x = "Sample ID",
    y = "Read Count",
    fill = "Species"
  ) +
  
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
  
  theme_minimal(base_size = 12) +
  
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.grid.major.x = element_blank(),
    legend.position = "right",
    legend.text.align = 0
  )

# Display the plot
print(individual_bar_plot_combined_final)

