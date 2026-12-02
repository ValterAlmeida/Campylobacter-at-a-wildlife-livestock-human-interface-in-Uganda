## Dram heatmap:

############# Latest version ##########

#IMPORTANT: I have changed the name: Sulphur metabolism\nthiosulphate => sulphite in the original excel file.

# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(tibble)
library(grid)
library(stringr)    # For string manipulation like trimws and str_wrap
library(readr)      # Though read_xlsx is used here, readr functions are often helpful
library(RColorBrewer) # Added by user, useful for color palettes
library(ggplot2)    # For creating separate legends

# Set working directory
# IMPORTANT: Make sure this path is correct on your system where your files are located
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')

# ==============================================================================
# 1. Data Loading and Initial Cleaning
# ==============================================================================

# Load the main data file: 'metadata_metabolism_2.xlsx'
# This file is assumed to contain ALL necessary columns:
# Genome, Host, Country, Taxonomy, Completeness, metabolic function columns,
# AND potentially 'Type'.
df_main_data <- read_xlsx("metadata_metabolism_2.xlsx")

# --- CRITICAL: Clean column names immediately after loading ---
# This ensures consistency for all subsequent operations, especially column selection
colnames(df_main_data) <- make.names(colnames(df_main_data))

# ==============================================================================
# 2. Data Preparation for Heatmap
# ==============================================================================

# Add 'Species' from taxonomy
df_main_data <- df_main_data %>%
  mutate(
    Species = case_when(
      grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
      grepl("900539255", Taxonomy) ~ "C. sp900539255",
      TRUE ~ "Other" # Catches anything not matching 'infans' or '900539255'
    )
  ) %>%
  # Create completeness bins
  mutate(
    Completeness = cut(Completeness,
                       breaks = c(50, 60, 70, 80, 90, 100),
                       labels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"),
                       include.lowest = TRUE)
  )

# --- Handle the 'Type' column and rename it to 'Genome.source' ---
# Check if 'Type' column exists in the dataframe
if (!"Type" %in% colnames(df_main_data)) {
  message("WARNING: Original 'Type' column not found in 'metadata_metabolism_2.xlsx'.")
  message("Proceeding by adding a placeholder 'Undefined' Genome.source.")
  
  # Create a placeholder 'Type' column (will be renamed to Genome.source)
  df_main_data$Type <- "Undefined" 
}

# Rename the 'Type' column to 'Genome.source' internally for R-friendly names
df_main_data <- df_main_data %>%
  rename(Genome.source = Type)

# Adjust the values within the new 'Genome.source' column
df_main_data <- df_main_data %>%
  mutate(
    Genome.source = case_when(
      Genome.source == "Other" ~ "Publicly available",
      # Add other mappings if necessary, or just keep default for others
      TRUE ~ Genome.source 
    )
  )

# Sort genomes by species and Genome.source
df_main_data <- df_main_data %>%
  arrange(Species, Genome.source)

# Define the *raw* metabolic function names to select for the heatmap
# These must EXACTLY match the original column names in your 'metadata_metabolism_2.xlsx' file.
selected_metabolic_functions_raw <- c(
  "Sulphur metabolism: thiosulphate => sulphite",
  "Nitrogen metabolism: nitrous oxide => nitrogen",
  "CAZy: Polyphenolics"
  # Add ALL other metabolic function columns from your 'metadata_metabolism_2.xlsx' here
  # E.g., "Methanogenesis and methanotrophy: acetate => methane, pt 2"
)

# Convert these raw names to R-friendly names that will match the df_main_data columns
selected_metabolic_functions_cleaned <- make.names(selected_metabolic_functions_raw)

# --- Debugging Column Names (useful for verification) ---
message("\n--- Column Name Debugging Information ---")
message("Column names in df_main_data (after cleaning and renaming):")
print(colnames(df_main_data))
message("\nTarget metabolic function names (after make.names() applied to your list):")
print(selected_metabolic_functions_cleaned)

# Check if all desired metabolic function columns exist in the dataframe
missing_metabolic_cols <- selected_metabolic_functions_cleaned[!selected_metabolic_functions_cleaned %in% colnames(df_main_data)]
if (length(missing_metabolic_cols) > 0) {
  stop(paste("ERROR: The following metabolic function columns are still missing in the main data.",
             "Please re-check 'metadata_metabolism_2.xlsx' and 'selected_metabolic_functions_raw' list for typos or mismatches:",
             paste(missing_metabolic_cols, collapse = ", ")))
} else {
  message("\nSUCCESS: All selected metabolic function columns found in df_main_data for plotting.")
}
message("------------------------------------------")


# ---- Build binary matrix ----
# Select 'Genome' and the cleaned metabolic function columns from df_main_data
binary_matrix <- df_main_data %>%
  select(Genome, all_of(selected_metabolic_functions_cleaned))

# Convert to data frame and set rownames
binary_matrix <- as.data.frame(binary_matrix)
rownames(binary_matrix) <- binary_matrix$Genome
binary_matrix <- binary_matrix[, -1] # Remove the Genome column from the matrix data

# Convert TRUE/FALSE (from Excel) or other values to 1/0 integers
# This sequence ensures logical conversion first, then integer.
binary_matrix <- binary_matrix %>%
  mutate(across(everything(), as.logical)) %>%
  mutate(across(everything(), as.integer))

# Transpose and assign column names
# Metabolic functions become rows, genomes become columns.
binary_matrix <- t(binary_matrix)
# Column names of the matrix are now the Genome IDs
colnames(binary_matrix) <- df_main_data$Genome

# NEW: Wrap row names to prevent truncation
# This is key to displaying long metabolic function names completely.
# Adjust 'width' as needed to control where line breaks occur.
# Smaller width = more breaks, taller rows. Larger width = fewer breaks, wider plot.
wrapped_row_names <- stringr::str_wrap(rownames(binary_matrix), width = 25) # Experiment with 'width'
rownames(binary_matrix) <- wrapped_row_names


# ---- Create annotation table with new order and display names ----
# Select relevant metadata for column annotations from df_main_data
annotation_col <- df_main_data %>%
  # Use 'Genome.source' internally
  select(Genome, Genome.source, Host, Species, Completeness) %>% 
  column_to_rownames("Genome") %>%
  as.data.frame()

# Rename the column name for display in the pheatmap legend.
# We change "Genome.source" (the R-friendly name) to "Genome source" (the desired display name).
colnames(annotation_col) <- gsub("Genome.source", "Genome source", colnames(annotation_col))


# ---- Define annotation colors ----
annotation_colors <- list(
  # Use "Genome source" as the key here to match the renamed column in annotation_col
  "Genome source" = c( 
    "MAGs from this study" = "#000000",
    "Publicly available" = "#f3f6f4", # Changed "Other" to "Publicly available"
    "Undefined" = "#D3D3D3"          # Color for the 'Undefined' Type if it was created
    # Add other 'Genome.source' categories from your data here if they exist
  ),
  Host = c(
    "Human" = "#3d85c6",
    "Gorilla" = "#6aa84f"
    # Add other 'Host' categories from your data here if they exist
  ),
  Species = c(
    "C. infans" = "#45818e",
    "C. sp900539255" = "#d9ead3",
    "Other" = "#cccccc" # Color for any genomes not matching infans or sp900539255
  ),
  Completeness = c(
    "50-60%" = "#ead1dc",
    "60-70%" = "#d5a6bd",
    "70-80%" = "#c27ba0",
    "80-90%" = "#a64d79",
    "90-100%" = "#741b47"
  )
)

# ==============================================================================
# 3. Draw and Save Heatmap (without annotation legends)
# ==============================================================================

# Open a PNG device for high-resolution output for the main heatmap
# Increased WIDTH again, and height might need adjustment if row names wrap significantly.
png("Dram_heatmap_plot.png", width = 25, height = 12, units = "in", res = 300) # Width still 25, consider adjusting height if rows get taller

# Draw heatmap using pheatmap
p <- pheatmap(
  mat = as.matrix(binary_matrix), # Ensure matrix is numeric for pheatmap
  cluster_rows = FALSE,            # Do not cluster metabolic functions (rows)
  cluster_cols = FALSE,            # Do not cluster genomes (columns)
  color = c("#FFF2CC", "#990000"),  # Colors: Absent (0) → Present (1)
  breaks = c(-0.5, 0.5, 1.5),      # Define breaks to map 0 to first color, 1 to second
  border_color = "grey90",         # Cell border color
  show_rownames = TRUE,            # Show metabolic function names on rows
  show_colnames = FALSE,           # Hide genome names on columns (annotations provide info)
  annotation_col = annotation_col, # Add column annotations (for genomes)
  annotation_colors = annotation_colors, # Colors for annotations
  legend = FALSE,                  # Suppress default pheatmap cell legend (as we have custom one)
  fontsize = 14,                   # General font size
  fontsize_row = 14,               # Font size for row names (metabolic functions)
  cellwidth = 12,                  # Width of individual cells (genomes)
  cellheight = 20,                 # Height of individual cells (functions)
  annotation_names_col = TRUE,     # Show names for annotation columns (e.g., "Species", "Host")
  annotation_legend = FALSE        # IMPORTANT: Disable pheatmap's built-in annotation legends
)

# Print the heatmap object to the current device (PNG)
print(p)

# ---- Add custom "Metabolic functions" legend (still on this plot) ----
# Coordinates are relative to the plot area (npc = normal plot coordinates)
legend_x_top_left <- unit(0.15, "npc") 
legend_y_top_left <- unit(0.95, "npc")

# Present square
grid.rect(x = legend_x_top_left, y = legend_y_top_left,
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#990000", col = "grey30"))
grid.text("Present", x = legend_x_top_left + unit(0.03, "npc"), y = legend_y_top_left,
          just = "left", gp = gpar(fontsize = 12))

# Absent square
grid.rect(x = legend_x_top_left, y = legend_y_top_left - unit(0.04, "npc"),
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#FFF2CC", col = "grey30"))
grid.text("Absent", x = legend_x_top_left + unit(0.03, "npc"), y = legend_y_top_left - unit(0.04, "npc"),
          just = "left", gp = gpar(fontsize = 12))

# Legend title
grid.text("Metabolic functions", x = legend_x_top_left,
          y = legend_y_top_left + unit(0.04, "npc"),
          just = "left",
          gp = gpar(fontface = "bold", fontsize = 14))

# Close the PNG device for the main heatmap
dev.off()

message("\nMain heatmap saved as 'Dram_heatmap_plot.png' (without annotation legends).")

# ==============================================================================
# 4. Generate Separate Annotation Legends (using ggplot2)
# ==============================================================================

# Helper function to create and save a single legend plot
create_and_save_legend <- function(data_column_name_in_df, legend_title_display, colors_list_for_legend, filename) {
  
  # Get the unique categories from the specified column in the main data frame
  categories_in_data <- unique(df_main_data[[data_column_name_in_df]])
  
  # Filter and order the colors list to only include categories actually present in the data,
  # and maintain the order specified in annotation_colors.
  ordered_categories_with_colors <- colors_list_for_legend[names(colors_list_for_legend) %in% categories_in_data]
  
  # Ensure the categories are factors with correct levels for consistent plotting order
  legend_df <- data.frame(
    category = factor(names(ordered_categories_with_colors), levels = names(ordered_categories_with_colors)),
    color_hex = ordered_categories_with_colors
  )
  
  # Create the ggplot legend plot
  p_legend <- ggplot(legend_df, aes(y = category, x = 1)) +
    # Use geom_tile for colored squares
    geom_tile(aes(fill = category), width = 0.5, height = 0.8, color = "black", linewidth = 0.2) + 
    # Manually set fill colors based on the 'color_hex' column
    scale_fill_manual(values = setNames(legend_df$color_hex, legend_df$category), name = legend_title_display) +
    # Add text labels next to the squares
    geom_text(aes(label = category), hjust = 0, nudge_x = 0.6, size = 4) + # Adjust text size as needed
    theme_void() + # Minimal theme
    theme(
      legend.position = "none", # Hide ggplot's built-in legend as we are creating it manually
      plot.margin = margin(10, 10, 10, 10, "pt"), # Add some margin
      axis.title = element_blank(), # Remove axis titles
      axis.text = element_blank(),  # Remove axis text
      axis.ticks = element_blank(), # Remove axis ticks
      panel.grid = element_blank(), # Remove grid lines
      panel.background = element_rect(fill = "white", color = NA), # Ensure white background for transparent PNGs
      plot.title = element_text(hjust = 0, face = "bold", size = 14, margin = margin(b = 5)) # Custom title
    ) +
    labs(title = legend_title_display) # Set plot title as the legend title
  
  # Calculate appropriate height for the legend plot based on number of categories
  legend_height_inches <- max(0.5 * length(categories_in_data) + 1, 2) # Min height 2 inches
  
  # Save the legend plot
  ggsave(filename, plot = p_legend, width = 5, height = legend_height_inches, units = "in", dpi = 300, bg = "white")
  message(paste0("Legend saved: ", filename))
}

# Generate and save each annotation legend
create_and_save_legend("Genome.source", "Genome source", annotation_colors[["Genome source"]], "Genome_source_legend.png")
create_and_save_legend("Host", "Host", annotation_colors$Host, "Host_legend.png")
create_and_save_legend("Species", "Species", annotation_colors$Species, "Species_legend.png")
create_and_save_legend("Completeness", "Completeness", annotation_colors$Completeness, "Completeness_legend.png")

message("\nSeparate annotation legends generated. You can now combine them manually with your heatmap.")
message("The main heatmap file 'Dram_heatmap_plot.png' no longer includes these annotation legends.")

################################################################################
################################################################################
################################################################################

############################## TEST DEEP #######################################

# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(tibble)
library(grid)
library(stringr)    
library(readr)      
library(RColorBrewer)
library(ggplot2)    

# Set working directory
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')

# ==============================================================================
# 1. Data Loading and Initial Cleaning
# ==============================================================================

df_main_data <- read_xlsx("metadata_metabolism_2.xlsx")

# Clean column names
colnames(df_main_data) <- make.names(colnames(df_main_data))

# ==============================================================================
# 2. Data Preparation for Heatmap
# ==============================================================================

df_main_data <- df_main_data %>%
  mutate(
    Species = case_when(
      grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
      grepl("900539255", Taxonomy) ~ "C. sp900539255",
      TRUE ~ "Other"
    )
  ) %>%
  mutate(
    Completeness = cut(Completeness,
                       breaks = c(50, 60, 70, 80, 90, 100),
                       labels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"),
                       include.lowest = TRUE)
  )

# Handle 'Type' column
if (!"Type" %in% colnames(df_main_data)) {
  message("WARNING: Original 'Type' column not found. Adding placeholder.")
  df_main_data$Type <- "Undefined" 
}

# Rename and adjust values
df_main_data <- df_main_data %>%
  rename(Genome.source = Type) %>%
  mutate(
    Genome.source = case_when(
      Genome.source == "Other" ~ "Publicly available",
      TRUE ~ Genome.source 
    )
  )

# Sort genomes
df_main_data <- df_main_data %>%
  arrange(Species, Genome.source)

# Define metabolic functions
selected_metabolic_functions_raw <- c(
  "Sulphur metabolism: thiosulphate => sulphite",
  "Nitrogen metabolism: nitrous oxide => nitrogen",
  "CAZy: Polyphenolics"
  # Add other metabolic functions here
)

selected_metabolic_functions_cleaned <- make.names(selected_metabolic_functions_raw)

# Verify columns
message("\n--- Column Name Debugging ---")
message("Columns in df_main_data:")
print(colnames(df_main_data))
message("\nTarget metabolic functions:")
print(selected_metabolic_functions_cleaned)

missing_metabolic_cols <- selected_metabolic_functions_cleaned[!selected_metabolic_functions_cleaned %in% colnames(df_main_data)]
if (length(missing_metabolic_cols) > 0) {
  stop(paste("ERROR: Missing columns:", paste(missing_metabolic_cols, collapse = ", ")))
} else {
  message("\nSUCCESS: All metabolic columns found.")
}
message("------------------------------------------")

# Build binary matrix
binary_matrix <- df_main_data %>%
  select(Genome, all_of(selected_metabolic_functions_cleaned)) %>%
  as.data.frame() %>%
  column_to_rownames("Genome") %>%
  mutate(across(everything(), as.logical)) %>%
  mutate(across(everything(), as.integer)) %>%
  t()

# Apply manual name formatting with line breaks
name_remapping_manual <- c(
  "Sulphur.metabolism..thiosulphate....sulphite" = "Sulphur metabolism\nthiosulphate => sulphite",
  "Nitrogen.metabolism..nitrous.oxide....nitrogen" = "Nitrogen metabolism\nnitrous oxide => nitrogen",
  "CAZy..Polyphenolics" = "CAZy:\nPolyphenolics"
)

for (i in seq_along(rownames(binary_matrix))) {
  current_name <- rownames(binary_matrix)[i]
  if (current_name %in% names(name_remapping_manual)) {
    rownames(binary_matrix)[i] <- name_remapping_manual[current_name]
  }
}

# Create annotation table
annotation_col <- df_main_data %>%
  select(Genome, Genome.source, Host, Species, Completeness) %>% 
  column_to_rownames("Genome") %>%
  as.data.frame()

colnames(annotation_col) <- gsub("Genome.source", "Genome source", colnames(annotation_col))

# Define annotation colors
annotation_colors <- list(
  "Genome source" = c( 
    "MAGs from this study" = "#000000",
    "Publicly available" = "#f3f6f4",
    "Undefined" = "#D3D3D3"
  ),
  Host = c(
    "Human" = "#3d85c6",
    "Gorilla" = "#6aa84f"
  ),
  Species = c(
    "C. infans" = "#45818e",
    "C. sp900539255" = "#d9ead3",
    "Other" = "#cccccc"
  ),
  Completeness = c(
    "50-60%" = "#ead1dc",
    "60-70%" = "#d5a6bd",
    "70-80%" = "#c27ba0",
    "80-90%" = "#a64d79",
    "90-100%" = "#741b47"
  )
)

# ==============================================================================
# 3. Draw and Save Heatmap (with improved row name display)
# ==============================================================================

# INCREASED DIMENSIONS FOR BETTER FIT
png("Dram_heatmap_plot.png", width = 12, height = 8, units = "in", res = 300)

p <- pheatmap(
  mat = as.matrix(binary_matrix),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = c("#FFF2CC", "#990000"),
  breaks = c(-0.5, 0.5, 1.5),
  border_color = "grey90",
  show_rownames = TRUE,
  show_colnames = FALSE,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  legend = FALSE,
  fontsize = 14,
  fontsize_row = 11,          # Adjusted for multi-line labels
  cellwidth = 12,
  cellheight = 28,            # Increased height for multi-line labels
  annotation_names_col = TRUE,
  annotation_legend = FALSE
)

print(p)

# Add custom legend
legend_x_top_left <- unit(0.15, "npc") 
legend_y_top_left <- unit(0.95, "npc")

grid.rect(x = legend_x_top_left, y = legend_y_top_left,
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#990000", col = "grey30"))
grid.text("Present", x = legend_x_top_left + unit(0.03, "npc"), y = legend_y_top_left,
          just = "left", gp = gpar(fontsize = 12))

grid.rect(x = legend_x_top_left, y = legend_y_top_left - unit(0.04, "npc"),
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#FFF2CC", col = "grey30"))
grid.text("Absent", x = legend_x_top_left + unit(0.03, "npc"), y = legend_y_top_left - unit(0.04, "npc"),
          just = "left", gp = gpar(fontsize = 12))

grid.text("Metabolic functions", x = legend_x_top_left,
          y = legend_y_top_left + unit(0.04, "npc"),
          just = "left",
          gp = gpar(fontface = "bold", fontsize = 14))

dev.off()

message("\nMain heatmap saved as 'Dram_heatmap_plot.png'")

# ==============================================================================
# 4. Generate Separate Annotation Legends (with increased spacing)
# ==============================================================================

# Function to create annotation legends with perfect alignment
create_annotation_legend <- function(title, colors, filename) {
  # Calculate dimensions based on number of items
  n_items <- length(colors)
  
  # Tight spacing parameters
  item_height <- 0.25   # Height per item
  title_space <- 0.35    # Space between title and first item
  top_padding <- 0.2    # Padding at top
  bottom_padding <- 0.2 # Padding at bottom
  
  # Calculate total height
  total_height <- n_items * item_height + title_space + top_padding + bottom_padding
  
  # Open PNG device
  png(filename, width = 5, height = total_height, units = "in", res = 300, bg = "white")
  
  # Set up viewport with minimal margins
  pushViewport(viewport(
    x = unit(0.05, "npc"),
    y = unit(1, "npc"),
    width = unit(0.95, "npc"),
    height = unit(0.95, "npc"),
    just = c("left", "top")
  ))
  
  # Draw title aligned with squares
  grid.text(title, 
            x = unit(0.1, "npc"),  # Align with left edge of squares
            y = unit(1, "npc") - unit(top_padding, "in"),
            just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 14))
  
  # Starting position for first item (directly below title)
  start_y <- unit(1, "npc") - unit(top_padding + title_space, "in")
  
  # Draw each legend item
  for (i in seq_along(colors)) {
    # Calculate y position
    y_pos <- start_y - unit((i - 1) * item_height, "in")
    
    # Draw color box
    grid.rect(
      x = unit(0.1, "npc"),
      y = y_pos,
      width = unit(0.2, "in"),
      height = unit(0.2, "in"),
      just = c("left", "center"),
      gp = gpar(fill = colors[i], col = "black")
    )
    
    # Draw label
    grid.text(
      names(colors)[i],
      x = unit(0.1, "npc") + unit(0.25, "in"),
      y = y_pos,
      just = c("left", "center"),
      gp = gpar(fontsize = 12)
    )
  }
  
  # Close device
  dev.off()
  message(paste("Optimized legend saved:", filename))
}

# Generate all legends with perfect alignment
create_annotation_legend(
  "Genome source", 
  annotation_colors[["Genome source"]], 
  "Genome_source_legend.png"
)

create_annotation_legend(
  "Host", 
  annotation_colors$Host, 
  "Host_legend.png"
)

create_annotation_legend(
  "Species", 
  annotation_colors$Species, 
  "Species_legend.png"
)

create_annotation_legend(
  "Completeness", 
  annotation_colors$Completeness, 
  "Completeness_legend.png"
)

message("\nAll plots generated successfully!")
message("Heatmap dimensions: 36x15 inches")
message("Metabolic function names formatted with line breaks")
message("Annotation legends now have perfect title-square alignment")

########################### Better legends #####################################

# ==============================================================================
# 4. Generate Separate Annotation Legends with C. infans in Italic
# ==============================================================================

# Modified function to create annotation legends with italic support
create_annotation_legend <- function(title, colors, filename) {
  # Calculate dimensions based on number of items
  n_items <- length(colors)
  
  # Tight spacing parameters
  item_height <- 0.25   # Height per item
  title_space <- 0.35   # Space between title and first item
  top_padding <- 0.2    # Padding at top
  bottom_padding <- 0.2 # Padding at bottom
  
  # Calculate total height
  total_height <- n_items * item_height + title_space + top_padding + bottom_padding
  
  # Open PNG device
  png(filename, width = 5, height = total_height, units = "in", res = 300, bg = "white")
  
  # Set up viewport with minimal margins
  pushViewport(viewport(
    x = unit(0.05, "npc"),
    y = unit(1, "npc"),
    width = unit(0.95, "npc"),
    height = unit(0.95, "npc"),
    just = c("left", "top")
  ))
  
  # Draw title aligned with squares
  grid.text(title, 
            x = unit(0.1, "npc"),  # Align with left edge of squares
            y = unit(1, "npc") - unit(top_padding, "in"),
            just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 14))
  
  # Starting position for first item (directly below title)
  start_y <- unit(1, "npc") - unit(top_padding + title_space, "in")
  
  # Draw each legend item
  for (i in seq_along(colors)) {
    # Calculate y position
    y_pos <- start_y - unit((i - 1) * item_height, "in")
    
    # Draw color box
    grid.rect(
      x = unit(0.1, "npc"),
      y = y_pos,
      width = unit(0.2, "in"),
      height = unit(0.2, "in"),
      just = c("left", "center"),
      gp = gpar(fill = colors[i], col = "black")
    )
    
    # Prepare label text with italic for C. infans
    label_text <- names(colors)[i]
    
    # Apply italic formatting if it's C. infans in Species legend
    if (title == "Species" && label_text == "C. infans") {
      grid.text(
        label_text,
        x = unit(0.1, "npc") + unit(0.25, "in"),
        y = y_pos,
        just = c("left", "center"),
        gp = gpar(fontsize = 12, fontface = "italic")
      )
    } else {
      grid.text(
        label_text,
        x = unit(0.1, "npc") + unit(0.25, "in"),
        y = y_pos,
        just = c("left", "center"),
        gp = gpar(fontsize = 12)
      )
    }
  }
  
  # Close device
  dev.off()
  message(paste("Optimized legend saved:", filename))
}

# ==============================================================================
# 5. Create Metabolic Functions Legend (in the same style)
# ==============================================================================

create_metabolic_legend <- function(filename) {
  # Define metabolic legend items
  metabolic_items <- c("Present", "Absent")
  metabolic_colors <- c("#990000", "#FFF2CC")
  
  # Parameters
  n_items <- length(metabolic_items)
  item_height <- 0.25
  title_space <- 0.35
  top_padding <- 0.2
  bottom_padding <- 0.2
  total_height <- n_items * item_height + title_space + top_padding + bottom_padding
  
  # Open PNG device
  png(filename, width = 5, height = total_height, units = "in", res = 300, bg = "white")
  
  pushViewport(viewport(
    x = unit(0.05, "npc"),
    y = unit(1, "npc"),
    width = unit(0.95, "npc"),
    height = unit(0.95, "npc"),
    just = c("left", "top")
  ))
  
  # Draw title
  grid.text("Metabolic functions", 
            x = unit(0.1, "npc"),
            y = unit(1, "npc") - unit(top_padding, "in"),
            just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 14))
  
  # Starting position for items
  start_y <- unit(1, "npc") - unit(top_padding + title_space, "in")
  
  # Draw each item
  for (i in 1:n_items) {
    y_pos <- start_y - unit((i - 1) * item_height, "in")
    
    # Draw color box
    grid.rect(
      x = unit(0.1, "npc"),
      y = y_pos,
      width = unit(0.2, "in"),
      height = unit(0.2, "in"),
      just = c("left", "center"),
      gp = gpar(fill = metabolic_colors[i], col = "black")
    )
    
    # Draw label
    grid.text(
      metabolic_items[i],
      x = unit(0.1, "npc") + unit(0.25, "in"),
      y = y_pos,
      just = c("left", "center"),
      gp = gpar(fontsize = 12)
    )
  }
  
  dev.off()
  message(paste("Metabolic functions legend saved:", filename))
}

# ==============================================================================
# 6. Generate All Legends
# ==============================================================================

# Generate annotation legends
create_annotation_legend(
  "Genome source", 
  annotation_colors[["Genome source"]], 
  "Genome_source_legend.png"
)

create_annotation_legend(
  "Host", 
  annotation_colors$Host, 
  "Host_legend.png"
)

create_annotation_legend(
  "Species", 
  annotation_colors$Species, 
  "Species_legend.png"
)

create_annotation_legend(
  "Completeness", 
  annotation_colors$Completeness, 
  "Completeness_legend.png"
)

# Generate metabolic functions legend
create_metabolic_legend("Metabolic_functions_legend.png")

message("\nAll plots generated successfully!")
message("Heatmap dimensions: 36x15 inches")
message("Metabolic function names formatted with line breaks")
message("C. infans shown in italic in Species legend")
message("All legends created with consistent styling")



############ FINAL VERSION _ High quality ###############


# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(tibble)
library(grid)
library(stringr)
library(readr)
library(RColorBrewer)
library(ggplot2)

# Set working directory (Please ensure this directory exists!)
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')

# ==============================================================================
# 1. Data Loading and Initial Cleaning
# ==============================================================================

df_main_data <- read_xlsx("metadata_metabolism_2.xlsx")

# Clean column names
colnames(df_main_data) <- make.names(colnames(df_main_data))

# ==============================================================================
# 2. Data Preparation for Heatmap
# ==============================================================================

df_main_data <- df_main_data %>%
  mutate(
    Species = case_when(
      grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
      grepl("900539255", Taxonomy) ~ "C. sp900539255",
      TRUE ~ "Other"
    )
  ) %>%
  mutate(
    Completeness = cut(Completeness,
                       breaks = c(50, 60, 70, 80, 90, 100),
                       labels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"),
                       include.lowest = TRUE)
  )

# Handle 'Type' column
if (!"Type" %in% colnames(df_main_data)) {
  message("WARNING: Original 'Type' column not found. Adding placeholder.")
  df_main_data$Type <- "Undefined"
}

# Rename and adjust values
df_main_data <- df_main_data %>%
  rename(Genome.source = Type) %>%
  mutate(
    Genome.source = case_when(
      Genome.source == "Other" ~ "Publicly available",
      TRUE ~ Genome.source
    )
  )

# Sort genomes
df_main_data <- df_main_data %>%
  arrange(Species, Genome.source)

# Define metabolic functions
selected_metabolic_functions_raw <- c(
  "Sulphur metabolism: thiosulphate => sulphite",
  "Nitrogen metabolism: nitrous oxide => nitrogen",
  "CAZy: Polyphenolics"
  # Add other metabolic functions here
)

selected_metabolic_functions_cleaned <- make.names(selected_metabolic_functions_raw)

# Check for missing columns (error handling)
missing_metabolic_cols <- selected_metabolic_functions_cleaned[!selected_metabolic_functions_cleaned %in% colnames(df_main_data)]
if (length(missing_metabolic_cols) > 0) {
  stop(paste("ERROR: Missing columns:", paste(missing_metabolic_cols, collapse = ", ")))
}

# Build binary matrix
binary_matrix <- df_main_data %>%
  select(Genome, all_of(selected_metabolic_functions_cleaned)) %>%
  as.data.frame() %>%
  column_to_rownames("Genome") %>%
  mutate(across(everything(), as.logical)) %>%
  mutate(across(everything(), as.integer)) %>%
  t()

# Apply manual name formatting with line breaks
name_remapping_manual <- c(
  "Sulphur.metabolism..thiosulphate....sulphite" = "Sulphur metabolism\nthiosulphate => sulphite",
  "Nitrogen.metabolism..nitrous.oxide....nitrogen" = "Nitrogen metabolism\nnitrous oxide => nitrogen",
  "CAZy..Polyphenolics" = "CAZy:\nPolyphenolics"
)

for (i in seq_along(rownames(binary_matrix))) {
  current_name <- rownames(binary_matrix)[i]
  if (current_name %in% names(name_remapping_manual)) {
    rownames(binary_matrix)[i] <- name_remapping_manual[current_name]
  }
}

# Create annotation table
annotation_col <- df_main_data %>%
  select(Genome, Genome.source, Host, Species, Completeness) %>%
  column_to_rownames("Genome") %>%
  as.data.frame()

colnames(annotation_col) <- gsub("Genome.source", "Genome source", colnames(annotation_col))

# Define annotation colors
annotation_colors <- list(
  "Genome source" = c(
    "MAGs from this study" = "#000000",
    "Publicly available" = "#f3f6f4",
    "Undefined" = "#D3D3D3"
  ),
  Host = c(
    "Human" = "#3d85c6",
    "Gorilla" = "#6aa84f"
  ),
  Species = c(
    "C. infans" = "#45818e",
    "C. sp900539255" = "#d9ead3",
    "Other" = "#cccccc"
  ),
  Completeness = c(
    "50-60%" = "#ead1dc",
    "60-70%" = "#d5a6bd",
    "70-80%" = "#c27ba0",
    "80-90%" = "#a64d79",
    "90-100%" = "#741b47"
  )
)

# ==============================================================================
# 3. Draw and Save Heatmap (PDF 400 DPI)
# ==============================================================================

# ❗ CORRECTION: Removed 'units = "in"' argument ❗
pdf("Dram_heatmap_plot.pdf", width = 12, height = 8) 

p <- pheatmap(
  mat = as.matrix(binary_matrix),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = c("#FFF2CC", "#990000"),
  breaks = c(-0.5, 0.5, 1.5),
  border_color = "grey90",
  show_rownames = TRUE,
  show_colnames = FALSE,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  legend = FALSE,
  fontsize = 14,
  fontsize_row = 11,
  cellwidth = 12,
  cellheight = 28,
  annotation_names_col = TRUE,
  annotation_legend = FALSE
)

print(p)

# Add custom legend for presence/absence
legend_x_top_left <- unit(0.15, "npc")
legend_y_top_left <- unit(0.95, "npc")

grid.rect(x = legend_x_top_left, y = legend_y_top_left,
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#990000", col = "grey30"))
grid.text("Present", x = legend_x_top_left + unit(0.03, "npc"), y = legend_y_top_left,
          just = "left", gp = gpar(fontsize = 12))

grid.rect(x = legend_x_top_left, y = legend_y_top_left - unit(0.04, "npc"),
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#FFF2CC", col = "grey30"))
grid.text("Absent", x = legend_x_top_left + unit(0.03, "npc"), y = legend_y_top_left - unit(0.04, "npc"),
          just = "left", gp = gpar(fontsize = 12))

grid.text("Metabolic functions", x = legend_x_top_left,
          y = legend_y_top_left + unit(0.04, "npc"),
          just = "left",
          gp = gpar(fontface = "bold", fontsize = 14))

dev.off() # Close the PDF device

message("\nMain heatmap saved as 'Dram_heatmap_plot.pdf' (Vector/400 DPI equivalent)")

# ==============================================================================
# 4. Generate Separate Annotation Legends (PDF 400 DPI)
# ==============================================================================

# ❗ CORRECTION: Function updated to use pdf() correctly ❗
create_annotation_legend <- function(title, colors, filename, dpi = 400) {
  # Calculate dimensions based on number of items
  n_items <- length(colors)
  
  # Tight spacing parameters
  item_height <- 0.25
  title_space <- 0.35
  top_padding <- 0.2
  bottom_padding <- 0.2
  
  # Calculate total height (in inches)
  total_height <- n_items * item_height + title_space + top_padding + bottom_padding
  
  # ❗ CORRECTION: Open PDF device, removed 'units' argument ❗
  pdf(filename, width = 5, height = total_height)
  
  # Set up viewport with minimal margins
  pushViewport(viewport(
    x = unit(0.05, "npc"),
    y = unit(1, "npc"),
    width = unit(0.95, "npc"),
    height = unit(0.95, "npc"),
    just = c("left", "top")
  ))
  
  # Draw title aligned with squares
  grid.text(title,
            x = unit(0.1, "npc"),
            y = unit(1, "npc") - unit(top_padding, "in"),
            just = c("left", "top"),
            gp = gpar(fontface = "bold", fontsize = 14))
  
  # Starting position for first item (directly below title)
  start_y <- unit(1, "npc") - unit(top_padding + title_space, "in")
  
  # Draw each legend item
  for (i in seq_along(colors)) {
    # Calculate y position
    y_pos <- start_y - unit((i - 1) * item_height, "in")
    
    # Draw color box
    grid.rect(
      x = unit(0.1, "npc"),
      y = y_pos,
      width = unit(0.2, "in"),
      height = unit(0.2, "in"),
      just = c("left", "center"),
      gp = gpar(fill = colors[i], col = "black")
    )
    
    # Draw label
    grid.text(
      names(colors)[i],
      x = unit(0.1, "npc") + unit(0.25, "in"),
      y = y_pos,
      just = c("left", "center"),
      gp = gpar(fontsize = 12)
    )
  }
  
  # Close device
  dev.off()
  message(paste("Optimized legend saved:", filename))
}

# Generate all legends with perfect alignment
create_annotation_legend(
  "Genome source",
  annotation_colors[["Genome source"]],
  "Genome_source_legend.pdf"
)

create_annotation_legend(
  "Host",
  annotation_colors$Host,
  "Host_legend.pdf"
)

create_annotation_legend(
  "Species",
  annotation_colors$Species,
  "Species_legend.pdf"
)

create_annotation_legend(
  "Completeness",
  annotation_colors$Completeness,
  "Completeness_legend.pdf"
)

message("\nAll plots generated successfully!")
message("Heatmap and all four annotation legends saved as PDF files (vector-based for high quality).")

















################################################################################
################################################################################
################################################################################

# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(tibble)
library(grid)

# Set working directory
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')

# Load metadata
df <- read_xlsx("metadata_metabolism_2.xlsx")

# Add species from taxonomy
df <- df %>%
  mutate(
    Species = case_when(
      grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
      grepl("900539255", Taxonomy) ~ "C. sp900539255",
      TRUE ~ "Other"
    )
  )

# Sort genomes by species and type
df <- df %>%
  arrange(Species, Type)

# ---- Build binary matrix ----
binary_matrix <- df %>%
  select(Genome,
         `Sulphur metabolism: thiosulphate => sulphite`,
         `Nitrogen metabolism: nitrous oxide => nitrogen`,
         `CAZy: Polyphenolics`)

# Convert to data frame and set rownames
binary_matrix <- as.data.frame(binary_matrix)
rownames(binary_matrix) <- binary_matrix$Genome
binary_matrix <- binary_matrix[, -1]

# Convert TRUE/FALSE to 1/0
binary_matrix <- binary_matrix %>%
  mutate(across(everything(), as.logical)) %>%
  mutate(across(everything(), as.integer))

# Transpose and assign column names
binary_matrix <- t(binary_matrix)
colnames(binary_matrix) <- df$Genome

# ---- Create annotation table ----
annotation_col <- df %>%
  select(Genome, Species, Host, Type) %>%
  column_to_rownames("Genome") %>%
  as.data.frame()

# ---- Define annotation colors ----
annotation_colors <- list(
  Species = c(
    "C. infans" = "#45818e",
    "C. sp900539255" = "#d9ead3"
  ),
  Host = c(
    "Human" = "#3d85c6",
    "Gorilla" = "#6aa84f"
  ),
  Type = c(
    "MAGs from this study" = "#000000",
    "Other" = "#f3f6f4"
  )
)

# ---- Draw heatmap ----
p <- pheatmap(
  mat = binary_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = c("#FFF2CC", "#990000"),  # Absent → Present
  breaks = c(-0.5, 0.5, 1.5),
  border_color = "grey90",
  show_rownames = TRUE,             # Show metabolic functions
  show_colnames = FALSE,            # Hide genome names
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  legend = FALSE,                   # Custom legend instead
  fontsize = 10,
  cellwidth = 12,                   # Narrower columns
  cellheight = 20                   # Shorter function rows
)

# ---- Add custom "Metabolic functions" legend ----
legend_x <- unit(0.85, "npc")
legend_y <- unit(0.85, "npc")

# Present square
grid.rect(x = legend_x, y = legend_y,
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#990000", col = "grey30"))
grid.text("Present", x = unit(0.89, "npc"), y = legend_y,
          just = "left", gp = gpar(fontsize = 10))

# Absent square
grid.rect(x = legend_x, y = legend_y - unit(0.04, "npc"),
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#FFF2CC", col = "grey30"))
grid.text("Absent", x = unit(0.89, "npc"), y = legend_y - unit(0.04, "npc"),
          just = "left", gp = gpar(fontsize = 10))

# Legend title
grid.text("Metabolic functions", x = legend_x,
          y = legend_y + unit(0.04, "npc"),
          just = "left", gp = gpar(fontface = "bold", fontsize = 11))


### TEST ONLY TO PUT "C." IN ITALICS ########### (NOT WORKING)

# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(tibble)
library(grid)
library(ComplexHeatmap)
library(circlize)

# Set working directory
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')

# Load metadata
df <- read_xlsx("metadata_metabolism_2.xlsx")

# Add species from taxonomy
df <- df %>%
  mutate(
    Species = case_when(
      grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
      grepl("900539255", Taxonomy) ~ "C. sp900539255",
      TRUE ~ "Other"
    )
  ) %>%
  # Convert Species to a factor with a defined order
  mutate(Species = factor(Species, levels = c("C. infans", "C. sp900539255", "Other")))

# Sort genomes by species and type
df <- df %>%
  arrange(Species, Type)

# ---- Build binary matrix ----
binary_matrix <- df %>%
  select(Genome,
         `Sulphur metabolism: thiosulphate => sulphite`,
         `Nitrogen metabolism: nitrous oxide => nitrogen`,
         `CAZy: Polyphenolics`)

# Convert to data frame and set rownames
binary_matrix <- as.data.frame(binary_matrix)
rownames(binary_matrix) <- binary_matrix$Genome
binary_matrix <- binary_matrix[, -1]

# Convert TRUE/FALSE to 1/0
binary_matrix <- binary_matrix %>%
  mutate(across(everything(), as.logical)) %>%
  mutate(across(everything(), as.integer))

# Transpose and assign column names
binary_matrix <- t(binary_matrix)
colnames(binary_matrix) <- df$Genome

# ---- Create annotation table ----
annotation_col <- df %>%
  select(Genome, Species, Host, Type) %>%
  column_to_rownames("Genome") %>%
  as.data.frame()

# ---- Align annotation_col and binary_matrix ----
common_genomes <- intersect(colnames(binary_matrix), rownames(annotation_col))
binary_matrix <- binary_matrix[, common_genomes, drop = FALSE]
annotation_col <- annotation_col[common_genomes, , drop = FALSE]

# ---- Define annotation colors ----
annotation_colors <- list(
  Species = c(
    "C. infans" = "#45818e",
    "C. sp900539255" = "#d9ead3",
    "Other" = "#cccccc"
  ),
  Host = c(
    "Human" = "#3d85c6",
    "Gorilla" = "#6aa84f"
  ),
  Type = c(
    "MAGs from this study" = "#000000",
    "Other" = "#f3f6f4"
  )
)

# ---- Convert annotation to ComplexHeatmap annotations ----
ha <- HeatmapAnnotation(
  df = annotation_col,
  col = annotation_colors,
  annotation_name_side = "left",
  annotation_legend_param = list(
    Species = list(
      labels = list(
        expression(italic("C.") ~ "infans"),
        expression(italic("C.") ~ "sp900539255"),
        "Other"
      ),
      at = c("C. infans", "C. sp900539255", "Other"),
      title = "Species"
    )
  )
)

# ---- Draw heatmap with ComplexHeatmap ----
ht <- Heatmap(
  matrix = binary_matrix,
  col = c("0" = "#FFF2CC", "1" = "#990000"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  name = "Presence",
  show_column_names = FALSE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 11),
  column_title = "Genomes",
  top_annotation = ha,
  heatmap_legend_param = list(title = "Presence")
)

# Draw the heatmap
draw(ht)

# ---- Save the heatmap to a file ----
png("heatmap.png", # File name
    width = 8,       # Width in inches
    height = 6,      # Height in inches
    units = "in",    # Unit of measurement
    res = 300)       # Resolution (dots per inch)

# Draw the heatmap object to the file
draw(ht,
     heatmap_legend_side = "right",
     annotation_legend_side = "right")

# Close the graphics device
dev.off()

################################################################################
################################################################################
################################################################################

# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(tibble)
library(grid)
library(RColorBrewer)  # For color gradients

# Set working directory
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')

# Load metadata
df <- read_xlsx("metadata_metabolism_2.xlsx")

# Add species from taxonomy
df <- df %>%
  mutate(
    Species = case_when(
      grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
      grepl("900539255", Taxonomy) ~ "C. sp900539255",
      TRUE ~ "Other"
    )
  )

# Sort genomes by species and type
df <- df %>%
  arrange(Species, Type)

# ---- Build binary matrix ----
binary_matrix <- df %>%
  select(Genome,
         `Sulfur metabolism: thiosulfate => sulfite`,
         `Nitrogen metabolism: nitrous oxide => nitrogen`,
         `CAZy: Polyphenolics`)

# Convert to data frame and set rownames
binary_matrix <- as.data.frame(binary_matrix)
rownames(binary_matrix) <- binary_matrix$Genome
binary_matrix <- binary_matrix[, -1]

# Convert TRUE/FALSE to 1/0
binary_matrix <- binary_matrix %>%
  mutate(across(everything(), as.logical)) %>%
  mutate(across(everything(), as.integer))

# Transpose and assign column names
binary_matrix <- t(binary_matrix)
colnames(binary_matrix) <- df$Genome

# ---- Create annotation table with Completeness ----
annotation_col <- df %>%
  select(Genome, Species, Host, Type, Completeness) %>%  # Add Completeness
  column_to_rownames("Genome") %>%
  as.data.frame()

# ---- Define annotation colors ----
annotation_colors <- list(
  Species = c(
    "C. infans" = "#45818e",
    "C. sp900539255" = "#d9ead3"
  ),
  Host = c(
    "Human" = "#3d85c6",
    "Gorilla" = "#6aa84f"
  ),
  Type = c(
    "MAGs from this study" = "#000000",
    "Other" = "#f3f6f4"
  ),
  Completeness = colorRampPalette(brewer.pal(9, "Blues"))(100)  # Blue gradient
)

# ---- Draw heatmap with larger fonts ----
p <- pheatmap(
  mat = binary_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = c("#FFF2CC", "#990000"),  # Absent → Present
  breaks = c(-0.5, 0.5, 1.5),
  border_color = "grey90",
  show_rownames = TRUE,             
  show_colnames = FALSE,            
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  legend = FALSE,                   
  fontsize = 14,                    # Increased base font size
  fontsize_row = 14,                # Increased row label size
  cellwidth = 12,                   
  cellheight = 20,
  annotation_names_col = TRUE,      # Show annotation titles
  annotation_legend = TRUE          # Show annotation legends
)

# ---- Add custom "Metabolic functions" legend with larger fonts ----
legend_x <- unit(0.85, "npc")
legend_y <- unit(0.85, "npc")

# Present square
grid.rect(x = legend_x, y = legend_y,
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#990000", col = "grey30"))
grid.text("Present", x = unit(0.89, "npc"), y = legend_y,
          just = "left", gp = gpar(fontsize = 12))  # Increased from 10

# Absent square
grid.rect(x = legend_x, y = legend_y - unit(0.04, "npc"),
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#FFF2CC", col = "grey30"))
grid.text("Absent", x = unit(0.89, "npc"), y = legend_y - unit(0.04, "npc"),
          just = "left", gp = gpar(fontsize = 12))  # Increased from 10

# Legend title
grid.text("Metabolic functions", x = legend_x,
          y = legend_y + unit(0.04, "npc"),
          just = "left", 
          gp = gpar(fontface = "bold", fontsize = 14))  # Increased from 11

# Save Dram heatmap plot
ggsave("Dram_heatmap_plot.png", plot = p, width = 20, height = 12, dpi = 300)



################################################################################
################################################################################
################################################################################

# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(tibble)
library(grid)
library(RColorBrewer)

# Set working directory
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')

# Load metadata
df <- read_xlsx("metadata_metabolism_2.xlsx")

# Add species from taxonomy
df <- df %>%
  mutate(
    Species = case_when(
      grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
      grepl("900539255", Taxonomy) ~ "C. sp900539255",
      TRUE ~ "Other"
    )
  ) %>%
  # Create completeness bins
  mutate(
    Completeness = cut(Completeness,
                           breaks = c(50, 60, 70, 80, 90, 100),
                           labels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"),
                           include.lowest = TRUE)
  )

# Sort genomes by species and type
df <- df %>%
  arrange(Species, Type)

# ---- Build binary matrix ----
binary_matrix <- df %>%
  select(Genome,
         `Sulfur metabolism: thiosulfate => sulfite`,
         `Nitrogen metabolism: nitrous oxide => nitrogen`,
         `CAZy: Polyphenolics`)

# Convert to data frame and set rownames
binary_matrix <- as.data.frame(binary_matrix)
rownames(binary_matrix) <- binary_matrix$Genome
binary_matrix <- binary_matrix[, -1]

# Convert TRUE/FALSE to 1/0
binary_matrix <- binary_matrix %>%
  mutate(across(everything(), as.logical)) %>%
  mutate(across(everything(), as.integer))

# Transpose and assign column names
binary_matrix <- t(binary_matrix)
colnames(binary_matrix) <- df$Genome

# ---- Create annotation table with new order ----
annotation_col <- df %>%
  select(Genome, Type, Host, Species, Completeness) %>%  # New order
  column_to_rownames("Genome") %>%
  as.data.frame()

# ---- Define annotation colors ----
annotation_colors <- list(
  Type = c(
    "MAGs from this study" = "#000000",
    "Other" = "#f3f6f4"
  ),
  Host = c(
    "Human" = "#3d85c6",
    "Gorilla" = "#6aa84f"
  ),
  Species = c(
    "C. infans" = "#45818e",
    "C. sp900539255" = "#d9ead3"
  ),
  Completeness = c(
    "50-60%" = "#ead1dc",
    "60-70%" = "#d5a6bd",
    "70-80%" = "#c27ba0",
    "80-90%" = "#a64d79",
    "90-100%" = "#741b47"
  )
)

# ---- Draw heatmap ----
p <- pheatmap(
  mat = binary_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = c("#FFF2CC", "#990000"),
  breaks = c(-0.5, 0.5, 1.5),
  border_color = "grey90",
  show_rownames = TRUE,
  show_colnames = FALSE,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  legend = FALSE,
  fontsize = 14,
  fontsize_row = 14,
  cellwidth = 12,
  cellheight = 20,
  annotation_names_col = TRUE,
  annotation_legend = TRUE
)

# ---- Add custom legend ----
legend_x <- unit(0.85, "npc")
legend_y <- unit(0.85, "npc")

# Present square
grid.rect(x = legend_x, y = legend_y,
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#990000", col = "grey30"))
grid.text("Present", x = unit(0.89, "npc"), y = legend_y,
          just = "left", gp = gpar(fontsize = 12))

# Absent square
grid.rect(x = legend_x, y = legend_y - unit(0.04, "npc"),
          width = unit(0.02, "npc"), height = unit(0.02, "npc"),
          gp = gpar(fill = "#FFF2CC", col = "grey30"))
grid.text("Absent", x = unit(0.89, "npc"), y = legend_y - unit(0.04, "npc"),
          just = "left", gp = gpar(fontsize = 12))

# Legend title
grid.text("Metabolic functions", x = legend_x,
          y = legend_y + unit(0.04, "npc"),
          just = "left", 
          gp = gpar(fontface = "bold", fontsize = 14))

# Save plot with custom dimensions
ggsave("Dram_heatmap_plot.png", plot = p, width = 20, height = 12, dpi = 300)



################################################################################
################################################################################
################################################################################

# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(tibble)
library(grid)
library(RColorBrewer)
library(ggplot2)
library(gridExtra)

# Set working directory
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')

# Load metadata
df <- read_xlsx("metadata_metabolism_2.xlsx")

# Add species from taxonomy
df <- df %>%
  mutate(
    Species = case_when(
      grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
      grepl("900539255", Taxonomy) ~ "C. sp900539255",
      TRUE ~ "Other"
    )
  ) %>%
  # Create completeness bins
  mutate(
    Completeness_bin = cut(Completeness,
                           breaks = c(50, 60, 70, 80, 90, 100),
                           labels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"),
                           include.lowest = TRUE)
  )

# Sort genomes by species and type
df <- df %>%
  arrange(Species, Type)

# ---- Build binary matrix ----
binary_matrix <- df %>%
  select(Genome,
         `Sulfur metabolism: thiosulfate => sulfite`,
         `Nitrogen metabolism: nitrous oxide => nitrogen`,
         `CAZy: Polyphenolics`)

# Convert to data frame and set rownames
binary_matrix <- as.data.frame(binary_matrix)
rownames(binary_matrix) <- binary_matrix$Genome
binary_matrix <- binary_matrix[, -1]

# Convert TRUE/FALSE to 1/0
binary_matrix <- binary_matrix %>%
  mutate(across(everything(), as.logical)) %>%
  mutate(across(everything(), as.integer))

# Transpose and assign column names
binary_matrix <- t(binary_matrix)
colnames(binary_matrix) <- df$Genome

# ---- Create annotation table with new order ----
annotation_col <- df %>%
  select(Genome, Type, Host, Species, Completeness_bin) %>%  # New order
  column_to_rownames("Genome") %>%
  as.data.frame()

# ---- Define annotation colors ----
annotation_colors <- list(
  Type = c(
    "MAGs from this study" = "#000000",
    "Other" = "#f3f6f4"
  ),
  Host = c(
    "Human" = "#3d85c6",
    "Gorilla" = "#6aa84f"
  ),
  Species = c(
    "C. infans" = "#45818e",
    "C. sp900539255" = "#d9ead3"
  ),
  Completeness_bin = c(
    "50-60%" = "#ead1dc",
    "60-70%" = "#d5a6bd",
    "70-80%" = "#c27ba0",
    "80-90%" = "#a64d79",
    "90-100%" = "#741b47"
  )
)

# ---- Draw heatmap ----
p <- pheatmap(
  mat = binary_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = c("#FFF2CC", "#990000"),
  breaks = c(-0.5, 0.5, 1.5),
  border_color = "grey90",
  show_rownames = TRUE,
  show_colnames = FALSE,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  legend = FALSE,
  fontsize = 14,
  fontsize_row = 14,
  cellwidth = 12,
  cellheight = 20,
  annotation_names_col = TRUE,
  annotation_legend = TRUE
)

# Save main heatmap plot
ggsave("Dram_heatmap_plot.png", plot = p, width = 20, height = 12, dpi = 300)

# ---- Create separate legend plot ----

# ---- Create separate legend plot ----


# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(tibble)
library(grid)
library(RColorBrewer)
library(ggplot2)

# Set working directory
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')

# Load metadata
df <- read_xlsx("metadata_metabolism_2.xlsx")

# Add species from taxonomy
df <- df %>%
  mutate(
    Species = case_when(
      grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
      grepl("900539255", Taxonomy) ~ "C. sp900539255",
      TRUE ~ "Other"
    )
  ) %>%
  # Create completeness bins
  mutate(
    Completeness_bin = cut(Completeness,
                           breaks = c(50, 60, 70, 80, 90, 100),
                           labels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"),
                           include.lowest = TRUE)
  )

# Sort genomes by species and type
df <- df %>%
  arrange(Species, Type)

# ---- Build binary matrix ----
binary_matrix <- df %>%
  select(Genome,
         `Sulfur metabolism: thiosulfate => sulfite`,
         `Nitrogen metabolism: nitrous oxide => nitrogen`,
         `CAZy: Polyphenolics`)

# Convert to data frame and set rownames
binary_matrix <- as.data.frame(binary_matrix)
rownames(binary_matrix) <- binary_matrix$Genome
binary_matrix <- binary_matrix[, -1]

# Convert TRUE/FALSE to 1/0
binary_matrix <- binary_matrix %>%
  mutate(across(everything(), as.logical)) %>%
  mutate(across(everything(), as.integer))

# Transpose and assign column names
binary_matrix <- t(binary_matrix)
colnames(binary_matrix) <- df$Genome

# ---- Create annotation table with new order ----
annotation_col <- df %>%
  select(Genome, Type, Host, Species, Completeness_bin) %>%  # New order
  column_to_rownames("Genome") %>%
  as.data.frame()

# ---- Define annotation colors ----
annotation_colors <- list(
  Type = c(
    "MAGs from this study" = "#000000",
    "Other" = "#f3f6f4"
  ),
  Host = c(
    "Human" = "#3d85c6",
    "Gorilla" = "#6aa84f"
  ),
  Species = c(
    "C. infans" = "#45818e",
    "C. sp900539255" = "#d9ead3"
  ),
  Completeness_bin = c(
    "50-60%" = "#ead1dc",
    "60-70%" = "#d5a6bd",
    "70-80%" = "#c27ba0",
    "80-90%" = "#a64d79",
    "90-100%" = "#741b47"
  )
)

# ---- Draw heatmap ----
p <- pheatmap(
  mat = binary_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = c("#FFF2CC", "#990000"),
  breaks = c(-0.5, 0.5, 1.5),
  border_color = "grey90",
  show_rownames = TRUE,
  show_colnames = FALSE,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  legend = FALSE,
  fontsize = 14,
  fontsize_row = 14,
  cellwidth = 12,
  cellheight = 20,
  annotation_names_col = TRUE,
  annotation_legend = TRUE
)

# Save main heatmap plot
ggsave("Dram_heatmap_plot.png", plot = p, width = 20, height = 12, dpi = 300)

# ---- Create separate legend plot ----
# Create data frame for legend
legend_data <- data.frame(
  Status = c("Present", "Absent"),
  Color = c("#990000", "#FFF2CC"),
  y = c(2, 1)  # Position in plot
)

# Create legend plot
legend_plot <- ggplot(legend_data, aes(x = 1, y = y)) +
  geom_tile(aes(fill = Color), width = 0.2, height = 0.8, color = "grey30") +
  geom_text(aes(x = 1.15, y = y, label = Status), 
            hjust = 0, size = 5, inherit.aes = FALSE) +
  scale_fill_identity() +
  labs(title = "Metabolic functions") +
  theme_void() +
  theme(
    plot.title = element_text(
      size = 16, 
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 15)
    ) +
      coord_cartesian(xlim = c(0.8, 1.8), ylim = c(0.5, 2.5)) +
      theme(plot.margin = margin(20, 20, 20, 20))
    
    # Save legend plot
    ggsave("Metabolic_legend.png", plot = legend_plot, 
           width = 3, height = 3, dpi = 300)
    
    
    
    
    
    
  ###############################################################################################
    #############################################################################################
    #############################################################################################
    ### STATS
    
    
    # Load required packages
    library(readxl)
    library(dplyr)
    library(tidyr)
    library(pheatmap)
    library(tibble)
    library(grid)
    library(RColorBrewer)
    library(ggplot2)
    library(gridExtra)
    
    # Set working directory
    setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')
    
    # Load metadata
    df <- read_xlsx("metadata_metabolism_2.xlsx")
    
    # Add species from taxonomy
    df <- df %>%
      mutate(
        Species = case_when(
          grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
          grepl("900539255", Taxonomy) ~ "C. sp900539255",
          TRUE ~ "Other"
        )
      ) %>%
      # Create completeness bins
      mutate(
        Completeness_bin = cut(Completeness,
                               breaks = c(50, 60, 70, 80, 90, 100),
                               labels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"),
                               include.lowest = TRUE)
      )
    
    # Sort genomes by species and type
    df <- df %>%
      arrange(Species, Type)
    
    # ---- Build binary matrix ----
    binary_matrix <- df %>%
      select(Genome,
             `Sulfur metabolism: thiosulfate => sulfite`,
             `Nitrogen metabolism: nitrous oxide => nitrogen`,
             `CAZy: Polyphenolics`)
    
    # Convert to data frame and set rownames
    binary_matrix <- as.data.frame(binary_matrix)
    rownames(binary_matrix) <- binary_matrix$Genome
    binary_matrix <- binary_matrix[, -1]
    
    # Convert TRUE/FALSE to 1/0
    binary_matrix <- binary_matrix %>%
      mutate(across(everything(), as.logical)) %>%
      mutate(across(everything(), as.integer))
    
    # Transpose and assign column names
    binary_matrix <- t(binary_matrix)
    colnames(binary_matrix) <- df$Genome
    
    # ---- Create annotation table with new order ----
    annotation_col <- df %>%
      select(Genome, Type, Host, Species, Completeness_bin) %>%  # New order
      column_to_rownames("Genome") %>%
      as.data.frame()
    
    # ---- Define annotation colors ----
    annotation_colors <- list(
      Type = c(
        "MAGs from this study" = "#000000",
        "Other" = "#f3f6f4"
      ),
      Host = c(
        "Human" = "#3d85c6",
        "Gorilla" = "#6aa84f"
      ),
      Species = c(
        "C. infans" = "#45818e",
        "C. sp900539255" = "#d9ead3"
      ),
      Completeness_bin = c(
        "50-60%" = "#ead1dc",
        "60-70%" = "#d5a6bd",
        "70-80%" = "#c27ba0",
        "80-90%" = "#a64d79",
        "90-100%" = "#741b47"
      )
    )
    
    # ---- Draw heatmap ----
    p <- pheatmap(
      mat = binary_matrix,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      color = c("#FFF2CC", "#990000"),
      breaks = c(-0.5, 0.5, 1.5),
      border_color = "grey90",
      show_rownames = TRUE,
      show_colnames = FALSE,
      annotation_col = annotation_col,
      annotation_colors = annotation_colors,
      legend = FALSE,
      fontsize = 14,
      fontsize_row = 14,
      cellwidth = 12,
      cellheight = 20,
      annotation_names_col = TRUE,
      annotation_legend = TRUE
    )
    
    # Save main heatmap plot
    ggsave("Dram_heatmap_plot.png", plot = p, width = 20, height = 12, dpi = 300)
    
    # ---- Fisher's Exact Test for different Campylobacter species functions ----
    
    # Filter for the two species of interest
    df_filtered_species <- df %>%
      filter(Species %in% c("C. infans", "C. sp900539255"))
    
    # Recreate binary matrix for only the two species, ensuring columns are in the same order as df_filtered_species
    binary_matrix_species <- df_filtered_species %>%
      select(Genome,
             `Sulfur metabolism: thiosulfate => sulfite`,
             `Nitrogen metabolism: nitrous oxide => nitrogen`,
             `CAZy: Polyphenolics`) %>%
      column_to_rownames("Genome") %>%
      mutate(across(everything(), as.logical)) %>%
      mutate(across(everything(), as.integer)) %>%
      t()
    
    # Ensure column names of binary_matrix_species match row names of df_filtered_species
    colnames(binary_matrix_species) <- df_filtered_species$Genome
    
    # Get the species information for the genomes in the filtered matrix
    species_info <- df_filtered_species %>%
      select(Genome, Species) %>%
      column_to_rownames("Genome")
    
    # Initialize a data frame to store results
    fisher_results <- data.frame(
      Function = character(),
      "C. infans_Present" = integer(),
      "C. infans_Absent" = integer(),
      "C. sp900539255_Present" = integer(),
      "C. sp900539255_Absent" = integer(),
      P_value = numeric(),
      stringsAsFactors = FALSE
    )
    
    # Loop through each functional category and perform Fisher's exact test
    for (i in 1:nrow(binary_matrix_species)) {
      function_name <- rownames(binary_matrix_species)[i]
      
      # Extract presence/absence for the current function
      function_presence <- binary_matrix_species[i, ]
      
      # Combine with species information
      combined_data <- data.frame(
        Genome = names(function_presence),
        Species = species_info[names(function_presence), "Species"],
        Presence = function_presence
      )
      
      # Create a contingency table
      contingency_table <- combined_data %>%
        group_by(Species, Presence) %>%
        summarise(Count = n(), .groups = 'drop') %>%
        pivot_wider(names_from = Presence, values_from = Count, values_fill = 0) %>%
        column_to_rownames("Species")
      
      # Ensure both 0 (absent) and 1 (present) columns exist, even if counts are zero
      if (!"0" %in% colnames(contingency_table)) contingency_table$"0" <- 0
      if (!"1" %in% colnames(contingency_table)) contingency_table$"1" <- 0
      
      # Reorder columns for consistency
      contingency_table <- contingency_table %>% select("1", "0")
      
      # Perform Fisher's exact test
      if (nrow(contingency_table) == 2 && all(c("C. infans", "C. sp900539255") %in% rownames(contingency_table))) {
        test_result <- fisher.test(contingency_table)
        p_value <- test_result$p.value
        
        # Store results
        fisher_results <- fisher_results %>%
          add_row(
            Function = function_name,
            "C. infans_Present" = contingency_table["C. infans", "1"],
            "C. infans_Absent" = contingency_table["C. infans", "0"],
            "C. sp900539255_Present" = contingency_table["C. sp900539255", "1"],
            "C. sp900539255_Absent" = contingency_table["C. sp900539255", "0"],
            P_value = p_value
          )
      } else {
        # Handle cases where one of the species might be missing for a function
        # This could happen if, for example, all genomes of C. infans for a function
        # are absent, and thus the row for C. infans (Presence = 0) might not appear.
        # Or, if there's only one species left after filtering for some reason.
        warning(paste("Skipping Fisher's test for function '", function_name, "' due to insufficient data for both species.", sep=""))
      }
    }
    
    # Print the results
    print(fisher_results)
    
    # Optionally, save the results to a CSV file
    write.csv(fisher_results, "fisher_exact_test_results.csv", row.names = FALSE)
    
    
    ######### STATS ################
    
    # ... (previous code remains the same) ...
    
    # Initialize a data frame to store results
    fisher_results <- tibble(
      Function = character(),
      `C. infans_Present` = integer(),
      `C. infans_Absent` = integer(),
      `C. sp900539255_Present` = integer(),
      `C. sp900539255_Absent` = integer(),
      P_value = numeric()
    )
    
    # Loop through each functional category and perform Fisher's exact test
    for (i in 1:nrow(binary_matrix_species)) {
      function_name <- rownames(binary_matrix_species)[i]
      
      # Extract presence/absence for the current function
      function_presence <- binary_matrix_species[i, ]
      
      # Combine with species information
      combined_data <- data.frame(
        Genome = names(function_presence),
        Species = species_info[names(function_presence), "Species"],
        Presence = function_presence
      )
      
      # Create a contingency table
      contingency_table <- combined_data %>%
        group_by(Species, Presence) %>%
        summarise(Count = n(), .groups = 'drop') %>%
        pivot_wider(names_from = Presence, values_from = Count, values_fill = 0) %>%
        column_to_rownames("Species")
      
      # Ensure both 0 (absent) and 1 (present) columns exist, even if counts are zero
      if (!"0" %in% colnames(contingency_table)) contingency_table$"0" <- 0
      if (!"1" %in% colnames(contingency_table)) contingency_table$"1" <- 0
      
      # Reorder columns for consistency
      contingency_table <- contingency_table %>% select("1", "0")
      
      # Perform Fisher's exact test
      if (nrow(contingency_table) == 2 && all(c("C. infans", "C. sp900539255") %in% rownames(contingency_table))) {
        test_result <- fisher.test(contingency_table)
        p_value <- test_result$p.value
        
        # Store results
        fisher_results <- fisher_results %>%
          add_row(
            Function = function_name,
            `C. infans_Present` = contingency_table["C. infans", "1"],
            `C. infans_Absent` = contingency_table["C. infans", "0"],
            `C. sp900539255_Present` = contingency_table["C. sp900539255", "1"],
            `C. sp900539255_Absent` = contingency_table["C. sp900539255", "0"],
            P_value = p_value
          )
        # Print results for the current function as we go
        cat("\n--- Results for Function: ", function_name, " ---\n")
        print(tail(fisher_results, 1)) # Print the last added row
      } else {
        # Handle cases where one of the species might be missing for a function
        warning(paste("Skipping Fisher's test for function '", function_name, "' due to insufficient data for both species.", sep=""))
      }
    }
    
    # Print the final results table
    cat("\n\n--- Final Fisher's Exact Test Results ---\n")
    print(fisher_results)
    
    # Optionally, save the results to a CSV file
    write.csv(fisher_results, "fisher_exact_test_results.csv", row.names = FALSE)
    
    ######### PLOT LEGEND ########
    
    # Load required packages (assuming these are already loaded from your main script)
    library(ggplot2)
    library(dplyr) # For tibble, though data.frame works fine here
    
    # ---- Create separate legend plot ----
    # Create data frame for legend
    legend_data <- data.frame(
      Status = c("Present", "Absent"),
      Color = c("#990000", "#FFF2CC"),
      y = c(2, 1)  # Position in plot
    )
    
    # Create legend plot
    legend_plot <- ggplot(legend_data, aes(x = 1, y = y)) +
      geom_tile(aes(fill = Color), width = 0.2, height = 0.8, color = "grey30") +
      geom_text(aes(x = 1.15, y = y, label = Status),
                hjust = 0, size = 5) + # Removed inherit.aes = FALSE as it's not needed here and can cause issues
      scale_fill_identity() +
      labs(title = "Metabolic functions") +
      theme_void() +
      theme(
        plot.title = element_text(
          size = 16,
          face = "bold",
          hjust = 0.5,
          margin = margin(b = 15)
        )
      ) +
      # These were misplaced inside theme(). They should be added directly to the ggplot object.
      coord_cartesian(xlim = c(0.8, 1.8), ylim = c(0.5, 2.5)) +
      theme(plot.margin = margin(20, 20, 20, 20))
    
    # Save legend plot (This was also misplaced inside theme(). It should be a separate call.)
    ggsave("Metabolic_legend.png", plot = legend_plot,
           width = 3, height = 3, dpi = 300)
    
    print(legend_plot) # Print the plot to the console/viewer
    
    
    
    
    
    
    
    
    ################## BRAND NEW - 28/01/2026 ##############################
    
    # Load required packages
    library(readxl)
    library(dplyr)
    library(tidyr)
    library(pheatmap)
    library(tibble)
    library(grid)
    library(stringr)
    
    # Set working directory
    # setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900')
    
    # ==============================================================================
    # 1. Data Preparation
    # ==============================================================================
    # (Assuming df_main_data is already loaded or read here)
    # For the sake of the script, ensure your data processing is exactly as before:
    df_main_data <- read_xlsx("metadata_metabolism_2.xlsx")
    colnames(df_main_data) <- make.names(colnames(df_main_data))
    
    df_main_data <- df_main_data %>%
      mutate(
        Species = case_when(
          grepl("infans", Taxonomy, ignore.case = TRUE) ~ "C. infans",
          grepl("900539255", Taxonomy) ~ "C. sp900539255",
          TRUE ~ "Other"
        ),
        Completeness = cut(Completeness,
                           breaks = c(50, 60, 70, 80, 90, 100),
                           labels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"),
                           include.lowest = TRUE),
        Genome.source = if_else(Type == "Other", "Publicly available", Type)
      ) %>%
      arrange(Species, Genome.source)
    
    # Matrix setup
    selected_functions_clean <- make.names(c(
      "Sulphur metabolism: thiosulphate => sulphite",
      "Nitrogen metabolism: nitrous oxide => nitrogen",
      "CAZy: Polyphenolics"
    ))
    
    binary_matrix <- df_main_data %>%
      select(Genome, all_of(selected_functions_clean)) %>%
      column_to_rownames("Genome") %>%
      mutate(across(everything(), ~as.integer(as.logical(.)))) %>%
      t()
    
    rownames(binary_matrix) <- c(
      "Sulphur metabolism\nthiosulphate => sulphite",
      "Nitrogen metabolism\nnitrous oxide => nitrogen",
      "CAZy:\nPolyphenolics"
    )
    
    annotation_col <- df_main_data %>%
      select(Genome, Genome.source, Host, Species, Completeness) %>%
      rename("Genome source" = Genome.source) %>%
      column_to_rownames("Genome")
    
    annotation_colors <- list(
      "Genome source" = c("MAGs from this study" = "#000000", "Publicly available" = "#f3f6f4", "Undefined" = "#D3D3D3"),
      "Host" = c("Human" = "#3d85c6", "Gorilla" = "#6aa84f"),
      "Species" = c("C. infans" = "#45818e", "C. sp900539255" = "#d9ead3", "Other" = "#cccccc"),
      "Completeness" = c("50-60%" = "#ead1dc", "60-70%" = "#d5a6bd", "70-80%" = "#c27ba0", "80-90%" = "#a64d79", "90-100%" = "#741b47"),
      "Metabolic functions" = c("Present" = "#990000", "Absent" = "#FFF2CC")
    )
    
    # ==============================================================================
    # 2. Updated Legend Function
    # ==============================================================================
    draw_block <- function(title, colors, start_y_npc) {
      # Text horizontal start
      text_x <- unit(0.05, "npc")
      
      # Draw Title
      grid.text(title, x = text_x, y = unit(start_y_npc, "npc"), 
                just = c("left", "top"), gp = gpar(fontface = "bold", fontsize = 12))
      
      y_step <- 0.03 # Move down in npc units
      current_y <- start_y_npc - 0.04
      
      for (i in seq_along(colors)) {
        label_text <- names(colors)[i]
        
        # Draw Color Box
        grid.rect(x = text_x, y = unit(current_y, "npc"), 
                  width = unit(0.12, "in"), height = unit(0.12, "in"), 
                  just = c("left", "center"), gp = gpar(fill = colors[i], col = "black"))
        
        # Label Start (offset from box)
        label_x <- text_x + unit(0.18, "in")
        
        if (label_text == "C. sp900539255") {
          grid.text("C.", x = label_x, y = unit(current_y, "npc"), just = c("left", "center"), 
                    gp = gpar(fontsize = 10, fontface = "italic"))
          grid.text(" sp900539255", x = label_x + unit(0.12, "in"), y = unit(current_y, "npc"), 
                    just = c("left", "center"), gp = gpar(fontsize = 10, fontface = "plain"))
        } else if (label_text == "C. infans") {
          grid.text(label_text, x = label_x, y = unit(current_y, "npc"), just = c("left", "center"), 
                    gp = gpar(fontsize = 10, fontface = "italic"))
        } else {
          grid.text(label_text, x = label_x, y = unit(current_y, "npc"), just = c("left", "center"), 
                    gp = gpar(fontsize = 10, fontface = "plain"))
        }
        current_y <- current_y - y_step
      }
      return(current_y - 0.02) # Return next start position in npc
    }
    
    # ==============================================================================
    # 3. Drawing the Final Output
    # ==============================================================================
    pdf("Unified_DRAM_Heatmap_v2.pdf", width = 16, height = 10)
    
    # Create the pheatmap object (silent = TRUE is vital)
    ph <- pheatmap(
      mat = as.matrix(binary_matrix),
      cluster_rows = FALSE, cluster_cols = FALSE,
      color = c("#FFF2CC", "#990000"),
      breaks = c(-0.5, 0.5, 1.5),
      border_color = "white",
      annotation_col = annotation_col,
      annotation_colors = annotation_colors,
      show_colnames = FALSE,
      legend = FALSE, 
      annotation_legend = FALSE, 
      fontsize_row = 10, cellheight = 30, cellwidth = 12,
      silent = TRUE
    )
    
    grid.newpage()
    
    # Define Viewports
    # Heatmap: Takes up 80% width, Legends: 20% width
    vp_heatmap <- viewport(x = 0, y = 0.5, width = 0.8, height = 1, just = c("left", "center"))
    vp_legends <- viewport(x = 0.8, y = 0.5, width = 0.2, height = 1, just = c("left", "center"))
    
    # Draw Heatmap
    pushViewport(vp_heatmap)
    grid.draw(ph$gtable)
    popViewport()
    
    # Draw Legends
    pushViewport(vp_legends)
    cur_y <- 0.9  # Start near the top (90% height)
    for(group in names(annotation_colors)) {
      cur_y <- draw_block(group, annotation_colors[[group]], cur_y)
    }
    popViewport()
    
    dev.off()
    
    
    
    