# -----------------------------------------------------------------------------
# R Script: read_count_analysis_and_plot.R
# Purpose: Loads, cleans, merges, normalizes read count data for two species
#          using a concatenated index, determines co-infection status (using
#          >= 10 reads cutoff), and generates two jittered boxplots to visualize
#          the abundance of each Campylobacter species, colored by clinical group,
#          within clinical and non-clinical groups.
#          Includes statistical comparison and highlights a specific sample (ug347).
#
# Input Files:
#   1. read_counts_conc_sp900.tsv: Contains mapped read counts for
#      Campylobacter sp. 900539255 from concatenated index.
#   2. read_counts_conc_C_infans.tsv: Contains mapped read counts for
#      Campylobacter infans from concatenated index.
#   3. library_sizes_combined.tsv: Contains total library sizes for each sample.
#   4. orion_mapping_file.txt: Contains metadata, including sample IDs and
#      group information.
#
# Output:
#   - A PNG image file: campylobacter_sp900_conc_abundance.png
#   - A PNG image file: campylobacter_infans_conc_abundance.png
#
# Dependencies:
#   - Tidyverse (dplyr, ggplot2, readr, stringr, etc.)
#   - ggpubr (for stat_compare_means)
# -----------------------------------------------------------------------------

# ===== LOAD PACKAGES =====
library(tidyverse)
library(ggpubr)

# ===== SET WORKING DIRECTORY =====
# It's good practice to set the working directory to where your data files are located.
# Based on your input, your current working directory should be:
setwd("/Users/valter/Downloads/R_read_counts/Concatenated_index")
cat("Working directory assumed to be set correctly or data files are in the current directory.\n")

# Define genome lengths for normalization (in bp) for both species
# These values are for the concatenated MAGs used as index.
GENOME_LENGTH_SP900 <- 10780284 # Updated Genome length for Campylobacter sp. 900539255
GENOME_LENGTH_INFANS <- 10262570 # Updated Genome length for Campylobacter infans

# 1. Load Mapped Read Counts for Campylobacter sp. 900539255 (concatenated index)
mapped_reads_sp900 <- read_tsv("read_counts_conc_sp900.tsv", # Updated input file
                               col_names = c("sample", "mapped_reads_sp900"),
                               col_types = cols(sample = col_character(), mapped_reads_sp900 = col_double()))

cat("Loaded Campylobacter sp. 900539255 mapped read counts (concatenated index). Number of samples:", nrow(mapped_reads_sp900), "\n")

# Clean sample names - Use str_extract to get only the 'ugXXX' part for consistent joining
mapped_reads_sp900_clean <- mapped_reads_sp900 %>%
  mutate(Sample = str_extract(sample, "ug[0-9]+")) %>% # Extract ugXXX directly
  select(Sample, mapped_reads_sp900) # Keep only the new Sample column and mapped reads

# 2. Load Mapped Read Counts for Campylobacter infans (concatenated index)
mapped_reads_infans <- read_tsv("read_counts_conc_C_infans.tsv", # Updated input file
                                col_names = c("sample", "mapped_reads_infans"),
                                col_types = cols(sample = col_character(), mapped_reads_infans = col_double()))

cat("Loaded Campylobacter infans mapped read counts (concatenated index). Number of samples:", nrow(mapped_reads_infans), "\n")

# Clean sample names - Use str_extract to get only the 'ugXXX' part for consistent joining
mapped_reads_infans_clean <- mapped_reads_infans %>%
  mutate(Sample = str_extract(sample, "ug[0-9]+")) %>% # Extract ugXXX directly
  select(Sample, mapped_reads_infans) # Keep only the new Sample column and mapped reads

# 3. Load Total Library Sizes (from the bash script output)
total_lib_sizes_raw <- read_tsv("library_sizes_combined.tsv",
                                col_types = cols(
                                  sample = col_character(),
                                  library_size = col_double(),
                                  source = col_character()
                                ))

cat("Loaded combined library sizes (raw). Number of entries:", nrow(total_lib_sizes_raw), "\n")

# Clean and prepare total_lib_sizes for merging
total_lib_sizes_clean <- total_lib_sizes_raw %>%
  filter(source == "hostFilt_fastq") %>%
  rename(Sample = sample) %>%
  mutate(Sample = str_replace(Sample, "^\\./", "")) %>% # Keep this for library_sizes_combined.tsv
  select(Sample, library_size)

cat("Cleaned total library sizes (filtered for 'hostFilt_fastq' source). Number of samples:", nrow(total_lib_sizes_clean), "\n")

# 4. Load Metadata with Group Information
metadata_raw <- read_tsv("orion_mapping_file.txt")

cat("Loaded metadata (raw). Number of rows:", nrow(metadata_raw), "\n")

# Clean metadata
metadata_clean <- metadata_raw %>%
  mutate(Sample = str_extract(File, "ug[0-9]+")) %>%
  select(Sample, Group)

cat("Loaded and cleaned metadata. Number of samples:", nrow(metadata_clean), "\n")

# --- DEBUGGING: Print sample names before merge ---
cat("\n--- DEBUGGING SAMPLE NAMES BEFORE MERGE ---\n")
cat("Sample names in mapped_reads_sp900_clean (first 6):\n")
print(head(mapped_reads_sp900_clean$Sample))
cat("Sample names in mapped_reads_infans_clean (first 6):\n")
print(head(mapped_reads_infans_clean$Sample))
cat("Sample names in total_lib_sizes_clean (first 6):\n")
print(head(total_lib_sizes_clean$Sample))
cat("Sample names in metadata_clean (first 6):\n")
print(head(metadata_clean$Sample))
cat("--- END DEBUGGING ---\n")

# ===== MERGE ALL DATA =====
# Start by merging the two species' mapped read counts
combined_mapped_reads <- mapped_reads_sp900_clean %>%
  full_join(mapped_reads_infans_clean, by = "Sample") %>%
  # Replace NA mapped counts with 0 for samples where one species wasn't found
  mutate(across(starts_with("mapped_reads_"), ~replace_na(., 0)))

cat("Merged mapped reads for both species. Number of samples:", nrow(combined_mapped_reads), "\n")

# Now merge with library sizes and metadata
plot_data <- combined_mapped_reads %>%
  left_join(total_lib_sizes_clean, by = "Sample") %>%
  left_join(metadata_clean, by = "Sample")

cat("Merged all data. Number of rows:", nrow(plot_data), "\n")
cat("Preview of merged data (first 6 rows):\n")
print(head(plot_data))

# --- IMPORTANT: Check for missing data AFTER merge ---
cat("\nRows with missing library size or group after merge:\n")
missing_data_summary <- plot_data %>%
  filter(is.na(library_size) | is.na(Group))
print(missing_data_summary)

if (nrow(missing_data_summary) > 0) {
  stop("ERROR: Mismatched sample IDs or missing data after merge. Cannot proceed with analysis. Please check your input files' sample naming conventions and ensure all samples have corresponding library sizes and group information.")
}

# ===== CALCULATE NORMALIZED ABUNDANCE FOR BOTH SPECIES =====
# Using their respective genome lengths
plot_data <- plot_data %>%
  mutate(
    Normalized_Abundance_sp900 = (mapped_reads_sp900 * 1e9) / (library_size * GENOME_LENGTH_SP900),
    Normalized_Abundance_infans = (mapped_reads_infans * 1e9) / (library_size * GENOME_LENGTH_INFANS)
  )

cat("\nSummary of Normalized Abundance values for sp900:\n")
summary(plot_data$Normalized_Abundance_sp900)
cat("\nSummary of Normalized Abundance values for infans:\n")
summary(plot_data$Normalized_Abundance_infans)

# Reorder group levels for consistent plotting.
plot_data$Group <- factor(plot_data$Group, levels = c("H-clin", "H-nonclin"))

# ===== DETERMINE CO-INFECTION STATUS (using raw reads cutoff) =====
# Define a threshold for presence based on raw reads.
PRESENCE_THRESHOLD_READS <- 10 # Set cutoff to 10 reads

plot_data <- plot_data %>%
  mutate(
    # Now checking against raw mapped_reads for presence using the new threshold
    is_sp900_present = mapped_reads_sp900 >= PRESENCE_THRESHOLD_READS,
    is_infans_present = mapped_reads_infans >= PRESENCE_THRESHOLD_READS,
    Co_infection_Status = case_when(
      is_sp900_present & is_infans_present ~ "Co-infected",
      is_sp900_present & !is_infans_present ~ "C. sp. 900539255 Only",
      !is_sp900_present & is_infans_present ~ "C. infans Only",
      TRUE ~ "Neither Species" # Default for when neither is present
    )
  )

# Convert Co_infection_Status to a factor with desired order for plotting
plot_data$Co_infection_Status <- factor(plot_data$Co_infection_Status,
                                        levels = c("Neither Species",
                                                   "C. sp. 900539255 Only",
                                                   "C. infans Only",
                                                   "Co-infected"))

cat("\nDistribution of Co-infection Status (with >= 10 reads cutoff):\n")
print(table(plot_data$Co_infection_Status, plot_data$Group))

# Add pseudo-count for log transformation for each species' abundance
plot_data <- plot_data %>%
  mutate(
    Plot_Value_sp900 = Normalized_Abundance_sp900 + 1,
    Plot_Value_infans = Normalized_Abundance_infans + 1
  )

# Define a consistent color palette for clinical groups (for boxplot fill and jitter color)
group_colors_fill <- c("H-clin" = "#3d85c6", "H-nonclin" = "#9fc5e8")
group_colors_jitter <- c("H-clin" = "#1c4b82", "H-nonclin" = "#5b8cbd")

# Define color palette for co-infection status (for legend, if needed, or other uses)
coinfection_colors <- c("Neither Species" = "#f7f7f7", # Light gray
                        "C. sp. 900539255 Only" = "#d9ead3", # Light green
                        "C. infans Only" = "#45818e",      # Teal
                        "Co-infected" = "darkred")         # Dark red

# Calculate dynamic Y-position for p-value labels for each plot
# For C. sp. 900539255 plot
if (all(is.na(plot_data$Plot_Value_sp900)) || all(!is.finite(plot_data$Plot_Value_sp900))) {
  label_y_position_sp900 <- 10 # Fallback
  warning("All Plot_Value_sp900 are NA or Inf. Using fallback label position. Check normalization results.")
} else {
  max_val_for_label_sp900 <- max(plot_data$Plot_Value_sp900, na.rm = TRUE)
  label_y_position_sp900 <- log10(max_val_for_label_sp900 * 1.5)
  cat("Label Y position for C. sp. 900539255 plot set to:", label_y_position_sp900, "\n")
}

# For C. infans plot
if (all(is.na(plot_data$Plot_Value_infans)) || all(!is.finite(plot_data$Plot_Value_infans))) {
  label_y_position_infans <- 10 # Fallback
  warning("All Plot_Value_infans are NA or Inf. Using fallback label position. Check normalization results.")
} else {
  max_val_for_label_infans <- max(plot_data$Plot_Value_infans, na.rm = TRUE)
  label_y_position_infans <- log10(max_val_for_label_infans * 1.5)
  cat("Label Y position for C. infans plot set to:", label_y_position_infans, "\n")
}


# ===== CREATE ABUNDANCE PLOT FOR Campylobacter sp. 900539255 (Concatenated Index) =====
# This plot shows the abundance of C. sp. 900539255, colored by clinical group.
plot_sp900_abundance_conc <- ggplot(plot_data, aes(x = Group, y = Plot_Value_sp900)) +
  geom_boxplot(
    aes(fill = Group),       # Fill by clinical Group
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    aes(color = Group),       # Color by clinical Group
    width = 0.15,
    size = 7,
    alpha = 0.7
  ) +
  # Highlight specific sample ug347
  geom_point(
    data = plot_data %>% filter(Sample == "ug347"),
    aes(x = Group, y = Plot_Value_sp900),
    color = "red",
    size = 7,
    shape = 19,
    alpha = 0.7
  ) +
  # Add statistical comparison (Wilcoxon rank-sum test)
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("H-clin", "H-nonclin")),
    label = "p.format",
    label.y = label_y_position_sp900, # Use dynamic y-position for this plot
    size = 6,
    bracket.size = 0.8,
    tip.length = 0.02
  ) +
  scale_y_log10(
    breaks = c(1, 10, 100, 1000, 10000, 100000), # Explicit breaks as in original single-species plots
    labels = c("0", "10", "100", "1,000", "10,000", "100,000"), # Explicit labels
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  scale_fill_manual(values = group_colors_fill) +   # Use group colors for fill
  scale_color_manual(values = group_colors_jitter) + # Use group colors for jitter
  scale_x_discrete(labels = c("H-clin", "H-nonclin")) +
  labs(
    y = expression("Log"[10]*" (Normalized Reads for "*italic("C. sp. 900539255")*" MAG)"),
    x = NULL,
    title = "Abundance of C. sp. 900539255 (Concatenated Index)" # Updated title for clarity
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.title.y = element_text(face = "bold", size = 20, margin = margin(r = 15, l = 10)),
    axis.text.x = element_text(face = "bold", size = 18, color = "black"),
    axis.text.y = element_text(color = "black", size = 18),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 30),
    legend.position = "none", # Hide legend as groups are on the x-axis
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 10))
  )

# ===== CREATE ABUNDANCE PLOT FOR Campylobacter infans (Concatenated Index) =====
# This plot shows the abundance of C. infans, colored by clinical group.
plot_infans_abundance_conc <- ggplot(plot_data, aes(x = Group, y = Plot_Value_infans)) +
  geom_boxplot(
    aes(fill = Group),       # Fill by clinical Group
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    aes(color = Group),       # Color by clinical Group
    width = 0.15,
    size = 7,
    alpha = 0.7
  ) +
  # Highlight specific sample ug347
  geom_point(
    data = plot_data %>% filter(Sample == "ug347"),
    aes(x = Group, y = Plot_Value_infans),
    color = "red",
    size = 7,
    shape = 19,
    alpha = 0.7
  ) +
  # Add statistical comparison (Wilcoxon rank-sum test)
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("H-clin", "H-nonclin")),
    label = "p.format",
    label.y = label_y_position_infans, # Use dynamic y-position for this plot
    size = 6,
    bracket.size = 0.8,
    tip.length = 0.02
  ) +
  scale_y_log10(
    breaks = c(1, 10, 100, 1000, 10000, 100000), # Explicit breaks as in original single-species plots
    labels = c("0", "10", "100", "1,000", "10,000", "100,000"), # Explicit labels
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  scale_fill_manual(values = group_colors_fill) +   # Use group colors for fill
  scale_color_manual(values = group_colors_jitter) + # Use group colors for jitter
  scale_x_discrete(labels = c("H-clin", "H-nonclin")) +
  labs(
    y = expression("Log"[10]*" (Normalized Reads for "*italic("C. infans")*" MAG)"),
    x = NULL,
    title = "Abundance of C. infans (Concatenated Index)" # Updated title for clarity
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.title.y = element_text(face = "bold", size = 20, margin = margin(r = 15, l = 10)),
    axis.text.x = element_text(face = "bold", size = 18, color = "black"),
    axis.text.y = element_text(color = "black", size = 18),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 30),
    legend.position = "none", # Hide legend as groups are on the x-axis
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 10))
  )

# ===== DISPLAY AND SAVE PLOTS =====
print(plot_sp900_abundance_conc)
ggsave("campylobacter_sp900_conc_abundance.png", # Updated output filename
       plot = plot_sp900_abundance_conc,
       width = 10, height = 8, units = "in", dpi = 300)

print(plot_infans_abundance_conc)
ggsave("campylobacter_infans_conc_abundance.png", # Updated output filename
       plot = plot_infans_abundance_conc,
       width = 10, height = 8, units = "in", dpi = 300)

cat("✅ Co-infection abundance plots (concatenated index) saved successfully!\n")



################## IMPROVING Y - LABES #########################################
################################################################################
################################################################################

# -----------------------------------------------------------------------------
# R Script: read_count_analysis_and_plot.R
# Purpose: Loads, cleans, merges, normalizes read count data for two species
#          using a concatenated index, determines co-infection status (using
#          >= 0 reads cutoff), and generates two jittered boxplots to visualize
#          the abundance of each Campylobacter species, colored by clinical group,
#          within clinical and non-clinical groups.
#          Includes statistical comparison and highlights a specific sample (ug347).
#
# Input Files:
#   1. read_counts_conc_sp900.tsv: Contains mapped read counts for
#      Campylobacter sp. 900539255 from concatenated index.
#   2. read_counts_conc_C_infans.tsv: Contains mapped read counts for
#      Campylobacter infans from concatenated index.
#   3. library_sizes_combined.tsv: Contains total library sizes for each sample.
#   4. orion_mapping_file.txt: Contains metadata, including sample IDs and
#      group information.
#
# Output:
#   - A PNG image file: campylobacter_sp900_conc_abundance.png
#   - A PNG image file: campylobacter_infans_conc_abundance.png
#
# Dependencies:
#   - Tidyverse (dplyr, ggplot2, readr, stringr, etc.)
#   - ggpubr (for stat_compare_means)
# -----------------------------------------------------------------------------

# ===== LOAD PACKAGES =====
library(tidyverse)
library(ggpubr)

# ===== SET WORKING DIRECTORY =====
# It's good practice to set the working directory to where your data files are located.
# Based on your input, your current working directory should be:
# setwd("/Users/valter/Downloads/R_read_counts/Concatenated_index")
cat("Working directory assumed to be set correctly or data files are in the current directory.\n")

# Define genome lengths for normalization (in bp) for both species
# These values are for the concatenated MAGs used as index.
GENOME_LENGTH_SP900 <- 10780284 # Updated Genome length for Campylobacter sp. 900539255
GENOME_LENGTH_INFANS <- 10262570 # Updated Genome length for Campylobacter infans

# 1. Load Mapped Read Counts for Campylobacter sp. 900539255 (concatenated index)
mapped_reads_sp900 <- read_tsv("read_counts_conc_sp900.tsv", # Updated input file
                               col_names = c("sample", "mapped_reads_sp900"),
                               col_types = cols(sample = col_character(), mapped_reads_sp900 = col_double()))

cat("Loaded Campylobacter sp. 900539255 mapped read counts (concatenated index). Number of samples:", nrow(mapped_reads_sp900), "\n")

# Clean sample names - Use str_extract to get only the 'ugXXX' part for consistent joining
mapped_reads_sp900_clean <- mapped_reads_sp900 %>%
  mutate(Sample = str_extract(sample, "ug[0-9]+")) %>% # Extract ugXXX directly
  select(Sample, mapped_reads_sp900) # Keep only the new Sample column and mapped reads

# 2. Load Mapped Read Counts for Campylobacter infans (concatenated index)
mapped_reads_infans <- read_tsv("read_counts_conc_C_infans.tsv", # Updated input file
                                col_names = c("sample", "mapped_reads_infans"),
                                col_types = cols(sample = col_character(), mapped_reads_infans = col_double()))

cat("Loaded Campylobacter infans mapped read counts (concatenated index). Number of samples:", nrow(mapped_reads_infans), "\n")

# Clean sample names - Use str_extract to get only the 'ugXXX' part for consistent joining
mapped_reads_infans_clean <- mapped_reads_infans %>%
  mutate(Sample = str_extract(sample, "ug[0-9]+")) %>% # Extract ugXXX directly
  select(Sample, mapped_reads_infans) # Keep only the new Sample column and mapped reads

# 3. Load Total Library Sizes (from the bash script output)
total_lib_sizes_raw <- read_tsv("library_sizes_combined.tsv",
                                col_types = cols(
                                  sample = col_character(),
                                  library_size = col_double(),
                                  source = col_character()
                                ))

cat("Loaded combined library sizes (raw). Number of entries:", nrow(total_lib_sizes_raw), "\n")

# Clean and prepare total_lib_sizes for merging
total_lib_sizes_clean <- total_lib_sizes_raw %>%
  filter(source == "hostFilt_fastq") %>%
  rename(Sample = sample) %>%
  mutate(Sample = str_replace(Sample, "^\\./", "")) %>% # Keep this for library_sizes_combined.tsv
  select(Sample, library_size)

cat("Cleaned total library sizes (filtered for 'hostFilt_fastq' source). Number of samples:", nrow(total_lib_sizes_clean), "\n")

# 4. Load Metadata with Group Information
metadata_raw <- read_tsv("orion_mapping_file.txt")

cat("Loaded metadata (raw). Number of rows:", nrow(metadata_raw), "\n")

# Clean metadata
metadata_clean <- metadata_raw %>%
  mutate(Sample = str_extract(File, "ug[0-9]+")) %>%
  select(Sample, Group)

cat("Loaded and cleaned metadata. Number of samples:", nrow(metadata_clean), "\n")

# --- DEBUGGING: Print sample names before merge ---
cat("\n--- DEBUGGING SAMPLE NAMES BEFORE MERGE ---\n")
cat("Sample names in mapped_reads_sp900_clean (first 6):\n")
print(head(mapped_reads_sp900_clean$Sample))
cat("Sample names in mapped_reads_infans_clean (first 6):\n")
print(head(mapped_reads_infans_clean$Sample))
cat("Sample names in total_lib_sizes_clean (first 6):\n")
print(head(total_lib_sizes_clean$Sample))
cat("Sample names in metadata_clean (first 6):\n")
print(head(metadata_clean$Sample))
cat("--- END DEBUGGING ---\n")

# ===== MERGE ALL DATA =====
# Start by merging the two species' mapped read counts
combined_mapped_reads <- mapped_reads_sp900_clean %>%
  full_join(mapped_reads_infans_clean, by = "Sample") %>%
  # Replace NA mapped counts with 0 for samples where one species wasn't found
  mutate(across(starts_with("mapped_reads_"), ~replace_na(., 0)))

cat("Merged mapped reads for both species. Number of samples:", nrow(combined_mapped_reads), "\n")

# Now merge with library sizes and metadata
plot_data <- combined_mapped_reads %>%
  left_join(total_lib_sizes_clean, by = "Sample") %>%
  left_join(metadata_clean, by = "Sample")

cat("Merged all data. Number of rows:", nrow(plot_data), "\n")
cat("Preview of merged data (first 6 rows):\n")
print(head(plot_data))

# --- IMPORTANT: Check for missing data AFTER merge ---
cat("\nRows with missing library size or group after merge:\n")
missing_data_summary <- plot_data %>%
  filter(is.na(library_size) | is.na(Group))
print(missing_data_summary)

if (nrow(missing_data_summary) > 0) {
  stop("ERROR: Mismatched sample IDs or missing data after merge. Cannot proceed with analysis. Please check your input files' sample naming conventions and ensure all samples have corresponding library sizes and group information.")
}

# ===== CALCULATE NORMALIZED ABUNDANCE FOR BOTH SPECIES =====
# Using their respective genome lengths
plot_data <- plot_data %>%
  mutate(
    Normalized_Abundance_sp900 = (mapped_reads_sp900 * 1e9) / (library_size * GENOME_LENGTH_SP900),
    Normalized_Abundance_infans = (mapped_reads_infans * 1e9) / (library_size * GENOME_LENGTH_INFANS)
  )

cat("\nSummary of Normalized Abundance values for sp900:\n")
summary(plot_data$Normalized_Abundance_sp900)
cat("\nSummary of Normalized Abundance values for infans:\n")
summary(plot_data$Normalized_Abundance_infans)

# Reorder group levels for consistent plotting.
plot_data$Group <- factor(plot_data$Group, levels = c("H-clin", "H-nonclin"))

# ===== DETERMINE CO-INFECTION STATUS (using raw reads cutoff) =====
# Define a threshold for presence based on raw reads.
PRESENCE_THRESHOLD_READS <- 0 # Set cutoff to 0 reads as requested

plot_data <- plot_data %>%
  mutate(
    # Now checking against raw mapped_reads for presence using the new threshold
    is_sp900_present = mapped_reads_sp900 >= PRESENCE_THRESHOLD_READS,
    is_infans_present = mapped_reads_infans >= PRESENCE_THRESHOLD_READS,
    Co_infection_Status = case_when(
      is_sp900_present & is_infans_present ~ "Co-infected",
      is_sp900_present & !is_infans_present ~ "C. sp. 900539255 Only",
      !is_sp900_present & is_infans_present ~ "C. infans Only",
      TRUE ~ "Neither Species" # Default for when neither is present
    )
  )

# Convert Co_infection_Status to a factor with desired order for plotting
plot_data$Co_infection_Status <- factor(plot_data$Co_infection_Status,
                                        levels = c("Neither Species",
                                                   "C. sp. 900539255 Only",
                                                   "C. infans Only",
                                                   "Co-infected"))

cat("\nDistribution of Co-infection Status (with >= 0 reads cutoff):\n")
print(table(plot_data$Co_infection_Status, plot_data$Group))

# Add pseudo-count for log transformation for each species' abundance
plot_data <- plot_data %>%
  mutate(
    Plot_Value_sp900 = Normalized_Abundance_sp900 + 1,
    Plot_Value_infans = Normalized_Abundance_infans + 1
  )

# Define a consistent color palette for clinical groups (for boxplot fill and jitter color)
group_colors_fill <- c("H-clin" = "#3d85c6", "H-nonclin" = "#9fc5e8")
group_colors_jitter <- c("H-clin" = "#1c4b82", "H-nonclin" = "#5b8cbd")

# Define color palette for co-infection status (for legend, if needed, or other uses)
coinfection_colors <- c("Neither Species" = "#f7f7f7", # Light gray
                        "C. sp. 900539255 Only" = "#d9ead3", # Light green
                        "C. infans Only" = "#45818e",      # Teal
                        "Co-infected" = "darkred")         # Dark red

# Calculate dynamic Y-position for p-value labels for each plot
# For C. sp. 900539255 plot
if (all(is.na(plot_data$Plot_Value_sp900)) || all(!is.finite(plot_data$Plot_Value_sp900))) {
  label_y_position_sp900 <- 10 # Fallback
  warning("All Plot_Value_sp900 are NA or Inf. Using fallback label position. Check normalization results.")
} else {
  max_val_for_label_sp900 <- max(plot_data$Plot_Value_sp900, na.rm = TRUE)
  label_y_position_sp900 <- log10(max_val_for_label_sp900 * 1.5)
  cat("Label Y position for C. sp. 900539255 plot set to:", label_y_position_sp900, "\n")
}

# For C. infans plot
if (all(is.na(plot_data$Plot_Value_infans)) || all(!is.finite(plot_data$Plot_Value_infans))) {
  label_y_position_infans <- 10 # Fallback
  warning("All Plot_Value_infans are NA or Inf. Using fallback label position. Check normalization results.")
} else {
  max_val_for_label_infans <- max(plot_data$Plot_Value_infans, na.rm = TRUE)
  label_y_position_infans <- log10(max_val_for_label_infans * 1.5)
  cat("Label Y position for C. infans plot set to:", label_y_position_infans, "\n")
}

# --- DIAGNOSTIC: Print summary of Plot_Value for both species ---
cat("\nSummary of Plot_Value for C. sp. 900539255:\n")
summary(plot_data$Plot_Value_sp900)
cat("\nSummary of Plot_Value for C. infans:\n")
summary(plot_data$Plot_Value_infans)


# ===== CREATE ABUNDANCE PLOT FOR Campylobacter sp. 900539255 (Concatenated Index) =====
# This plot shows the abundance of C. sp. 900539255, colored by clinical group.
plot_sp900_abundance_conc <- ggplot(plot_data, aes(x = Group, y = Plot_Value_sp900)) +
  geom_boxplot(
    aes(fill = Group),       # Fill by clinical Group
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    aes(color = Group),       # Color by clinical Group
    width = 0.15,
    size = 7,
    alpha = 0.7
  ) +
  # Highlight specific sample ug347
  geom_point(
    data = plot_data %>% filter(Sample == "ug347"),
    aes(x = Group, y = Plot_Value_sp900),
    color = "red",
    size = 7,
    shape = 19,
    alpha = 0.7
  ) +
  # Add statistical comparison (Wilcoxon rank-sum test)
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("H-clin", "H-nonclin")),
    label = "p.format",
    label.y = label_y_position_sp900, # Use dynamic y-position for this plot
    size = 6,
    bracket.size = 0.8,
    tip.length = 0.02
  ) +
  scale_y_log10(
    breaks = c(1, 2, 11), # Breaks for original values 0, 1, 10 (after +1 pseudo-count)
    labels = c("0", "1", "10"), # Labels for original values
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  scale_fill_manual(values = group_colors_fill) +   # Use group colors for fill
  scale_color_manual(values = group_colors_jitter) + # Use group colors for jitter
  scale_x_discrete(labels = c("H-clin", "H-nonclin")) +
  labs(
    y = expression("Log"[10]*" (Normalised abundance of "*italic("C.")*" sp. 900539255 (concatenated MAGs))"),
    x = NULL,
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.title.y = element_text(face = "bold", size = 20, margin = margin(r = 15, l = 10)),
    axis.text.x = element_text(face = "bold", size = 18, color = "black"),
    axis.text.y = element_text(color = "black", size = 18),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 30),
    legend.position = "none", # Hide legend as groups are on the x-axis
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 10))
  )

# ===== CREATE ABUNDANCE PLOT FOR Campylobacter infans (Concatenated Index) =====
# This plot shows the abundance of C. infans, colored by clinical group.
plot_infans_abundance_conc <- ggplot(plot_data, aes(x = Group, y = Plot_Value_infans)) +
  geom_boxplot(
    aes(fill = Group),       # Fill by clinical Group
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    aes(color = Group),       # Color by clinical Group
    width = 0.15,
    size = 7,
    alpha = 0.7
  ) +
  # Highlight specific sample ug347
  geom_point(
    data = plot_data %>% filter(Sample == "ug347"),
    aes(x = Group, y = Plot_Value_infans),
    color = "red",
    size = 7,
    shape = 19,
    alpha = 0.7
  ) +
  # Add statistical comparison (Wilcoxon rank-sum test)
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("H-clin", "H-nonclin")),
    label = "p.format",
    label.y = label_y_position_infans, # Use dynamic y-position for this plot
    size = 6,
    bracket.size = 0.8,
    tip.length = 0.02
  ) +
  scale_y_log10(
    breaks = c(1, 2, 11), # Breaks for original values 0, 1, 10 (after +1 pseudo-count)
    labels = c("0", "1", "10"), # Labels for original values
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  scale_fill_manual(values = group_colors_fill) +   # Use group colors for fill
  scale_color_manual(values = group_colors_jitter) + # Use group colors for jitter
  scale_x_discrete(labels = c("H-clin", "H-nonclin")) +
  labs(
    y = expression("Log"[10]*" (Normalised abundance of "*italic("C. infans")*" (concatenated MAGs))"),
    x = NULL,
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.title.y = element_text(face = "bold", size = 20, margin = margin(r = 15, l = 10)),
    axis.text.x = element_text(face = "bold", size = 18, color = "black"),
    axis.text.y = element_text(color = "black", size = 18),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 30),
    legend.position = "none", # Hide legend as groups are on the x-axis
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 10))
  )

# ===== DISPLAY AND SAVE PLOTS =====
print(plot_sp900_abundance_conc)
ggsave("campylobacter_sp900_conc_abundance.png", # Updated output filename
       plot = plot_sp900_abundance_conc,
       width = 07, height = 10, units = "in", dpi = 300)

print(plot_infans_abundance_conc)
ggsave("campylobacter_infans_conc_abundance.png", # Updated output filename
       plot = plot_infans_abundance_conc,
       width = 07, height = 10, units = "in", dpi = 300)

cat("✅ Co-infection abundance plots (concatenated index) saved successfully!\n")


################################################################################
################################################################################

## Code for the specific samples in red:

# ===== LOAD PACKAGES =====
library(tidyverse)
library(ggpubr)

# ===== SET WORKING DIRECTORY =====
# It's good practice to set the working directory to where your data files are located.
# Based on your input, your current working directory should be:
# setwd("/Users/valter/Downloads/R_read_counts/Concatenated_index")
cat("Working directory assumed to be set correctly or data files are in the current directory.\n")

# Define genome lengths for normalization (in bp) for both species
# These values are for the concatenated MAGs used as index.
GENOME_LENGTH_SP900 <- 10780284 # Updated Genome length for Campylobacter sp. 900539255
GENOME_LENGTH_INFANS <- 10262570 # Updated Genome length for Campylobacter infans

# 1. Load Mapped Read Counts for Campylobacter sp. 900539255 (concatenated index)
mapped_reads_sp900 <- read_tsv("read_counts_conc_sp900.tsv", # Updated input file
                               col_names = c("sample", "mapped_reads_sp900"),
                               col_types = cols(sample = col_character(), mapped_reads_sp900 = col_double()))

cat("Loaded Campylobacter sp. 900539255 mapped read counts (concatenated index). Number of samples:", nrow(mapped_reads_sp900), "\n")

# Clean sample names - Use str_extract to get only the 'ugXXX' part for consistent joining
mapped_reads_sp900_clean <- mapped_reads_sp900 %>%
  mutate(Sample = str_extract(sample, "ug[0-9]+")) %>% # Extract ugXXX directly
  select(Sample, mapped_reads_sp900) # Keep only the new Sample column and mapped reads

# 2. Load Mapped Read Counts for Campylobacter infans (concatenated index)
mapped_reads_infans <- read_tsv("read_counts_conc_C_infans.tsv", # Updated input file
                                col_names = c("sample", "mapped_reads_infans"),
                                col_types = cols(sample = col_character(), mapped_reads_infans = col_double()))

cat("Loaded Campylobacter infans mapped read counts (concatenated index). Number of samples:", nrow(mapped_reads_infans), "\n")

# Clean sample names - Use str_extract to get only the 'ugXXX' part for consistent joining
mapped_reads_infans_clean <- mapped_reads_infans %>%
  mutate(Sample = str_extract(sample, "ug[0-9]+")) %>% # Extract ugXXX directly
  select(Sample, mapped_reads_infans) # Keep only the new Sample column and mapped reads

# 3. Load Total Library Sizes (from the bash script output)
total_lib_sizes_raw <- read_tsv("library_sizes_combined.tsv",
                                col_types = cols(
                                  sample = col_character(),
                                  library_size = col_double(),
                                  source = col_character()
                                ))

cat("Loaded combined library sizes (raw). Number of entries:", nrow(total_lib_sizes_raw), "\n")

# Clean and prepare total_lib_sizes for merging
total_lib_sizes_clean <- total_lib_sizes_raw %>%
  filter(source == "hostFilt_fastq") %>%
  rename(Sample = sample) %>%
  mutate(Sample = str_replace(Sample, "^\\./", "")) %>% # Keep this for library_sizes_combined.tsv
  select(Sample, library_size)

cat("Cleaned total library sizes (filtered for 'hostFilt_fastq' source). Number of samples:", nrow(total_lib_sizes_clean), "\n")

# 4. Load Metadata with Group Information
metadata_raw <- read_tsv("orion_mapping_file.txt")

cat("Loaded metadata (raw). Number of rows:", nrow(metadata_raw), "\n")

# Clean metadata
metadata_clean <- metadata_raw %>%
  mutate(Sample = str_extract(File, "ug[0-9]+")) %>%
  select(Sample, Group)

cat("Loaded and cleaned metadata. Number of samples:", nrow(metadata_clean), "\n")

# --- DEBUGGING: Print sample names before merge ---
cat("\n--- DEBUGGING SAMPLE NAMES BEFORE MERGE ---\n")
cat("Sample names in mapped_reads_sp900_clean (first 6):\n")
print(head(mapped_reads_sp900_clean$Sample))
cat("Sample names in mapped_reads_infans_clean (first 6):\n")
print(head(mapped_reads_infans_clean$Sample))
cat("Sample names in total_lib_sizes_clean (first 6):\n")
print(head(total_lib_sizes_clean$Sample))
cat("Sample names in metadata_clean (first 6):\n")
print(head(metadata_clean$Sample))
cat("--- END DEBUGGING ---\n")

# ===== MERGE ALL DATA =====
# Start by merging the two species' mapped read counts
combined_mapped_reads <- mapped_reads_sp900_clean %>%
  full_join(mapped_reads_infans_clean, by = "Sample") %>%
  # Replace NA mapped counts with 0 for samples where one species wasn't found
  mutate(across(starts_with("mapped_reads_"), ~replace_na(., 0)))

cat("Merged mapped reads for both species. Number of samples:", nrow(combined_mapped_reads), "\n")

# Now merge with library sizes and metadata
plot_data <- combined_mapped_reads %>%
  left_join(total_lib_sizes_clean, by = "Sample") %>%
  left_join(metadata_clean, by = "Sample")

cat("Merged all data. Number of rows:", nrow(plot_data), "\n")
cat("Preview of merged data (first 6 rows):\n")
print(head(plot_data))

# --- IMPORTANT: Check for missing data AFTER merge ---
cat("\nRows with missing library size or group after merge:\n")
missing_data_summary <- plot_data %>%
  filter(is.na(library_size) | is.na(Group))
print(missing_data_summary)

if (nrow(missing_data_summary) > 0) {
  stop("ERROR: Mismatched sample IDs or missing data after merge. Cannot proceed with analysis. Please check your input files' sample naming conventions and ensure all samples have corresponding library sizes and group information.")
}

# ===== CALCULATE NORMALIZED ABUNDANCE FOR BOTH SPECIES =====
# Using their respective genome lengths
plot_data <- plot_data %>%
  mutate(
    Normalized_Abundance_sp900 = (mapped_reads_sp900 * 1e9) / (library_size * GENOME_LENGTH_SP900),
    Normalized_Abundance_infans = (mapped_reads_infans * 1e9) / (library_size * GENOME_LENGTH_INFANS)
  )

cat("\nSummary of Normalized Abundance values for sp900:\n")
summary(plot_data$Normalized_Abundance_sp900)
cat("\nSummary of Normalized Abundance values for infans:\n")
summary(plot_data$Normalized_Abundance_infans)

# Reorder group levels for consistent plotting.
plot_data$Group <- factor(plot_data$Group, levels = c("H-clin", "H-nonclin"))

# ===== DETERMINE CO-INFECTION STATUS (using raw reads cutoff) =====
# Define a threshold for presence based on raw reads.
PRESENCE_THRESHOLD_READS <- 0 # Set cutoff to 0 reads as requested

plot_data <- plot_data %>%
  mutate(
    # Now checking against raw mapped_reads for presence using the new threshold
    is_sp900_present = mapped_reads_sp900 >= PRESENCE_THRESHOLD_READS,
    is_infans_present = mapped_reads_infans >= PRESENCE_THRESHOLD_READS,
    Co_infection_Status = case_when(
      is_sp900_present & is_infans_present ~ "Co-infected",
      is_sp900_present & !is_infans_present ~ "C. sp. 900539255 Only",
      !is_sp900_present & is_infans_present ~ "C. infans Only",
      TRUE ~ "Neither Species" # Default for when neither is present
    )
  )

# Convert Co_infection_Status to a factor with desired order for plotting
plot_data$Co_infection_Status <- factor(plot_data$Co_infection_Status,
                                        levels = c("Neither Species",
                                                   "C. sp. 900539255 Only",
                                                   "C. infans Only",
                                                   "Co-infected"))

cat("\nDistribution of Co-infection Status (with >= 0 reads cutoff):\n")
print(table(plot_data$Co_infection_Status, plot_data$Group))

# Add pseudo-count for log transformation for each species' abundance
plot_data <- plot_data %>%
  mutate(
    Plot_Value_sp900 = Normalized_Abundance_sp900 + 1,
    Plot_Value_infans = Normalized_Abundance_infans + 1
  )

# Define a consistent color palette for clinical groups (for boxplot fill and jitter color)
group_colors_fill <- c("H-clin" = "#3d85c6", "H-nonclin" = "#9fc5e8")
group_colors_jitter <- c("H-clin" = "#1c4b82", "H-nonclin" = "#5b8cbd")

# Define color palette for co-infection status (for legend, if needed, or other uses)
coinfection_colors <- c("Neither Species" = "#f7f7f7", # Light gray
                        "C. sp. 900539255 Only" = "#d9ead3", # Light green
                        "C. infans Only" = "#45818e",       # Teal
                        "Co-infected" = "darkred")          # Dark red

# Calculate dynamic Y-position for p-value labels for each plot
# For C. sp. 900539255 plot
if (all(is.na(plot_data$Plot_Value_sp900)) || all(!is.finite(plot_data$Plot_Value_sp900))) {
  label_y_position_sp900 <- 10 # Fallback
  warning("All Plot_Value_sp900 are NA or Inf. Using fallback label position. Check normalization results.")
} else {
  max_val_for_label_sp900 <- max(plot_data$Plot_Value_sp900, na.rm = TRUE)
  label_y_position_sp900 <- log10(max_val_for_label_sp900 * 1.5)
  cat("Label Y position for C. sp. 900539255 plot set to:", label_y_position_sp900, "\n")
}

# For C. infans plot
if (all(is.na(plot_data$Plot_Value_infans)) || all(!is.finite(plot_data$Plot_Value_infans))) {
  label_y_position_infans <- 10 # Fallback
  warning("All Plot_Value_infans are NA or Inf. Using fallback label position. Check normalization results.")
} else {
  max_val_for_label_infans <- max(plot_data$Plot_Value_infans, na.rm = TRUE)
  label_y_position_infans <- log10(max_val_for_label_infans * 1.5)
  cat("Label Y position for C. infans plot set to:", label_y_position_infans, "\n")
}

# --- DIAGNOSTIC: Print summary of Plot_Value for both species ---
cat("\nSummary of Plot_Value for C. sp. 900539255:\n")
summary(plot_data$Plot_Value_sp900)
cat("\nSummary of Plot_Value for C. infans:\n")
summary(plot_data$Plot_Value_infans)


# ===== CREATE ABUNDANCE PLOT FOR Campylobacter sp. 900539255 (Concatenated Index) =====
# This plot shows the abundance of C. sp. 900539255, colored by clinical group.
plot_sp900_abundance_conc <- ggplot(plot_data, aes(x = Group, y = Plot_Value_sp900)) +
  geom_boxplot(
    aes(fill = Group),       # Fill by clinical Group
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    aes(color = Group),       # Color by clinical Group
    width = 0.15,
    size = 7,
    alpha = 0.7
  ) +
  # Highlight specific samples in red
  geom_point(
    data = plot_data %>% filter(Sample %in% c("ug347", "ug353", "ug358", "ug376", "ug393", "ug394", "ug398")),
    aes(x = Group, y = Plot_Value_sp900),
    color = "red",
    size = 7,
    shape = 19,
    alpha = 0.7
  ) +
  # Add statistical comparison (Wilcoxon rank-sum test)
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("H-clin", "H-nonclin")),
    label = "p.format",
    label.y = label_y_position_sp900, # Use dynamic y-position for this plot
    size = 8,
    bracket.size = 0.8,
    tip.length = 0.02
  ) +
  scale_y_log10(
    breaks = c(1, 2, 11), # Breaks for original values 0, 1, 10 (after +1 pseudo-count)
    labels = c("0", "1", "10"), # Labels for original values
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  scale_fill_manual(values = group_colors_fill) +   # Use group colors for fill
  scale_color_manual(values = group_colors_jitter) + # Use group colors for jitter
  scale_x_discrete(labels = c("H-clin", "H-nonclin")) +
  labs(
    y = expression("Log"[10]*" (Normalised abundance of "*italic("C.")*" sp. 900539255 (concatenated MAGs))"),
    x = NULL
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.title.y = element_text(face = "bold", size = 24, margin = margin(r = 15, l = 10)),
    axis.text.x = element_text(face = "bold", size = 22, color = "black"),
    axis.text.y = element_text(color = "black", size = 22),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin = margin(40, 20, 20, 30),
    legend.position = "none", # Hide legend as groups are on the x-axis
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 10))
  )

# ===== CREATE ABUNDANCE PLOT FOR Campylobacter infans (Concatenated Index) =====
# This plot shows the abundance of C. infans, colored by clinical group.
plot_infans_abundance_conc <- ggplot(plot_data, aes(x = Group, y = Plot_Value_infans)) +
  geom_boxplot(
    aes(fill = Group),       # Fill by clinical Group
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    aes(color = Group),       # Color by clinical Group
    width = 0.15,
    size = 7,
    alpha = 0.7
  ) +
  # Highlight specific samples in red
  geom_point(
    data = plot_data %>% filter(Sample %in% c("ug347", "ug353", "ug358", "ug376", "ug393", "ug394", "ug398")),
    aes(x = Group, y = Plot_Value_infans),
    color = "red",
    size = 7,
    shape = 19,
    alpha = 0.7
  ) +
  # Add statistical comparison (Wilcoxon rank-sum test)
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("H-clin", "H-nonclin")),
    label = "p.format",
    label.y = label_y_position_infans, # Use dynamic y-position for this plot
    size = 8,
    bracket.size = 0.8,
    tip.length = 0.02
  ) +
  scale_y_log10(
    breaks = c(1, 2, 11), # Breaks for original values 0, 1, 10 (after +1 pseudo-count)
    labels = c("0", "1", "10"), # Labels for original values
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  scale_fill_manual(values = group_colors_fill) +   # Use group colors for fill
  scale_color_manual(values = group_colors_jitter) + # Use group colors for jitter
  scale_x_discrete(labels = c("H-clin", "H-nonclin")) +
  labs(
    y = expression("Log"[10]*" (Normalised abundance of "*italic("C. infans")*" (concatenated MAGs))"),
    x = NULL
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.title.y = element_text(face = "bold", size = 24, margin = margin(r = 15, l = 10)),
    axis.text.x = element_text(face = "bold", size = 22, color = "black"),
    axis.text.y = element_text(color = "black", size = 22),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin = margin(40, 20, 20, 30),
    legend.position = "none", # Hide legend as groups are on the x-axis
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 10))
  )

# ===== DISPLAY AND SAVE PLOTS =====
print(plot_sp900_abundance_conc)
ggsave("campylobacter_sp900_conc_abundance.png", # Updated output filename
       plot = plot_sp900_abundance_conc,
       width = 07, height = 14, units = "in", dpi = 300)

print(plot_infans_abundance_conc)
ggsave("campylobacter_infans_conc_abundance.png", # Updated output filename
       plot = plot_infans_abundance_conc,
       width = 07, height = 14, units = "in", dpi = 300)

cat("✅ Co-infection abundance plots (concatenated index) saved successfully!\n")

## SAVE PLOTS IN PDF FORMAT:


## Save Plots in PDF Format (400 DPI)
# -----------------------------------------------------------

# 1. Save plot_sp900_abundance_conc to PDF
pdf_filename_sp900 <- "campylobacter_sp900_conc_abundance.pdf"
ggsave(
  filename = pdf_filename_sp900,
  plot = plot_sp900_abundance_conc,
  device = "pdf",        # Explicitly set the device to PDF
  width = 7,             # Width in inches
  height = 14,           # Height in inches
  units = "in",
  dpi = 400              # Set the desired resolution to 400 dpi
)
cat(paste0("✅ Plot saved successfully to '", pdf_filename_sp900, "' with 400 DPI!\n"))

# 2. Save plot_infans_abundance_conc to PDF
pdf_filename_infans <- "campylobacter_infans_conc_abundance.pdf"
ggsave(
  filename = pdf_filename_infans,
  plot = plot_infans_abundance_conc,
  device = "pdf",        # Explicitly set the device to PDF
  width = 7,             # Width in inches
  height = 14,           # Height in inches
  units = "in",
  dpi = 400              # Set the desired resolution to 400 dpi
)
cat(paste0("✅ Plot saved successfully to '", pdf_filename_infans, "' with 400 DPI!\n"))

################################################################################
################################################################################

## Code for the specific samples in red: To specify the triangle sample symptomatic

# ===== LOAD PACKAGES =====
library(tidyverse)
library(ggpubr)

# ===== SET WORKING DIRECTORY =====
# It's good practice to set the working directory to where your data files are located.
# Based on your input, your current working directory should be:
# setwd("/Users/valter/Downloads/R_read_counts/Concatenated_index")
cat("Working directory assumed to be set correctly or data files are in the current directory.\n")

# Define genome lengths for normalization (in bp) for both species
# These values are for the concatenated MAGs used as index.
GENOME_LENGTH_SP900 <- 10780284 # Updated Genome length for Campylobacter sp. 900539255
GENOME_LENGTH_INFANS <- 10262570 # Updated Genome length for Campylobacter infans

# 1. Load Mapped Read Counts for Campylobacter sp. 900539255 (concatenated index)
mapped_reads_sp900 <- read_tsv("read_counts_conc_sp900.tsv", # Updated input file
                               col_names = c("sample", "mapped_reads_sp900"),
                               col_types = cols(sample = col_character(), mapped_reads_sp900 = col_double()))

cat("Loaded Campylobacter sp. 900539255 mapped read counts (concatenated index). Number of samples:", nrow(mapped_reads_sp900), "\n")

# Clean sample names - Use str_extract to get only the 'ugXXX' part for consistent joining
mapped_reads_sp900_clean <- mapped_reads_sp900 %>%
  mutate(Sample = str_extract(sample, "ug[0-9]+")) %>% # Extract ugXXX directly
  select(Sample, mapped_reads_sp900) # Keep only the new Sample column and mapped reads

# 2. Load Mapped Read Counts for Campylobacter infans (concatenated index)
mapped_reads_infans <- read_tsv("read_counts_conc_C_infans.tsv", # Updated input file
                                col_names = c("sample", "mapped_reads_infans"),
                                col_types = cols(sample = col_character(), mapped_reads_infans = col_double()))

cat("Loaded Campylobacter infans mapped read counts (concatenated index). Number of samples:", nrow(mapped_reads_infans), "\n")

# Clean sample names - Use str_extract to get only the 'ugXXX' part for consistent joining
mapped_reads_infans_clean <- mapped_reads_infans %>%
  mutate(Sample = str_extract(sample, "ug[0-9]+")) %>% # Extract ugXXX directly
  select(Sample, mapped_reads_infans) # Keep only the new Sample column and mapped reads

# 3. Load Total Library Sizes (from the bash script output)
total_lib_sizes_raw <- read_tsv("library_sizes_combined.tsv",
                                col_types = cols(
                                  sample = col_character(),
                                  library_size = col_double(),
                                  source = col_character()
                                ))

cat("Loaded combined library sizes (raw). Number of entries:", nrow(total_lib_sizes_raw), "\n")

# Clean and prepare total_lib_sizes for merging
total_lib_sizes_clean <- total_lib_sizes_raw %>%
  filter(source == "hostFilt_fastq") %>%
  rename(Sample = sample) %>%
  mutate(Sample = str_replace(Sample, "^\\./", "")) %>% # Keep this for library_sizes_combined.tsv
  select(Sample, library_size)

cat("Cleaned total library sizes (filtered for 'hostFilt_fastq' source). Number of samples:", nrow(total_lib_sizes_clean), "\n")

# 4. Load Metadata with Group Information
metadata_raw <- read_tsv("orion_mapping_file.txt")

cat("Loaded metadata (raw). Number of rows:", nrow(metadata_raw), "\n")

# Clean metadata
metadata_clean <- metadata_raw %>%
  mutate(Sample = str_extract(File, "ug[0-9]+")) %>%
  select(Sample, Group)

cat("Loaded and cleaned metadata. Number of samples:", nrow(metadata_clean), "\n")

# --- DEBUGGING: Print sample names before merge ---
cat("\n--- DEBUGGING SAMPLE NAMES BEFORE MERGE ---\n")
cat("Sample names in mapped_reads_sp900_clean (first 6):\n")
print(head(mapped_reads_sp900_clean$Sample))
cat("Sample names in mapped_reads_infans_clean (first 6):\n")
print(head(mapped_reads_infans_clean$Sample))
cat("Sample names in total_lib_sizes_clean (first 6):\n")
print(head(total_lib_sizes_clean$Sample))
cat("Sample names in metadata_clean (first 6):\n")
print(head(metadata_clean$Sample))
cat("--- END DEBUGGING ---\n")

# ===== MERGE ALL DATA =====
# Start by merging the two species' mapped read counts
combined_mapped_reads <- mapped_reads_sp900_clean %>%
  full_join(mapped_reads_infans_clean, by = "Sample") %>%
  # Replace NA mapped counts with 0 for samples where one species wasn't found
  mutate(across(starts_with("mapped_reads_"), ~replace_na(., 0)))

cat("Merged mapped reads for both species. Number of samples:", nrow(combined_mapped_reads), "\n")

# Now merge with library sizes and metadata
plot_data <- combined_mapped_reads %>%
  left_join(total_lib_sizes_clean, by = "Sample") %>%
  left_join(metadata_clean, by = "Sample")

cat("Merged all data. Number of rows:", nrow(plot_data), "\n")
cat("Preview of merged data (first 6 rows):\n")
print(head(plot_data))

# --- IMPORTANT: Check for missing data AFTER merge ---
cat("\nRows with missing library size or group after merge:\n")
missing_data_summary <- plot_data %>%
  filter(is.na(library_size) | is.na(Group))
print(missing_data_summary)

if (nrow(missing_data_summary) > 0) {
  stop("ERROR: Mismatched sample IDs or missing data after merge. Cannot proceed with analysis. Please check your input files' sample naming conventions and ensure all samples have corresponding library sizes and group information.")
}

# ===== CALCULATE NORMALIZED ABUNDANCE FOR BOTH SPECIES =====
# Using their respective genome lengths
plot_data <- plot_data %>%
  mutate(
    Normalized_Abundance_sp900 = (mapped_reads_sp900 * 1e9) / (library_size * GENOME_LENGTH_SP900),
    Normalized_Abundance_infans = (mapped_reads_infans * 1e9) / (library_size * GENOME_LENGTH_INFANS)
  )

cat("\nSummary of Normalized Abundance values for sp900:\n")
summary(plot_data$Normalized_Abundance_sp900)
cat("\nSummary of Normalized Abundance values for infans:\n")
summary(plot_data$Normalized_Abundance_infans)

# Reorder group levels for consistent plotting.
plot_data$Group <- factor(plot_data$Group, levels = c("H-clin", "H-nonclin"))

# ===== DETERMINE CO-INFECTION STATUS (using raw reads cutoff) =====
# Define a threshold for presence based on raw reads.
PRESENCE_THRESHOLD_READS <- 0 # Set cutoff to 0 reads as requested

plot_data <- plot_data %>%
  mutate(
    # Now checking against raw mapped_reads for presence using the new threshold
    is_sp900_present = mapped_reads_sp900 >= PRESENCE_THRESHOLD_READS,
    is_infans_present = mapped_reads_infans >= PRESENCE_THRESHOLD_READS,
    Co_infection_Status = case_when(
      is_sp900_present & is_infans_present ~ "Co-infected",
      is_sp900_present & !is_infans_present ~ "C. sp. 900539255 Only",
      !is_sp900_present & is_infans_present ~ "C. infans Only",
      TRUE ~ "Neither Species" # Default for when neither is present
    )
  )

# Convert Co_infection_Status to a factor with desired order for plotting
plot_data$Co_infection_Status <- factor(plot_data$Co_infection_Status,
                                        levels = c("Neither Species",
                                                   "C. sp. 900539255 Only",
                                                   "C. infans Only",
                                                   "Co-infected"))

cat("\nDistribution of Co-infection Status (with >= 0 reads cutoff):\n")
print(table(plot_data$Co_infection_Status, plot_data$Group))

# Add pseudo-count for log transformation for each species' abundance
plot_data <- plot_data %>%
  mutate(
    Plot_Value_sp900 = Normalized_Abundance_sp900 + 1,
    Plot_Value_infans = Normalized_Abundance_infans + 1
  )

# Define a consistent color palette for clinical groups (for boxplot fill and jitter color)
group_colors_fill <- c("H-clin" = "#3d85c6", "H-nonclin" = "#9fc5e8")
group_colors_jitter <- c("H-clin" = "#1c4b82", "H-nonclin" = "#5b8cbd")

# Define color palette for co-infection status (for legend, if needed, or other uses)
coinfection_colors <- c("Neither Species" = "#f7f7f7", # Light gray
                        "C. sp. 900539255 Only" = "#d9ead3", # Light green
                        "C. infans Only" = "#45818e",       # Teal
                        "Co-infected" = "darkred")         # Dark red

# Calculate dynamic Y-position for p-value labels for each plot
# For C. sp. 900539255 plot
if (all(is.na(plot_data$Plot_Value_sp900)) || all(!is.finite(plot_data$Plot_Value_sp900))) {
  label_y_position_sp900 <- 10 # Fallback
  warning("All Plot_Value_sp900 are NA or Inf. Using fallback label position. Check normalization results.")
} else {
  max_val_for_label_sp900 <- max(plot_data$Plot_Value_sp900, na.rm = TRUE)
  label_y_position_sp900 <- log10(max_val_for_label_sp900 * 1.5)
  cat("Label Y position for C. sp. 900539255 plot set to:", label_y_position_sp900, "\n")
}

# For C. infans plot
if (all(is.na(plot_data$Plot_Value_infans)) || all(!is.finite(plot_data$Plot_Value_infans))) {
  label_y_position_infans <- 10 # Fallback
  warning("All Plot_Value_infans are NA or Inf. Using fallback label position. Check normalization results.")
} else {
  max_val_for_label_infans <- max(plot_data$Plot_Value_infans, na.rm = TRUE)
  label_y_position_infans <- log10(max_val_for_label_infans * 1.5)
  cat("Label Y position for C. infans plot set to:", label_y_position_infans, "\n")
}

# --- DIAGNOSTIC: Print summary of Plot_Value for both species ---
cat("\nSummary of Plot_Value for C. sp. 900539255:\n")
summary(plot_data$Plot_Value_sp900)
cat("\nSummary of Plot_Value for C. infans:\n")
summary(plot_data$Plot_Value_infans)


# ===== CREATE ABUNDANCE PLOT FOR Campylobacter sp. 900539255 (Concatenated Index) =====
# This plot shows the abundance of C. sp. 900539255, colored by clinical group.
plot_sp900_abundance_conc <- ggplot(plot_data, aes(x = Group, y = Plot_Value_sp900)) +
  geom_boxplot(
    aes(fill = Group),        # Fill by clinical Group
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    aes(color = Group),        # Color by clinical Group
    width = 0.15,
    size = 7,
    alpha = 0.5
  ) +
  # 1. Highlight the six samples as CIRCLES (shape 19) - CORRECTED Y-AXIS MAPPING
  geom_point(
    data = plot_data %>% filter(Sample %in% c("ug353", "ug358", "ug376", "ug393", "ug394", "ug398")),
    aes(x = Group, y = Plot_Value_sp900),
    color = "red",
    size = 7,
    shape = 19, # Solid Circle
    alpha = 0.5
  ) +
  # 2. Highlight ONLY sample ug347 as a TRIANGLE (shape 17) - CORRECTED Y-AXIS MAPPING
  geom_point(
    data = plot_data %>% filter(Sample == "ug347"),
    aes(x = Group, y = Plot_Value_sp900),
    color = "red",
    size = 7,
    shape = 17, # Solid Triangle
    alpha = 0.5
  ) +
  # Add statistical comparison (Wilcoxon rank-sum test)
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("H-clin", "H-nonclin")),
    label = "p.format",
    label.y = label_y_position_sp900, # Use dynamic y-position for this plot
    size = 8,
    bracket.size = 0.8,
    tip.length = 0.02
  ) +
  scale_y_log10(
    breaks = c(1, 2, 11), # Breaks for original values 0, 1, 10 (after +1 pseudo-count)
    labels = c("0", "1", "10"), # Labels for original values
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  scale_fill_manual(values = group_colors_fill) +    # Use group colors for fill
  scale_color_manual(values = group_colors_jitter) + # Use group colors for jitter
  scale_x_discrete(labels = c("H-clin", "H-nonclin")) +
  labs(
    y = expression("Log"[10]*" (Normalised abundance of "*italic("C.")*" sp. 900539255 (concatenated MAGs))"),
    x = NULL
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.title.y = element_text(face = "bold", size = 24, margin = margin(r = 15, l = 10)),
    axis.text.x = element_text(face = "bold", size = 22, color = "black"),
    axis.text.y = element_text(color = "black", size = 22),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin = margin(40, 20, 20, 30),
    legend.position = "none", # Hide legend as groups are on the x-axis
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 10))
  )

# ===== CREATE ABUNDANCE PLOT FOR Campylobacter infans (Concatenated Index) =====
# This plot shows the abundance of C. infans, colored by clinical group.
plot_infans_abundance_conc <- ggplot(plot_data, aes(x = Group, y = Plot_Value_infans)) +
  geom_boxplot(
    aes(fill = Group),        # Fill by clinical Group
    width = 0.6,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    aes(color = Group),        # Color by clinical Group
    width = 0.15,
    size = 7,
    alpha = 0.5
  ) +
  # 1. Highlight the six samples as CIRCLES (shape 19) - CORRECTED Y-AXIS MAPPING
  geom_point(
    data = plot_data %>% filter(Sample %in% c("ug353", "ug358", "ug376", "ug393", "ug394", "ug398")),
    aes(x = Group, y = Plot_Value_infans),
    color = "red",
    size = 7,
    shape = 19, # Solid Circle
    alpha = 0.5
  ) +
  # 2. Highlight ONLY sample ug347 as a TRIANGLE (shape 17) - CORRECTED Y-AXIS MAPPING
  geom_point(
    data = plot_data %>% filter(Sample == "ug347"),
    aes(x = Group, y = Plot_Value_infans),
    color = "red",
    size = 7,
    shape = 17, # Solid Triangle
    alpha = 0.5
  ) +
  # Add statistical comparison (Wilcoxon rank-sum test)
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("H-clin", "H-nonclin")),
    label = "p.format",
    label.y = label_y_position_infans, # Use dynamic y-position for this plot
    size = 8,
    bracket.size = 0.8,
    tip.length = 0.02
  ) +
  scale_y_log10(
    breaks = c(1, 2, 11), # Breaks for original values 0, 1, 10 (after +1 pseudo-count)
    labels = c("0", "1", "10"), # Labels for original values
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  scale_fill_manual(values = group_colors_fill) +    # Use group colors for fill
  scale_color_manual(values = group_colors_jitter) + # Use group colors for jitter
  scale_x_discrete(labels = c("H-clin", "H-nonclin")) +
  labs(
    y = expression("Log"[10]*" (Normalised abundance of "*italic("C. infans")*" (concatenated MAGs))"),
    x = NULL
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.title.y = element_text(face = "bold", size = 24, margin = margin(r = 15, l = 10)),
    axis.text.x = element_text(face = "bold", size = 22, color = "black"),
    axis.text.y = element_text(color = "black", size = 22),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    plot.margin = margin(40, 20, 20, 30),
    legend.position = "none", # Hide legend as groups are on the x-axis
    plot.title = element_text(hjust = 0.5, face = "bold", size = 22, margin = margin(b = 10))
  )

# ===== DISPLAY AND SAVE PLOTS =====
print(plot_sp900_abundance_conc)
ggsave("campylobacter_sp900_conc_abundance.png", # Updated output filename
       plot = plot_sp900_abundance_conc,
       width = 07, height = 14, units = "in", dpi = 300)

print(plot_infans_abundance_conc)
ggsave("campylobacter_infans_conc_abundance.png", # Updated output filename
       plot = plot_infans_abundance_conc,
       width = 07, height = 14, units = "in", dpi = 300)

cat("✅ Co-infection abundance plots (concatenated index) saved successfully!\n")

## SAVE PLOTS IN PDF FORMAT:


## Save Plots in PDF Format (400 DPI)
# -----------------------------------------------------------

# 1. Save plot_sp900_abundance_conc to PDF
pdf_filename_sp900 <- "campylobacter_sp900_conc_abundance.pdf"
ggsave(
  filename = pdf_filename_sp900,
  plot = plot_sp900_abundance_conc,
  device = "pdf",         # Explicitly set the device to PDF
  width = 7,              # Width in inches
  height = 14,            # Height in inches
  units = "in",
  dpi = 400               # Set the desired resolution to 400 dpi
)
cat(paste0("✅ Plot saved successfully to '", pdf_filename_sp900, "' with 400 DPI!\n"))

# 2. Save plot_infans_abundance_conc to PDF
pdf_filename_infans <- "campylobacter_infans_conc_abundance.pdf"
ggsave(
  filename = pdf_filename_infans,
  plot = plot_infans_abundance_conc,
  device = "pdf",         # Explicitly set the device to PDF
  width = 7,              # Width in inches
  height = 14,            # Height in inches
  units = "in",
  dpi = 400               # Set the desired resolution to 400 dpi
)
cat(paste0("✅ Plot saved successfully to '", pdf_filename_infans, "' with 400 DPI!\n"))

