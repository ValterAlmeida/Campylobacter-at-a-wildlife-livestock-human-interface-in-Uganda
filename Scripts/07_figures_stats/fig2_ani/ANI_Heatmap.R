## ANI - Campy Heatmap

# --- Load required libraries
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)

# --- Load FastANI results
ani_data <- read.table("/Users/valter/Downloads/R/Campy_Nat/fastani_results_2.tsv",
                       header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(ani_data) <- c("query", "reference", "ani", "fragments_aligned", "total_fragments")

# Remove paths from filenames
ani_data$query <- basename(ani_data$query)
ani_data$reference <- basename(ani_data$reference)

# --- Build symmetric ANI matrix
genomes <- unique(c(ani_data$query, ani_data$reference))
ani_matrix <- matrix(NA, nrow = length(genomes), ncol = length(genomes),
                     dimnames = list(genomes, genomes))

for (i in 1:nrow(ani_data)) {
  q <- ani_data$query[i]
  r <- ani_data$reference[i]
  val <- ani_data$ani[i]
  ani_matrix[q, r] <- val
  ani_matrix[r, q] = val
}
diag(ani_matrix) <- 100

ani_numeric <- as.matrix(ani_matrix)
mode(ani_numeric) <- "numeric"

# --- Load and process metadata
metadata <- read_csv("/Users/valter/Downloads/R/Campy_Nat/metadata.csv", show_col_types = FALSE) %>%
  rename(Path = ...1) %>%
  mutate(Filename = basename(Path))

# --- Define specific MAGs
your_mags <- c(
  "maxbin.030.go30.fa", 
  "maxbin.327.ca.fa",
  "bin.156.hh15.fa", 
  "11.gh06.fa", 
  "160_sub.gw.fa",
  "maxbin.082_sub.hc18.fa", 
  "18.gh.fa", 
  "228_sub.gh.fa"
)

# --- Filter metadata
metadata_filtered <- metadata %>%
  filter(Type == "Ref" | Filename %in% your_mags) %>%
  filter(Filename != "GCF_002139055.1_ASM213905v1_genomic.fa") %>%
  mutate(`Human/NHP` = case_when(
    Filename == "maxbin.030.go30.fa" ~ "Goat",
    Filename == "maxbin.327.ca.fa" ~ "Cattle",
    TRUE ~ `Human/NHP`
  )) %>%
  mutate(Species = case_when(
    Filename == "GCF_002139235.1_ASM213923v1_genomic.fa" ~ "C. lanienae",
    Filename == "GCF_002139825.2_ASM213982v2_genomic.fa" ~ "C. vicugnae",
    Filename == "GCA_017506845.1_ASM1750684v1_genomic.fa" ~ "C. sp. 017506845",
    Filename == "GCF_937896755.1_SRR6425761_bin.145_CONCOCT_v1.1_MAG_genomic.fa" ~ "C. sp. 017646085",
    Filename == "GCA_963591955.1_H07622-L1_cleanbin_000012_GreatApes_genomic.fa" ~ "C. infans",
    Filename == "GCF_013416015.1_ASM1341601v1_genomic.fa" ~ "C. infans",
    Filename == "maxbin.082_sub.hc18.fa" ~ "C. infans",
    Filename == "bin.156.hh15.fa" ~ "C. sp. 900539255",
    Filename == "maxbin.030.go30.fa" ~ "C. vicugnae",
    Filename == "maxbin.327.ca.fa" ~ "C. sp. 017646085",
    Filename == "GCF_006864425.1_ASM686442v1_genomic.fa" ~ "C. troglodytis",
    TRUE ~ "Other Campylobacter"
  ))

# --- Filter ANI matrix
ani_numeric_filtered <- ani_numeric[
  rownames(ani_numeric) %in% metadata_filtered$Filename,
  colnames(ani_numeric) %in% metadata_filtered$Filename
]

# --- Verify MAG presence
cat("\nMAGs present in heatmap:", 
    sum(rownames(ani_numeric_filtered) %in% your_mags), "/", length(your_mags), "\n")
cat("Missing MAGs:", 
    setdiff(your_mags, rownames(ani_numeric_filtered)), "\n")

# --- Match metadata to matrix
ani_filenames <- rownames(ani_numeric_filtered)
metadata_matched <- metadata_filtered %>%
  filter(Filename %in% ani_filenames) %>%
  arrange(match(Filename, ani_filenames)) %>%
  mutate(`Human/NHP` = ifelse(is.na(`Human/NHP`), "Others", `Human/NHP`))

# --- Define color scales
type_col <- c("MAG" = "#000000", "Ref" = "#f3f6f4")

host_categories <- sort(unique(metadata_matched$`Human/NHP`))
host_col <- setNames(scales::hue_pal()(length(host_categories)), host_categories)
host_col["Human"] <- "#0d83c7"
host_col["NHP"] <- "darkgreen"
host_col["Others"] <- "#f3f6f4"
host_col["Goat"] <- "#f1c232"
host_col["Cattle"] <- "#e69138"

species_col <- c(
  "C. lanienae" = "#990000",
  "C. vicugnae" = "#cc0000",
  "C. sp. 017506845" = "#e06666",
  "C. sp. 017646085" = "#ea9999",
  "C. infans" = "#45818e",
  "C. sp. 900539255" = "#d9ead3",
  "C. troglodytis" = "#b3de69",
  "Other Campylobacter" = "#f3f6f4"
)

col_fun <- colorRamp2(c(70, 85, 100), c("#f2e6ff", "#b3cde3", "#6a3d9a"))

# --- Create annotations
ha_col <- HeatmapAnnotation(
  Type = metadata_matched$Type,
  Host = metadata_matched$`Human/NHP`,
  Species = metadata_matched$Species,
  col = list(
    Type = type_col,
    Host = host_col,
    Species = species_col
  ),
  annotation_name_side = "left",
  annotation_name_rot = 0,
  gap = unit(2, "mm"),
  annotation_name_gp = gpar(fontsize = 12),
  annotation_legend_param = list(
    Type = list(title = "Type", title_gp = gpar(fontsize = 14), labels_gp = gpar(fontsize = 12)),
    Host = list(title = "Host", title_gp = gpar(fontsize = 14), labels_gp = gpar(fontsize = 12)),
    Species = list(show = FALSE)
  ),
  na_col = "white"
)

ha_row <- rowAnnotation(
  Type = metadata_matched$Type,
  Host = metadata_matched$`Human/NHP`,
  Species = metadata_matched$Species,
  col = list(
    Type = type_col,
    Host = host_col,
    Species = species_col
  ),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  na_col = "white"
)

# --- Create heatmap with larger size
ht <- Heatmap(
  ani_numeric_filtered,
  name = "ANI (%)",
  col = col_fun,
  top_annotation = ha_col,
  left_annotation = ha_row,
  show_row_names = FALSE,
  show_column_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  column_title_gp = gpar(fontsize = 20, face = "bold"),
  heatmap_legend_param = list(
    title = "ANI (%)",
    title_gp = gpar(fontsize = 16),
    labels_gp = gpar(fontsize = 14),
    direction = "horizontal",
    title_position = "lefttop"
  ),
  width = unit(20, "cm"),   # Increased width
  height = unit(16, "cm")   # Increased height
)

# --- Draw heatmap with increased top padding
draw(ht,
     heatmap_legend_side = "bottom",
     annotation_legend_side = "right",
     padding = unit(c(38, 10, 30, 20), "mm"),  # MODIFIED THIS LINE
     show_heatmap_legend = TRUE,
     show_annotation_legend = TRUE)

# --- Create custom species legend with smaller fonts and better spacing
species_labels <- list(
  expression(italic("C. lanienae")),
  expression(italic("C. vicugnae")),
  expression(italic("C. sp. 017506845")),
  expression(italic("C. sp. 017646085")),
  expression(italic("C. infans")),
  expression(italic("C. sp. 900539255")),
  expression(italic("C. troglodytis")),
  expression("Other "*italic("Campylobacter"))
)

# Calculate legend position - top right corner with offset
legend_x <- unit(0.85, "npc")
legend_y <- unit(0.80, "npc")  # Moved down slightly
legend_width <- unit(3.2, "cm")
legend_height <- unit(2.8, "cm")

# Draw legend title
grid.text(
  "Species",
  x = legend_x,
  y = legend_y + unit(1.2, "cm"),  # Adjusted title position
  gp = gpar(fontsize = 12, fontface = "bold"),  # Smaller title
  just = "center"
)

# Draw legend items with better spacing
for (i in 1:8) {
  y_pos <- legend_y + unit(1.0 - 0.4 * i, "cm")  # Increased vertical spacing
  
  # Draw color square
  grid.rect(
    x = legend_x - unit(1.1, "cm"),  # Adjusted position
    y = y_pos,
    width = unit(0.35, "cm"),  # Smaller squares
    height = unit(0.35, "cm"),
    just = "center",
    gp = gpar(fill = species_col[i], col = "black", lwd = 0.5)
  )
  
  # Draw species name with smaller font
  grid.text(
    species_labels[[i]],
    x = legend_x - unit(0.8, "cm"),  # Adjusted position
    y = y_pos,
    just = "left",
    gp = gpar(fontsize = 10)  # Smaller font size
  )
}

########### Final version:

# --- Load required libraries
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)

# Suppress ComplexHeatmap message about RStudio IDE plot rendering
ht_opt$message = FALSE

# --- Load FastANI results
ani_data <- read.table("/Users/valter/Downloads/R/Campy_Nat/fastani_results_2.tsv",
                       header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(ani_data) <- c("query", "reference", "ani", "fragments_aligned", "total_fragments")

# Remove paths from filenames
ani_data$query <- basename(ani_data$query)
ani_data$reference <- basename(ani_data$reference)

# --- Build symmetric ANI matrix
genomes <- unique(c(ani_data$query, ani_data$reference))
ani_matrix <- matrix(NA, nrow = length(genomes), ncol = length(genomes),
                     dimnames = list(genomes, genomes))
for (i in 1:nrow(ani_data)) {
  q <- ani_data$query[i]
  r <- ani_data$reference[i]
  val <- ani_data$ani[i]
  ani_matrix[q, r] <- val
  ani_matrix[r, q] = val
}
diag(ani_matrix) <- 100
ani_numeric <- as.matrix(ani_matrix)
mode(ani_numeric) <- "numeric"

# --- Load and process metadata
metadata <- read_csv("/Users/valter/Downloads/R/Campy_Nat/metadata.csv", show_col_types = FALSE) %>%
  rename(Path = ...1) %>%
  mutate(Filename = basename(Path))

# --- Define specific MAGs
your_mags <- c(
  "maxbin.030.go30.fa",
  "maxbin.327.ca.fa",
  "bin.156.hh15.fa",
  "11.gh06.fa",
  "160_sub.gw.fa",
  "maxbin.082_sub.hc18.fa",
  "18.gh.fa",
  "228_sub.gh.fa"
)

# --- Filter metadata
metadata_filtered <- metadata %>%
  filter(Type == "Ref" | Filename %in% your_mags) %>%
  filter(Filename != "GCF_002139055.1_ASM213905v1_genomic.fa") %>%
  mutate(`Human/NHP` = case_when(
    Filename == "maxbin.030.go30.fa" ~ "Goat",
    Filename == "maxbin.327.ca.fa" ~ "Cattle",
    TRUE ~ `Human/NHP`
  )) %>%
  mutate(Species = case_when(
    Filename == "GCF_002139235.1_ASM213923v1_genomic.fa" ~ "C. lanienae",
    Filename == "GCF_002139825.2_ASM213982v2_genomic.fa" ~ "C. vicugnae",
    Filename == "GCA_017506845.1_ASM1750684v1_genomic.fa" ~ "C. sp. 017506845",
    Filename == "GCF_937896755.1_SRR6425761_bin.145_CONCOCT_v1.1_MAG_genomic.fa" ~ "C. sp. 017646085",
    Filename == "GCA_963591955.1_H07622-L1_cleanbin_000012_GreatApes_genomic.fa" ~ "Ca. C. infans",
    Filename == "GCF_013416015.1_ASM1341601v1_genomic.fa" ~ "Ca. C. infans",
    Filename == "maxbin.082_sub.hc18.fa" ~ "Ca. C. infans",
    Filename == "bin.156.hh15.fa" ~ "C. sp. 900539255",
    Filename == "maxbin.030.go30.fa" ~ "C. vicugnae",
    Filename == "maxbin.327.ca.fa" ~ "C. sp. 017646085",
    Filename == "GCF_006864425.1_ASM686442v1_genomic.fa" ~ "C. troglodytis",
    TRUE ~ "Other Campylobacter"
  )) %>%
  # Update Type column for legend clarity
  mutate(Type = case_when(
    Type == "MAG" ~ "MAGs from this study",
    Type == "Ref" ~ "Publicly available",
    TRUE ~ Type
  ))

# --- Filter ANI matrix
ani_numeric_filtered <- ani_numeric[
  rownames(ani_numeric) %in% metadata_filtered$Filename,
  colnames(ani_numeric) %in% metadata_filtered$Filename
]

# --- Verify MAG presence
cat("\nMAGs present in heatmap:",
    sum(rownames(ani_numeric_filtered) %in% your_mags), "/", length(your_mags), "\n")
cat("Missing MAGs:",
    setdiff(your_mags, rownames(ani_numeric_filtered)), "\n")

# --- Match metadata to matrix
ani_filenames <- rownames(ani_numeric_filtered)
metadata_matched <- metadata_filtered %>%
  filter(Filename %in% ani_filenames) %>%
  arrange(match(Filename, ani_filenames)) %>%
  mutate(`Human/NHP` = ifelse(is.na(`Human/NHP`), "Others", `Human/NHP`))

# --- Define color scales
type_col <- c("MAGs from this study" = "#000000", "Publicly available" = "#f3f6f4")

host_categories <- sort(unique(metadata_matched$`Human/NHP`))
host_col <- setNames(scales::hue_pal()(length(host_categories)), host_categories)
host_col["Human"] <- "#0d83c7"
host_col["NHP"] <- "darkgreen"
host_col["Others"] <- "#f3f6f4"
host_col["Goat"] <- "#f1c232"
host_col["Cattle"] <- "#e69138"

species_col <- c(
  "C. lanienae" = "#990000",
  "C. vicugnae" = "#cc0000",
  "C. sp. 017506845" = "#e06666",
  "C. sp. 017646085" = "#ea9999",
  "Ca. C. infans" = "#45818e",
  "C. sp. 900539255" = "#d9ead3",
  "C. troglodytis" = "#b3de69",
  "Other Campylobacter" = "#f3f6f4"
)
col_fun <- colorRamp2(c(70, 85, 100), c("#f2e6ff", "#b3cde3", "#6a3d9a"))

# --- Create annotations
ha_col <- HeatmapAnnotation(
  `Genome source` = metadata_matched$Type,
  Host = metadata_matched$`Human/NHP`,
  Species = metadata_matched$Species,
  col = list(
    `Genome source` = type_col,
    Host = host_col,
    Species = species_col
  ),
  annotation_name_side = "left",
  annotation_name_rot = 0,
  gap = unit(2, "mm"),
  annotation_name_gp = gpar(fontsize = 12),
  annotation_legend_param = list(
    `Genome source` = list(title = "Genome source", title_gp = gpar(fontsize = 14), labels_gp = gpar(fontsize = 12)),
    Host = list(title = "Host", title_gp = gpar(fontsize = 14), labels_gp = gpar(fontsize = 12)),
    Species = list(show = FALSE)
  ),
  na_col = "white"
)
ha_row <- rowAnnotation(
  `Genome source` = metadata_matched$Type,
  Host = metadata_matched$`Human/NHP`,
  Species = metadata_matched$Species,
  col = list(
    `Genome source` = type_col,
    Host = host_col,
    Species = species_col
  ),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  na_col = "white"
)

# --- Create heatmap with larger size
ht <- Heatmap(
  ani_numeric_filtered,
  name = "ANI (%)",
  col = col_fun,
  top_annotation = ha_col,
  left_annotation = ha_row,
  show_row_names = FALSE,
  show_column_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  column_title_gp = gpar(fontsize = 20, face = "bold"),
  heatmap_legend_param = list(
    title = "ANI (%)",
    title_gp = gpar(fontsize = 16),
    labels_gp = gpar(fontsize = 14),
    direction = "horizontal",
    title_position = "lefttop"
  ),
  width = unit(20, "cm"),
  height = unit(16, "cm")
)

# --- Define output file path and dimensions
output_dir <- "/Users/valter/Downloads/R/Campy_Nat/" # Make sure this directory exists
output_filename <- "heatmap_Campy_Nat_legend_shifted_left.png" # Changed filename again
output_filepath <- paste0(output_dir, output_filename)

# Start PNG device with increased width to give more overall canvas
png(filename = output_filepath,
    width = 38, # Kept width at 38 cm
    height = 25, # Kept height at 25 cm
    units = "cm",
    res = 300) # Resolution (dots per inch) for better quality

# --- Draw heatmap with increased left padding
draw(ht,
     heatmap_legend_side = "bottom",
     annotation_legend_side = "right",
     padding = unit(c(50, 70, 30, 50), "mm"), # Padding remains the same as last successful shift
     show_heatmap_legend = TRUE,
     show_annotation_legend = TRUE)

# --- Create custom species legend with smaller fonts and better spacing
species_labels <- list(
  expression(italic("C. lanienae")),
  expression(italic("C. vicugnae")),
  expression("C. sp. 017506845"),        # MODIFIED: Removed italic()
  expression("C. sp. 017646085"),        # MODIFIED: Removed italic()
  expression(italic("Ca. C. infans")),
  expression("C. sp. 900539255"),        # MODIFIED: Removed italic()
  expression(italic("C. troglodytis")),
  expression("Other "*italic("Campylobacter"))
)

# Calculate legend position - top right corner with offset
# Shifted legend_x further to the left (e.g., from 0.97 to 0.88 or 0.85)
legend_x <- unit(0.88, "npc") # MODIFIED: Shifted custom legend to the left
legend_y <- unit(0.90, "npc") # Kept high up
legend_width <- unit(3.2, "cm")
legend_height <- unit(2.8, "cm")

# Draw legend title
grid.text(
  "Species",
  x = legend_x, # Uses updated legend_x
  y = legend_y + unit(1.2, "cm"),
  gp = gpar(fontsize = 12, fontface = "bold"),
  just = "center"
)

# Draw legend items with better spacing
for (i in 1:8) {
  y_pos <- legend_y + unit(1.0 - 0.4 * i, "cm")
  
  # Draw color square
  grid.rect(
    x = legend_x - unit(1.1, "cm"), # Uses updated legend_x
    y = y_pos,
    width = unit(0.35, "cm"),
    height = unit(0.35, "cm"),
    just = "center",
    gp = gpar(fill = species_col[i], col = "black", lwd = 0.5)
  )
  
  # Draw species name with smaller font
  grid.text(
    species_labels[[i]],
    x = legend_x - unit(0.8, "cm"), # Uses updated legend_x
    y = y_pos,
    just = "left",
    gp = gpar(fontsize = 10)
  )
}

# Stop PNG device
dev.off()

cat(paste0("\nHeatmap saved to: ", output_filepath, "\n"))


### SAVE IT IN A PDF HIGH QUALITY FORMAT:


########### Final version:

# --- Load required libraries
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)

# Suppress ComplexHeatmap message about RStudio IDE plot rendering
ht_opt$message = FALSE

# --- Load FastANI results
ani_data <- read.table("/Users/valter/Downloads/R/Campy_Nat/fastani_results_2.tsv",
                       header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(ani_data) <- c("query", "reference", "ani", "fragments_aligned", "total_fragments")

# Remove paths from filenames
ani_data$query <- basename(ani_data$query)
ani_data$reference <- basename(ani_data$reference)

# --- Build symmetric ANI matrix
genomes <- unique(c(ani_data$query, ani_data$reference))
ani_matrix <- matrix(NA, nrow = length(genomes), ncol = length(genomes),
                     dimnames = list(genomes, genomes))
for (i in 1:nrow(ani_data)) {
  q <- ani_data$query[i]
  r <- ani_data$reference[i]
  val <- ani_data$ani[i]
  ani_matrix[q, r] <- val
  ani_matrix[r, q] = val
}
diag(ani_matrix) <- 100
ani_numeric <- as.matrix(ani_matrix)
mode(ani_numeric) <- "numeric"

# --- Load and process metadata
metadata <- read_csv("/Users/valter/Downloads/R/Campy_Nat/metadata.csv", show_col_types = FALSE) %>%
  rename(Path = ...1) %>%
  mutate(Filename = basename(Path))

# --- Define specific MAGs
your_mags <- c(
  "maxbin.030.go30.fa",
  "maxbin.327.ca.fa",
  "bin.156.hh15.fa",
  "11.gh06.fa",
  "160_sub.gw.fa",
  "maxbin.082_sub.hc18.fa",
  "18.gh.fa",
  "228_sub.gh.fa"
)

# --- Filter metadata
metadata_filtered <- metadata %>%
  filter(Type == "Ref" | Filename %in% your_mags) %>%
  filter(Filename != "GCF_002139055.1_ASM213905v1_genomic.fa") %>%
  mutate(`Human/NHP` = case_when(
    Filename == "maxbin.030.go30.fa" ~ "Goat",
    Filename == "maxbin.327.ca.fa" ~ "Cattle",
    TRUE ~ `Human/NHP`
  )) %>%
  mutate(Species = case_when(
    Filename == "GCF_002139235.1_ASM213923v1_genomic.fa" ~ "C. lanienae",
    Filename == "GCF_002139825.2_ASM213982v2_genomic.fa" ~ "C. vicugnae",
    Filename == "GCA_017506845.1_ASM1750684v1_genomic.fa" ~ "C. sp. 017506845",
    Filename == "GCF_937896755.1_SRR6425761_bin.145_CONCOCT_v1.1_MAG_genomic.fa" ~ "C. sp. 017646085",
    Filename == "GCA_963591955.1_H07622-L1_cleanbin_000012_GreatApes_genomic.fa" ~ "Ca. C. infans",
    Filename == "GCF_013416015.1_ASM1341601v1_genomic.fa" ~ "Ca. C. infans",
    Filename == "maxbin.082_sub.hc18.fa" ~ "Ca. C. infans",
    Filename == "bin.156.hh15.fa" ~ "C. sp. 900539255",
    Filename == "maxbin.030.go30.fa" ~ "C. vicugnae",
    Filename == "maxbin.327.ca.fa" ~ "C. sp. 017646085",
    Filename == "GCF_006864425.1_ASM686442v1_genomic.fa" ~ "C. troglodytis",
    TRUE ~ "Other Campylobacter"
  )) %>%
  # Update Type column for legend clarity
  mutate(Type = case_when(
    Type == "MAG" ~ "MAGs from this study",
    Type == "Ref" ~ "Publicly available",
    TRUE ~ Type
  ))

# --- Filter ANI matrix
ani_numeric_filtered <- ani_numeric[
  rownames(ani_numeric) %in% metadata_filtered$Filename,
  colnames(ani_numeric) %in% metadata_filtered$Filename
]

# --- Verify MAG presence
cat("\nMAGs present in heatmap:",
    sum(rownames(ani_numeric_filtered) %in% your_mags), "/", length(your_mags), "\n")
cat("Missing MAGs:",
    setdiff(your_mags, rownames(ani_numeric_filtered)), "\n")

# --- Match metadata to matrix
ani_filenames <- rownames(ani_numeric_filtered)
metadata_matched <- metadata_filtered %>%
  filter(Filename %in% ani_filenames) %>%
  arrange(match(Filename, ani_filenames)) %>%
  mutate(`Human/NHP` = ifelse(is.na(`Human/NHP`), "Others", `Human/NHP`))

# --- Define color scales
type_col <- c("MAGs from this study" = "#000000", "Publicly available" = "#f3f6f4")

host_categories <- sort(unique(metadata_matched$`Human/NHP`))
host_col <- setNames(scales::hue_pal()(length(host_categories)), host_categories)
host_col["Human"] <- "#0d83c7"
host_col["NHP"] <- "darkgreen"
host_col["Others"] <- "#f3f6f4"
host_col["Goat"] <- "#f1c232"
host_col["Cattle"] <- "#e69138"

species_col <- c(
  "C. lanienae" = "#990000",
  "C. vicugnae" = "#cc0000",
  "C. sp. 017506845" = "#e06666",
  "C. sp. 017646085" = "#ea9999",
  "Ca. C. infans" = "#45818e",
  "C. sp. 900539255" = "#d9ead3",
  "C. troglodytis" = "#b3de69",
  "Other Campylobacter" = "#f3f6f4"
)
col_fun <- colorRamp2(c(70, 85, 100), c("#f2e6ff", "#b3cde3", "#6a3d9a"))

# --- Create annotations
ha_col <- HeatmapAnnotation(
  `Genome source` = metadata_matched$Type,
  Host = metadata_matched$`Human/NHP`,
  Species = metadata_matched$Species,
  col = list(
    `Genome source` = type_col,
    Host = host_col,
    Species = species_col
  ),
  annotation_name_side = "left",
  annotation_name_rot = 0,
  gap = unit(2, "mm"),
  annotation_name_gp = gpar(fontsize = 12),
  annotation_legend_param = list(
    `Genome source` = list(title = "Genome source", title_gp = gpar(fontsize = 14), labels_gp = gpar(fontsize = 12)),
    Host = list(title = "Host", title_gp = gpar(fontsize = 14), labels_gp = gpar(fontsize = 12)),
    Species = list(show = FALSE)
  ),
  na_col = "white"
)
ha_row <- rowAnnotation(
  `Genome source` = metadata_matched$Type,
  Host = metadata_matched$`Human/NHP`,
  Species = metadata_matched$Species,
  col = list(
    `Genome source` = type_col,
    Host = host_col,
    Species = species_col
  ),
  show_annotation_name = FALSE,
  show_legend = FALSE,
  na_col = "white"
)

# --- Create heatmap with larger size
ht <- Heatmap(
  ani_numeric_filtered,
  name = "ANI (%)",
  col = col_fun,
  top_annotation = ha_col,
  left_annotation = ha_row,
  show_row_names = FALSE,
  show_column_names = FALSE,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  column_title_gp = gpar(fontsize = 20, face = "bold"),
  heatmap_legend_param = list(
    title = "ANI (%)",
    title_gp = gpar(fontsize = 16),
    labels_gp = gpar(fontsize = 14),
    direction = "horizontal",
    title_position = "lefttop"
  ),
  width = unit(20, "cm"),
  height = unit(16, "cm")
)

# --- Define output file path and dimensions
output_dir <- "/Users/valter/Downloads/R/Campy_Nat/" # Make sure this directory exists
# ❗ MODIFIED: New filename for PDF output
output_filename_pdf <- "heatmap_Campy_Nat_final.pdf" 
output_filepath_pdf <- paste0(output_dir, output_filename_pdf)

# -----------------------------------------------------------
# ❗ MODIFIED: Start PDF device for 400 DPI output
# -----------------------------------------------------------
# PDF is a vector format, so DPI is less critical than for PNG,
# but we maintain the dimensions and use the 'res' argument if the device supports it
# (or rely on the vector nature for full quality).
# We specify a large canvas size matching the original PNG block.
pdf(file = output_filepath_pdf,
    width = 38 / 2.54, # Convert cm to inches (38 cm ≈ 14.96 in)
    height = 25 / 2.54, # Convert cm to inches (25 cm ≈ 9.84 in)
    onefile = TRUE # Ensure all output goes to one file
)

# --- Draw heatmap with increased left padding
draw(ht,
     heatmap_legend_side = "bottom",
     annotation_legend_side = "right",
     padding = unit(c(50, 70, 30, 50), "mm"),
     show_heatmap_legend = TRUE,
     show_annotation_legend = TRUE)

# --- Create custom species legend with smaller fonts and better spacing
species_labels <- list(
  expression(italic("C. lanienae")),
  expression(italic("C. vicugnae")),
  expression("C. sp. 017506845"),
  expression("C. sp. 017646085"),
  expression(italic("Ca. C. infans")),
  expression("C. sp. 900539255"),
  expression(italic("C. troglodytis")),
  expression("Other "*italic("Campylobacter"))
)

# Calculate legend position - top right corner with offset
legend_x <- unit(0.88, "npc")
legend_y <- unit(0.90, "npc")
legend_width <- unit(3.2, "cm")
legend_height <- unit(2.8, "cm")

# Draw legend title
grid.text(
  "Species",
  x = legend_x,
  y = legend_y + unit(1.2, "cm"),
  gp = gpar(fontsize = 12, fontface = "bold"),
  just = "center"
)

# Draw legend items with better spacing
for (i in 1:8) {
  y_pos <- legend_y + unit(1.0 - 0.4 * i, "cm")
  
  # Draw color square
  grid.rect(
    x = legend_x - unit(1.1, "cm"),
    y = y_pos,
    width = unit(0.35, "cm"),
    height = unit(0.35, "cm"),
    just = "center",
    gp = gpar(fill = species_col[i], col = "black", lwd = 0.5)
  )
  
  # Draw species name with smaller font
  grid.text(
    species_labels[[i]],
    x = legend_x - unit(0.8, "cm"),
    y = y_pos,
    just = "left",
    gp = gpar(fontsize = 10)
  )
}

# -----------------------------------------------------------
# ❗ MODIFIED: Stop PDF device
# -----------------------------------------------------------
dev.off()

cat(paste0("\nHeatmap saved successfully to: ", output_filepath_pdf, " (PDF format, vector-based)\n"))

# -----------------------------------------------------------
# NOTE: The original PNG save block has been removed to avoid generating two files. 
# If you still need the PNG, re-insert the original PNG block before the PDF block.
# -----------------------------------------------------------
