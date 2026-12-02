#### C. infans vs C. sp900 - CAZy heatmap

# Set working directory
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy')


# --- Load Libraries ---
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(stringr)
library(vegan)
library(pheatmap)
library(viridis)
library(readxl)    # To read Excel metadata
library(ggplot2)
library(reshape2)
library(stats)

# --- Set Working Directory ---
setwd("/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy")

cat("✅ Working directory set.\n")

# --- Load Data ---
dram <- read_tsv("dram_annotations_C_infans_Csp900.tsv")
metadata <- read_excel("metadata_metabolism_2.xlsx") %>%
  rename(
    Genome = Genome,
    Taxonomy = Taxonomy,
    Host = Host,
    Type = Type,
    Completeness = Completeness
  )

cat("✅ Files loaded: DRAM annotations and metadata.\n")

# --- Prepare CAZy Data ---
cazy <- dram %>%
  select(fasta, cazy_id) %>%
  mutate(cazy_id = str_split(cazy_id, "; ")) %>%
  unnest(cazy_id)

cat("✅ CAZy IDs extracted and split.\n")

cazy_tally <- cazy %>%
  mutate(cazy_id = str_remove(cazy_id, "_.*")) %>%
  group_by(fasta, cazy_id) %>%
  tally(name = "hits") %>%
  drop_na()

cat("✅ CAZy tally created.\n")

# --- Merge Metadata (respect Title Case) ---
cazy_meta <- cazy_tally %>%
  left_join(metadata, by = c("fasta" = "Genome")) %>%
  mutate(bin_label = Taxonomy)

cat("✅ Metadata merged.\n")

# --- Create CAZy Matrix ---
cazy_matrix <- cazy_meta %>%
  group_by(cazy_id, bin_label) %>%
  summarise(hits = sum(hits), .groups = "drop") %>%
  pivot_wider(names_from = bin_label, values_from = hits, values_fill = 0) %>%
  arrange(cazy_id) %>%
  column_to_rownames("cazy_id") %>%
  as.matrix()

cat("✅ CAZy matrix created.\n")

# --- Normalize Matrix ---
norm_cazy_matrix <- decostand(cazy_matrix, method = "log", MARGIN = 2)

cat("✅ Matrix normalized using log transformation.\n")

# --- Prepare Heatmap Annotation ---
annotation <- metadata %>%
  filter(Taxonomy %in% colnames(norm_cazy_matrix)) %>%
  select(Taxonomy, Host, Type, Completeness) %>%
  group_by(Taxonomy) %>%
  summarise(
    Host = first(Host),
    Type = first(Type),
    Completeness = first(Completeness),
    .groups = "drop"
  ) %>%
  distinct() %>%
  mutate(Disease = factor(Completeness, 
                          levels = c(0, 1), 
                          labels = c("Not_reported", "Reported"))) %>%
  column_to_rownames("Taxonomy") %>%
  .[colnames(norm_cazy_matrix), , drop = FALSE]

cat("✅ Annotations prepared.\n")

# --- Annotation Colors ---
annotation_colors <- list(
  Host = c(
    Human = "#3d85c6",
    NHP = "#38761d",
    Cattle = "#b45f06",
    Goat = "#f1c232",
    Other = "#eeeeee"
  ),
  Type = setNames(c("black", "#eeeeee"), c("MAG", "Ref")),  # ensure match to actual values
  Completeness = c(
    Not_reported = "#f3f6f4",
    Reported = "#cc0000"
  )
)

# --- Heatmap (GH families only) ---
pheatmap(norm_cazy_matrix[grep("^GH", rownames(norm_cazy_matrix)), ],
         col = viridis(100),
         fontsize = 12,
         fontsize_row = 11,
         annotation_col = annotation,
         annotation_colors = annotation_colors,
         border_color = NA,
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 12)

cat("✅ Heatmap generated.\n")

# --- PRESENCE/ABSENCE ANALYSIS ---
binary_matrix <- cazy_matrix
binary_matrix[binary_matrix > 0] <- 1
binary_matrix <- as.data.frame(binary_matrix)
binary_matrix$cazy_id <- rownames(binary_matrix)

binary_long <- binary_matrix %>%
  pivot_longer(-cazy_id, names_to = "species", values_to = "present")

binary_annotated <- binary_long %>%
  left_join(metadata, by = "species") %>%
  filter(species %in% c("C. infans", "C. sp900539255"))

# Fisher's test per CAZy ID
fisher_results <- binary_annotated %>%
  group_by(cazy_id) %>%
  summarise(
    C_infans_present = sum(present[species == "C. infans"]),
    C_infans_absent = sum(species == "C. infans") - C_infans_present,
    C_sp900_present = sum(present[species == "C. sp900539255"]),
    C_sp900_absent = sum(species == "C. sp900539255") - C_sp900_present,
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(p_value = fisher.test(matrix(c(C_infans_present, C_infans_absent,
                                        C_sp900_present, C_sp900_absent), nrow = 2))$p.value) %>%
  ungroup() %>%
  arrange(p_value)

cat("✅ Fisher's Exact Test complete.\n")
print(fisher_results %>% filter(p_value < 0.05))

# --- ABUNDANCE ANALYSIS (Wilcoxon rank-sum test)


##### TEST 08/10/2025:


# Load required packages
library(readxl)
library(dplyr)
library(tidyr)
library(pheatmap)
library(tibble)
library(grid)
library(stringr)
library(readr)
library(vegan) # Needed for decostand
library(viridis) # Needed for color palette

# Set working directory (Please ensure this directory exists!)
setwd('/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy')
cat("✅ Working directory set.\n")

# --- Load Data ---
dram <- read_tsv("dram_annotations_C_infans_Csp900.tsv", show_col_types = FALSE)
metadata <- read_excel("metadata_metabolism_2.xlsx") %>%
  rename(
    Genome = Genome,
    Taxonomy = Taxonomy,
    Host = Host,
    Type = Type, # Assuming this column contains 'MAGs from this study' and 'Other'
    Completeness = Completeness
  )
cat("✅ Files loaded: DRAM annotations and metadata.\n")

# ==============================================================================
# 1. Data Preparation and Cleaning
# ==============================================================================

# ❗ MODIFICATION 1: Rename "Other" to "Publicly available" in metadata ❗
metadata <- metadata %>%
  mutate(
    Type = case_when(
      Type == "Other" ~ "Publicly available",
      TRUE ~ Type
    )
  )

# --- Prepare CAZy Data ---
cazy <- dram %>%
  select(fasta, cazy_id) %>%
  mutate(cazy_id = str_split(cazy_id, "; ")) %>%
  unnest(cazy_id) %>%
  drop_na(cazy_id)

cazy_tally <- cazy %>%
  mutate(cazy_id = str_remove(cazy_id, "_.*")) %>%
  group_by(fasta, cazy_id) %>%
  tally(name = "hits") %>%
  drop_na()

# --- Merge Metadata (respect Title Case) ---
cazy_meta <- cazy_tally %>%
  left_join(metadata, by = c("fasta" = "Genome")) %>%
  mutate(bin_label = Taxonomy) %>%
  drop_na(bin_label) # Drop rows where no metadata/Taxonomy was found

# --- Create CAZy Matrix ---
cazy_matrix <- cazy_meta %>%
  group_by(cazy_id, bin_label) %>%
  summarise(hits = sum(hits), .groups = "drop") %>%
  pivot_wider(names_from = bin_label, values_from = hits, values_fill = 0) %>%
  arrange(cazy_id) %>%
  column_to_rownames("cazy_id") %>%
  as.matrix()

# --- Normalize Matrix ---
norm_cazy_matrix <- decostand(cazy_matrix, method = "log", MARGIN = 2)

# ==============================================================================
# 2. Annotation Table and Colors
# ==============================================================================

# --- Prepare Heatmap Annotation ---
annotation <- metadata %>%
  filter(Taxonomy %in% colnames(norm_cazy_matrix)) %>%
  select(Taxonomy, Host, Type, Completeness) %>%
  group_by(Taxonomy) %>%
  summarise(
    Host = first(Host),
    Type = first(Type), # Will now contain 'MAGs from this study' and 'Publicly available'
    Completeness = first(Completeness),
    .groups = "drop"
  ) %>%
  distinct() %>%
  # We don't need the 'Disease' line that was causing issues earlier.
  column_to_rownames("Taxonomy") %>%
  .[colnames(norm_cazy_matrix), , drop = FALSE]

cat("✅ Annotations prepared.\n")

# --- Annotation Colors ---
annotation_colors <- list(
  Host = c(
    Human = "#3d85c6",
    NHP = "#38761d",
    Cattle = "#b45f06",
    Goat = "#f1c232",
    Other = "#eeeeee"
  ),
  # ❗ CORRECTION: Names now match the values in the 'Type' column ❗
  Type = c(
    "MAGs from this study" = "black",  
    "Publicly available" = "#eeeeee"  # Corrected from 'Other'
  ),
  # The Completeness structure will likely need a continuous color scale, 
  # but to avoid errors, we'll keep it simple for now if the values are numeric.
  # If Completeness is supposed to be categorical, the colors must be defined here:
  # Completeness = c(...)
  NULL 
)

# ==============================================================================
# 3. Draw and Save Heatmap (GH families only - PDF)
# ==============================================================================

# ❗ CORRECTED: Removed 'units = "in"' ❗
pdf("Dram_heatmap_Cazy_GH_plot.pdf", width = 12, height = 8) 

pheatmap(norm_cazy_matrix[grep("^GH", rownames(norm_cazy_matrix)), ],
         col = viridis(100),
         fontsize = 12,
         fontsize_row = 11,
         annotation_col = annotation,
         annotation_colors = annotation_colors,
         border_color = NA,
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 12)

dev.off()
cat("\n✅ Main Heatmap saved as 'Dram_heatmap_Cazy_GH_plot.pdf'.\n")

# ==============================================================================
# 4. Generate Separate Annotation Legends (PDF 400 DPI)
# ==============================================================================

# Function to create annotation legends using PDF device
create_annotation_legend <- function(title, colors, filename, dpi = 400) {
  n_items <- length(colors)
  item_height <- 0.25
  title_space <- 0.35
  top_padding <- 0.2
  bottom_padding <- 0.2
  total_height <- n_items * item_height + title_space + top_padding + bottom_padding
  
  # ❗ CORRECTION: Removed 'units' argument ❗
  pdf(filename, width = 5, height = total_height)
  
  pushViewport(viewport(
    x = unit(0.05, "npc"), y = unit(1, "npc"), width = unit(0.95, "npc"), 
    height = unit(0.95, "npc"), just = c("left", "top")
  ))
  
  grid.text(title, x = unit(0.1, "npc"), 
            y = unit(1, "npc") - unit(top_padding, "in"),
            just = c("left", "top"), gp = gpar(fontface = "bold", fontsize = 14))
  
  start_y <- unit(1, "npc") - unit(top_padding + title_space, "in")
  
  for (i in seq_along(colors)) {
    y_pos <- start_y - unit((i - 1) * item_height, "in")
    
    grid.rect(x = unit(0.1, "npc"), y = y_pos, width = unit(0.2, "in"), 
              height = unit(0.2, "in"), just = c("left", "center"), 
              gp = gpar(fill = colors[i], col = "black"))
    
    grid.text(names(colors)[i], x = unit(0.1, "npc") + unit(0.25, "in"), y = y_pos,
              just = c("left", "center"), gp = gpar(fontsize = 12))
  }
  
  dev.off()
  message(paste("Optimized legend saved:", filename))
}

# Generate all legends with perfect alignment
create_annotation_legend(
  "Type", # Renamed from "Genome source" for simplicity, using 'Type' column
  annotation_colors$Type,
  "Type_legend.pdf"
)

create_annotation_legend(
  "Host",
  annotation_colors$Host,
  "Host_legend.pdf"
)

# Note: Completeness is complex. Only run if you define colors for its levels/ranges.
# create_annotation_legend(
#   "Completeness",
#   annotation_colors$Completeness,
#   "Completeness_legend.pdf"
# )

message("\nAll necessary plots generated successfully!")






####### TEST

# --- Load Libraries ---
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(stringr)
library(vegan)
library(pheatmap)
library(viridis)
library(readxl)

# --- Set Working Directory ---
setwd("/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy")
cat("✅ Working directory set.\n")

# --- Load Data ---
dram <- read_tsv("dram_annotations_C_infans_Csp900.tsv")
metadata <- read_excel("metadata_metabolism_2.xlsx") %>%
  rename(
    Genome = Genome,
    Type = Type,
    Host = Host,
    Taxonomy = Taxonomy,
    Completeness = Completeness
  )
cat("✅ Files loaded: DRAM annotations and metadata.\n")

# --- Prepare CAZy Data ---
cazy <- dram %>%
  select(fasta, cazy_id) %>%
  mutate(cazy_id = str_split(cazy_id, "; ")) %>%
  unnest(cazy_id)
cat("✅ CAZy IDs extracted and split.\n")

cazy_tally <- cazy %>%
  mutate(cazy_id = str_remove(cazy_id, "_.*")) %>%
  group_by(fasta, cazy_id) %>%
  tally(name = "hits") %>%
  drop_na()
cat("✅ CAZy tally created.\n")

# --- Merge Metadata ---
cazy_meta <- cazy_tally %>%
  left_join(metadata, by = c("fasta" = "Genome")) %>%
  mutate(bin_label = Taxonomy)
cat("✅ Metadata merged.\n")

# --- Create CAZy Matrix ---
cazy_matrix <- cazy_meta %>%
  group_by(cazy_id, bin_label) %>%
  summarise(hits = sum(hits), .groups = "drop") %>%
  pivot_wider(names_from = bin_label, values_from = hits, values_fill = 0) %>%
  arrange(cazy_id) %>%
  column_to_rownames("cazy_id") %>%
  as.matrix()
cat("✅ CAZy matrix created.\n")

# --- Normalize Matrix ---
norm_cazy_matrix <- decostand(cazy_matrix, method = "log", MARGIN = 2)
cat("✅ Matrix normalized using log transformation.\n")

# Prepare Annotation DataFrame using Genome as rownames (unique)
annotation <- metadata %>%
  filter(Genome %in% colnames(norm_cazy_matrix)) %>%
  mutate(
    Species = Taxonomy,  # keep "Species" column to use in annotations
    Completeness = case_when(
      Completeness >= 90 ~ "90-100%",
      Completeness >= 80 ~ "80-90%",
      Completeness >= 70 ~ "70-80%",
      Completeness >= 60 ~ "60-70%",
      Completeness >= 50 ~ "50-60%",
      TRUE ~ "<50%"
    )
  ) %>%
  select(Genome, Host, Type, Species, Completeness) %>%
  column_to_rownames("Genome") %>%
  .[colnames(norm_cazy_matrix), , drop = FALSE]

cat("✅ Annotations prepared (unique rownames).\n")


# --- Define Annotation Colors ---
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
cat("✅ Annotation color scheme defined.\n")

# --- Plot Heatmap (GH families only) ---
pheatmap(norm_cazy_matrix[grep("^GH", rownames(norm_cazy_matrix)), ],
         col = viridis(100),
         fontsize = 12,
         fontsize_row = 11,
         annotation_col = annotation,
         annotation_colors = annotation_colors,
         border_color = NA,
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 12)
cat("✅ Heatmap successfully plotted.\n")



### TEST 3

# --- Load Libraries ---
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(stringr)
library(vegan)
library(pheatmap)
library(viridis)
library(readxl)

# --- Set Working Directory ---
setwd("/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy")
cat("✅ Working directory set.\n")

# --- Load Data ---
dram <- read_tsv("dram_annotations_C_infans_Csp900.tsv")
metadata <- read_excel("metadata_metabolism_2.xlsx") %>%
  rename(
    Genome = Genome,
    Type = Type,
    Host = Host,
    Taxonomy = Taxonomy,
    Completeness = Completeness
  )
cat("✅ Files loaded: DRAM annotations and metadata.\n")

# --- Prepare CAZy Data ---
cazy <- dram %>%
  select(fasta, cazy_id) %>%
  mutate(cazy_id = str_split(cazy_id, "; ")) %>%
  unnest(cazy_id)
cat("✅ CAZy IDs extracted and split.\n")

cazy_tally <- cazy %>%
  mutate(cazy_id = str_remove(cazy_id, "_.*")) %>%
  group_by(fasta, cazy_id) %>%
  tally(name = "hits") %>%
  drop_na()
cat("✅ CAZy tally created.\n")

# --- Merge Metadata ---
cazy_meta <- cazy_tally %>%
  left_join(metadata, by = c("fasta" = "Genome")) %>%
  mutate(bin_label = fasta)  # Keep fasta/genome as unique label
cat("✅ Metadata merged.\n")

# --- Create CAZy Matrix ---
cazy_matrix <- cazy_meta %>%
  group_by(cazy_id, bin_label) %>%
  summarise(hits = sum(hits), .groups = "drop") %>%
  pivot_wider(names_from = bin_label, values_from = hits, values_fill = 0) %>%
  arrange(cazy_id) %>%
  column_to_rownames("cazy_id") %>%
  as.matrix()
cat("✅ CAZy matrix created.\n")

# --- Normalize Matrix ---
norm_cazy_matrix <- decostand(cazy_matrix, method = "log", MARGIN = 2)
cat("✅ Matrix normalized using log transformation.\n")

# --- Prepare Annotation ---
annotation <- metadata %>%
  filter(Genome %in% colnames(norm_cazy_matrix)) %>%
  mutate(
    Species = Taxonomy,
    Completeness = case_when(
      Completeness >= 90 ~ "90-100%",
      Completeness >= 80 ~ "80-90%",
      Completeness >= 70 ~ "70-80%",
      Completeness >= 60 ~ "60-70%",
      Completeness >= 50 ~ "50-60%",
      TRUE ~ "<50%"
    ),
    Type = ifelse(Type == "MAG", "MAGs from this study", "Other")
  ) %>%
  select(Genome, Host, Type, Species, Completeness) %>%
  column_to_rownames("Genome")

# Coerce annotation columns to factors with defined levels
annotation$Type <- factor(annotation$Type, levels = c("MAGs from this study", "Other"))
annotation$Host <- factor(annotation$Host, levels = c("Human", "Gorilla"))
annotation$Species <- factor(annotation$Species, levels = c("C. infans", "C. sp900539255"))
annotation$Completeness <- factor(annotation$Completeness, levels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"))

# Ensure rownames match column names of matrix
annotation <- annotation[colnames(norm_cazy_matrix), , drop = FALSE]

cat("✅ Annotations prepared and coerced to factors.\n")

# --- Define Annotation Colors ---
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
cat("✅ Annotation color scheme defined.\n")

# --- Plot Heatmap (GH families only) ---
pheatmap(norm_cazy_matrix[grep("^GH", rownames(norm_cazy_matrix)), ],
         col = viridis(100),
         fontsize = 12,
         fontsize_row = 11,
         annotation_col = annotation,
         annotation_colors = annotation_colors,
         border_color = NA,
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 12)
cat("✅ Heatmap successfully plotted with strip lines.\n")

###### TEST 4 Gem

# --- Load Libraries ---
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(stringr)
library(vegan)
library(pheatmap)
library(viridis)
library(readxl)

# --- Set Working Directory ---
setwd("/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy")
cat("✅ Working directory set.\n")

# --- Load Data ---
dram <- read_tsv("dram_annotations_C_infans_Csp900.tsv")
metadata <- read_excel("metadata_metabolism_2.xlsx") %>%
  rename(
    Genome = Genome,
    Type = Type,
    Host = Host,
    Taxonomy = Taxonomy,
    Completeness = Completeness
  )
cat("✅ Files loaded: DRAM annotations and metadata.\n")

# --- DEBUGGING: Inspect raw metadata after loading ---
print("--- Debugging Raw Metadata ---")
print("Unique values in raw metadata$Type:")
print(unique(metadata$Type)) # Expecting: "MAGs from this study", "Other"
print("Unique values in raw metadata$Taxonomy:")
print(unique(metadata$Taxonomy)) # Expecting: "Campylobacter sp900539255", "Campylobacter infans"
print("Number of NAs in raw metadata$Taxonomy:")
print(sum(is.na(metadata$Taxonomy)))
print("--- End Debugging Raw Metadata ---\n")

# --- Prepare CAZy Data ---
cazy <- dram %>%
  select(fasta, cazy_id) %>%
  mutate(cazy_id = str_split(cazy_id, "; ")) %>%
  unnest(cazy_id)
cat("✅ CAZy IDs extracted and split.\n")

cazy_tally <- cazy %>%
  mutate(cazy_id = str_remove(cazy_id, "_.*")) %>%
  group_by(fasta, cazy_id) %>%
  tally(name = "hits") %>%
  drop_na()
cat("✅ CAZy tally created.\n")

# --- Merge Metadata ---
cazy_meta <- cazy_tally %>%
  left_join(metadata, by = c("fasta" = "Genome")) %>%
  mutate(bin_label = fasta)  # Keep fasta/genome as unique label
cat("✅ Metadata merged.\n")

# --- Create CAZy Matrix ---
cazy_matrix <- cazy_meta %>%
  group_by(cazy_id, bin_label) %>%
  summarise(hits = sum(hits), .groups = "drop") %>%
  pivot_wider(names_from = bin_label, values_from = hits, values_fill = 0) %>%
  arrange(cazy_id) %>%
  column_to_rownames("cazy_id") %>%
  as.matrix()
cat("✅ CAZy matrix created.\n")

# --- Normalize Matrix ---
norm_cazy_matrix <- decostand(cazy_matrix, method = "log", MARGIN = 2)
cat("✅ Matrix normalized using log transformation.\n")

# --- Prepare Annotation ---
annotation <- metadata %>%
  filter(Genome %in% colnames(norm_cazy_matrix)) %>%
  mutate(
    # FIX for Species: Use the full "Campylobacter" prefix in str_detect
    Species = case_when(
      str_detect(Taxonomy, "Campylobacter infans") ~ "C. infans", # Match full name
      str_detect(Taxonomy, "Campylobacter sp900539255") ~ "C. sp900539255", # Match full name
      TRUE ~ NA_character_ # Assign NA if it doesn't match these specific species
    ),
    Completeness = case_when(
      Completeness >= 90 ~ "90-100%",
      Completeness >= 80 ~ "80-90%",
      Completeness >= 70 ~ "70-80%",
      Completeness >= 60 ~ "60-70%",
      Completeness >= 50 ~ "50-60%",
      TRUE ~ "<50%"
    ),
    # FIX for Type: The raw 'Type' column already has the desired strings.
    # We can directly use it, or if you want to be explicit, map it.
    # Since your raw `Type` already contained "MAGs from this study" and "Other",
    # we can simply assign it directly from the `Type` column.
    Type = Type # Use the Type column directly as its values are already clean
    # If you still wanted to map, it would be:
    # Type = case_when(
    #   Type == "MAGs from this study" ~ "MAGs from this study",
    #   Type == "Other" ~ "Other",
    #   TRUE ~ NA_character_ # Handle any unexpected values
    # )
  ) %>%
  select(Genome, Host, Type, Species, Completeness) %>%
  column_to_rownames("Genome")

# Coerce annotation columns to factors with defined levels
# This step is crucial and will turn non-matching values into NAs,
# which is why the `mutate` step above is important.
annotation$Type <- factor(annotation$Type, levels = c("MAGs from this study", "Other"))
annotation$Host <- factor(annotation$Host, levels = c("Human", "Gorilla"))
annotation$Species <- factor(annotation$Species, levels = c("C. infans", "C. sp900539255")) # These are your desired shortened labels
annotation$Completeness <- factor(annotation$Completeness, levels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"))

# Ensure rownames match column names of matrix
# This line is correct and essential for pheatmap to map annotations.
annotation <- annotation[colnames(norm_cazy_matrix), , drop = FALSE]

cat("✅ Annotations prepared and coerced to factors.\n")

# --- DEBUGGING: Inspect annotation dataframe *after* preparation and filtering ---
print("--- Debugging Final Annotation Data ---")
print(str(annotation)) # Check data types and levels
print(summary(annotation)) # Get counts for each level (crucial: check non-zero counts)
print("Unique values in annotation$Type (should match levels or be a subset):")
print(unique(annotation$Type))
print("Unique values in annotation$Species (should match levels or be a subset):")
print(unique(annotation$Species))
print("Are rownames of annotation identical to colnames of norm_cazy_matrix?")
print(all(rownames(annotation) == colnames(norm_cazy_matrix)))
print("--- End Debugging Final Annotation Data ---\n")

# --- Define Annotation Colors ---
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
    "C. infans" = "#45818e", # Matches the "C. infans" label you want for the plot
    "C. sp900539255" = "#d9ead3" # Matches the "C. sp900539255" label you want for the plot
  ),
  Completeness = c(
    "50-60%" = "#ead1dc",
    "60-70%" = "#d5a6bd",
    "70-80%" = "#c27ba0",
    "80-90%" = "#a64d79",
    "90-100%" = "#741b47"
  )
)
cat("✅ Annotation color scheme defined.\n")

# --- Plot Heatmap (GH families only) ---
pheatmap(norm_cazy_matrix[grep("^GH", rownames(norm_cazy_matrix)), ],
         col = viridis(100),
         fontsize = 12,
         fontsize_row = 11,
         annotation_col = annotation,
         annotation_colors = annotation_colors,
         border_color = NA,
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 12)
cat("✅ Heatmap successfully plotted with strip lines.\n")

########## Second plot:

# --- Reorder annotation and matrix for desired grouping (if you disable clustering) ---
# First, sort the annotation dataframe by Species (and then maybe by Host or Completeness)
annotation_ordered <- annotation[order(annotation$Species, annotation$Host, annotation$Completeness), ]

# Then, reorder the columns of the normalized matrix to match the annotation order
norm_cazy_matrix_ordered <- norm_cazy_matrix[, rownames(annotation_ordered)]

# --- Plot Heatmap (GH families only) with no column clustering ---
pheatmap(norm_cazy_matrix_ordered[grep("^GH", rownames(norm_cazy_matrix_ordered)), ],
         col = viridis(100),
         fontsize = 12,
         fontsize_row = 11,
         annotation_col = annotation_ordered, # Use the ordered annotation
         annotation_colors = annotation_colors,
         border_color = NA,
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 12,
         cluster_cols = FALSE # <<< IMPORTANT: Disable column clustering
)
cat("✅ Heatmap successfully plotted with strip lines and manual ordering.\n")


################################################################################
################################################################################
################################################################################


# --- Load Libraries ---
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(stringr)
library(vegan)
library(pheatmap)
library(viridis)
library(readxl)

# --- Set Working Directory ---
setwd("/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy")
cat("✅ Working directory set.\n")

# --- Load Data ---
dram <- read_tsv("dram_annotations_C_infans_Csp900.tsv")
metadata <- read_excel("metadata_metabolism_2.xlsx") %>%
  rename(
    Genome = Genome,
    Type = Type,
    Host = Host,
    Taxonomy = Taxonomy,
    Completeness = Completeness
  )
cat("✅ Files loaded: DRAM annotations and metadata.\n")

# --- DEBUGGING: Inspect raw metadata after loading ---
print("--- Debugging Raw Metadata ---")
print("Unique values in raw metadata$Type:")
print(unique(metadata$Type))
print("Unique values in raw metadata$Taxonomy:")
print(unique(metadata$Taxonomy))
print("Number of NAs in raw metadata$Taxonomy:")
print(sum(is.na(metadata$Taxonomy)))
print("--- End Debugging Raw Metadata ---\n")

# --- Prepare CAZy Data ---
cazy <- dram %>%
  select(fasta, cazy_id) %>%
  mutate(cazy_id = str_split(cazy_id, "; ")) %>%
  unnest(cazy_id)
cat("✅ CAZy IDs extracted and split.\n")

cazy_tally <- cazy %>%
  mutate(cazy_id = str_remove(cazy_id, "_.*")) %>%
  group_by(fasta, cazy_id) %>%
  tally(name = "hits") %>%
  drop_na()
cat("✅ CAZy tally created.\n")

# --- Merge Metadata ---
cazy_meta <- cazy_tally %>%
  left_join(metadata, by = c("fasta" = "Genome")) %>%
  mutate(bin_label = fasta)  # Keep fasta/genome as unique label
cat("✅ Metadata merged.\n")

# --- Create CAZy Matrix ---
cazy_matrix <- cazy_meta %>%
  group_by(cazy_id, bin_label) %>%
  summarise(hits = sum(hits), .groups = "drop") %>%
  pivot_wider(names_from = bin_label, values_from = hits, values_fill = 0) %>%
  arrange(cazy_id) %>%
  column_to_rownames("cazy_id") %>%
  as.matrix()
cat("✅ CAZy matrix created.\n")

# --- Normalize Matrix ---
norm_cazy_matrix <- decostand(cazy_matrix, method = "log", MARGIN = 2)
cat("✅ Matrix normalized using log transformation.\n")

# --- Prepare Annotation ---
annotation <- metadata %>%
  filter(Genome %in% colnames(norm_cazy_matrix)) %>%
  mutate(
    Species = case_when(
      str_detect(Taxonomy, "Campylobacter infans") ~ "C. infans",
      str_detect(Taxonomy, "Campylobacter sp900539255") ~ "C. sp900539255",
      TRUE ~ NA_character_
    ),
    Completeness = case_when(
      Completeness >= 90 ~ "90-100%",
      Completeness >= 80 ~ "80-90%",
      Completeness >= 70 ~ "70-80%",
      Completeness >= 60 ~ "60-70%",
      Completeness >= 50 ~ "50-60%",
      TRUE ~ "<50%"
    ),
    Type = Type # Directly use Type from metadata as its values are correct
  ) %>%
  select(Genome, Host, Type, Species, Completeness) %>%
  column_to_rownames("Genome")

# Coerce annotation columns to factors with defined levels
annotation$Type <- factor(annotation$Type, levels = c("MAGs from this study", "Other"))
annotation$Host <- factor(annotation$Host, levels = c("Human", "Gorilla"))
annotation$Species <- factor(annotation$Species, levels = c("C. infans", "C. sp900539255"))
annotation$Completeness <- factor(annotation$Completeness, levels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"))

# Ensure rownames match column names of matrix
annotation <- annotation[colnames(norm_cazy_matrix), , drop = FALSE]

cat("✅ Annotations prepared and coerced to factors.\n")

# --- DEBUGGING: Inspect annotation dataframe *after* preparation and filtering ---
print("--- Debugging Final Annotation Data ---")
print(str(annotation))
print(summary(annotation))
print("Unique values in annotation$Type (should match levels or be a subset):")
print(unique(annotation$Type))
print("Unique values in annotation$Species (should match levels or be a subset):")
print(unique(annotation$Species))
print("Are rownames of annotation identical to colnames of norm_cazy_matrix?")
print(all(rownames(annotation) == colnames(norm_cazy_matrix)))
print("--- End Debugging Final Annotation Data ---\n")

# --- Define Annotation Colors ---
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
cat("✅ Annotation color scheme defined.\n")

# --- Plot Heatmap (GH families only) ---
# Create a color ramp function for the heatmap cells
custom_heatmap_colors <- colorRampPalette(c("#FFF2CC", "#990000"))(100)

pheatmap(norm_cazy_matrix[grep("^GH", rownames(norm_cazy_matrix)), ],
         col = custom_heatmap_colors, # Use the new custom color ramp
         fontsize = 12,
         fontsize_row = 11,
         annotation_col = annotation,
         annotation_colors = annotation_colors,
         border_color = "grey", # <<< Add border to make cells distinct squares
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 12
)
cat("✅ Heatmap successfully plotted with strip lines.\n")

# --- Note on Scale Bar Title ---
# pheatmap does not have a direct argument to add a title to the continuous
# color scale bar. The values displayed are log-transformed hits.
# Suggested titles for your figure caption or accompanying text:
# - "Log(GH Copies)"
# - "Log(GH Hits)"
# Choose the one that best reflects your data's interpretation.


################### ADJUSTING THE SCALE BAR ####################################

# --- Load Libraries ---
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(stringr)
library(vegan)
library(pheatmap)
library(viridis)
library(readxl)

# --- Set Working Directory ---
setwd("/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy")
cat("✅ Working directory set.\n")

# --- Load Data ---
dram <- read_tsv("dram_annotations_C_infans_Csp900.tsv")
metadata <- read_excel("metadata_metabolism_2.xlsx") %>%
  rename(
    Genome = Genome,
    Type = Type,
    Host = Host,
    Taxonomy = Taxonomy,
    Completeness = Completeness
  )
cat("✅ Files loaded: DRAM annotations and metadata.\n")

# --- DEBUGGING: Inspect raw metadata after loading ---
print("--- Debugging Raw Metadata ---")
print("Unique values in raw metadata$Type:")
print(unique(metadata$Type))
print("Unique values in raw metadata$Taxonomy:")
print(unique(metadata$Taxonomy))
print("Number of NAs in raw metadata$Taxonomy:")
print(sum(is.na(metadata$Taxonomy)))
print("--- End Debugging Raw Metadata ---\n")

# --- Prepare CAZy Data ---
cazy <- dram %>%
  select(fasta, cazy_id) %>%
  mutate(cazy_id = str_split(cazy_id, "; ")) %>%
  unnest(cazy_id)
cat("✅ CAZy IDs extracted and split.\n")

cazy_tally <- cazy %>%
  mutate(cazy_id = str_remove(cazy_id, "_.*")) %>%
  group_by(fasta, cazy_id) %>%
  tally(name = "hits") %>%
  drop_na()
cat("✅ CAZy tally created.\n")

# --- Merge Metadata ---
cazy_meta <- cazy_tally %>%
  left_join(metadata, by = c("fasta" = "Genome")) %>%
  mutate(bin_label = fasta)  # Keep fasta/genome as unique label
cat("✅ Metadata merged.\n")

# --- Create CAZy Matrix ---
cazy_matrix <- cazy_meta %>%
  group_by(cazy_id, bin_label) %>%
  summarise(hits = sum(hits), .groups = "drop") %>%
  pivot_wider(names_from = bin_label, values_from = hits, values_fill = 0) %>%
  arrange(cazy_id) %>%
  column_to_rownames("cazy_id") %>%
  as.matrix()
cat("✅ CAZy matrix created.\n")

# --- Normalize Matrix ---
norm_cazy_matrix <- decostand(cazy_matrix, method = "log", MARGIN = 2)
cat("✅ Matrix normalized using log transformation.\n")

# --- Prepare Annotation ---
annotation <- metadata %>%
  filter(Genome %in% colnames(norm_cazy_matrix)) %>%
  mutate(
    Species = case_when(
      str_detect(Taxonomy, "Campylobacter infans") ~ "C. infans",
      str_detect(Taxonomy, "Campylobacter sp900539255") ~ "C. sp900539255",
      TRUE ~ NA_character_
    ),
    Completeness = case_when(
      Completeness >= 90 ~ "90-100%",
      Completeness >= 80 ~ "80-90%",
      Completeness >= 70 ~ "70-80%",
      Completeness >= 60 ~ "60-70%",
      Completeness >= 50 ~ "50-60%",
      TRUE ~ "<50%"
    ),
    Type = Type
  ) %>%
  select(Genome, Host, Type, Species, Completeness) %>%
  column_to_rownames("Genome")

# Coerce annotation columns to factors with defined levels
annotation$Type <- factor(annotation$Type, levels = c("MAGs from this study", "Other"))
annotation$Host <- factor(annotation$Host, levels = c("Human", "Gorilla"))
annotation$Species <- factor(annotation$Species, levels = c("C. infans", "C. sp900539255"))
annotation$Completeness <- factor(annotation$Completeness, levels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"))

# Ensure rownames match column names of matrix
annotation <- annotation[colnames(norm_cazy_matrix), , drop = FALSE]

cat("✅ Annotations prepared and coerced to factors.\n")

# --- DEBUGGING: Inspect annotation dataframe *after* preparation and filtering ---
print("--- Debugging Final Annotation Data ---")
print(str(annotation))
print(summary(annotation))
print("Unique values in annotation$Type (should match levels or be a subset):")
print(unique(annotation$Type))
print("Unique values in annotation$Species (should match levels or be a subset):")
print(unique(annotation$Species))
print("Are rownames of annotation identical to colnames of norm_cazy_matrix?")
print(all(rownames(annotation) == colnames(norm_cazy_matrix)))
print("--- End Debugging Final Annotation Data ---\n")

# --- Define Annotation Colors ---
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
cat("✅ Annotation color scheme defined.\n")

# --- Plot Heatmap (GH families only) ---
# Create a color ramp function for the heatmap cells
custom_heatmap_colors <- colorRampPalette(c("#FFF2CC", "#990000"))(100)

pheatmap(norm_cazy_matrix[grep("^GH", rownames(norm_cazy_matrix)), ],
         col = custom_heatmap_colors,
         fontsize = 12,
         fontsize_row = 11,
         annotation_col = annotation,
         annotation_colors = annotation_colors,
         border_color = "grey", # Add border to make cells distinct squares
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 12,
         legend_breaks = c(0, 1, 2, 3) # <<< Set specific breaks for the continuous legend
)
cat("✅ Heatmap successfully plotted with strip lines.\n")

# --- Note on Scale Bar Title ---
# pheatmap does not have a direct argument to add a custom title to the continuous
# color scale bar. You will need to add "CAZy hits" to your figure caption
# or description when you use this plot in a report or publication.
# The values displayed (0, 1, 2, 3) correspond to log-transformed hits.


######################### PLOT LAST VERSION ####################################

################## ADJUSTING THE SCALE BAR ####################################

################## ADJUSTING THE SCALE BAR ####################################

# --- Load Libraries ---
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(stringr)
library(vegan)
library(pheatmap)
library(viridis)
library(readxl)

# --- Set Working Directory ---
setwd("/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy")
cat("✅ Working directory set.\n")

# --- Load Data ---
dram <- read_tsv("dram_annotations_C_infans_Csp900.tsv")
metadata <- read_excel("metadata_metabolism_2.xlsx") %>%
  rename(
    Genome = Genome,
    Type = Type,
    Host = Host,
    Taxonomy = Taxonomy,
    Completeness = Completeness
  )
cat("✅ Files loaded: DRAM annotations and metadata.\n")

# --- DEBUGGING: Inspect raw metadata after loading ---
print("--- Debugging Raw Metadata ---")
print("Unique values in raw metadata$Type:")
print(unique(metadata$Type))
print("Unique values in raw metadata$Taxonomy:")
print(unique(metadata$Taxonomy))
print("Number of NAs in raw metadata$Taxonomy:")
print(sum(is.na(metadata$Taxonomy)))
print("--- End Debugging Raw Metadata ---\n")

# --- Prepare CAZy Data ---
cazy <- dram %>%
  select(fasta, cazy_id) %>%
  mutate(cazy_id = str_split(cazy_id, "; ")) %>%
  unnest(cazy_id)
cat("✅ CAZy IDs extracted and split.\n")

cazy_tally <- cazy %>%
  mutate(cazy_id = str_remove(cazy_id, "_.*")) %>%
  group_by(fasta, cazy_id) %>%
  tally(name = "hits") %>%
  drop_na()
cat("✅ CAZy tally created.\n")

# --- Merge Metadata ---
cazy_meta <- cazy_tally %>%
  left_join(metadata, by = c("fasta" = "Genome")) %>%
  mutate(bin_label = fasta) # Keep fasta/genome as unique label
cat("✅ Metadata merged.\n")

# --- Create CAZy Matrix ---
cazy_matrix <- cazy_meta %>%
  group_by(cazy_id, bin_label) %>%
  summarise(hits = sum(hits), .groups = "drop") %>%
  pivot_wider(names_from = bin_label, values_from = hits, values_fill = 0) %>%
  arrange(cazy_id) %>%
  column_to_rownames("cazy_id") %>%
  as.matrix()
cat("✅ CAZy matrix created.\n")

# --- Normalize Matrix ---
norm_cazy_matrix <- decostand(cazy_matrix, method = "log", MARGIN = 2)
cat("✅ Matrix normalized using log transformation.\n")

# --- Prepare Annotation ---
annotation <- metadata %>%
  filter(Genome %in% colnames(norm_cazy_matrix)) %>%
  mutate(
    Species = case_when(
      str_detect(Taxonomy, "Campylobacter infans") ~ "C. infans",
      str_detect(Taxonomy, "Campylobacter sp900539255") ~ "C. sp900539255",
      TRUE ~ NA_character_
    ),
    Completeness = case_when(
      Completeness >= 90 ~ "90-100%",
      Completeness >= 80 ~ "80-90%",
      Completeness >= 70 ~ "70-80%",
      Completeness >= 60 ~ "60-70%",
      Completeness >= 50 ~ "50-60%",
      TRUE ~ "<50%"
    ),
    Type = Type
  ) %>%
  select(Genome, Host, Type, Species, Completeness) %>%
  column_to_rownames("Genome")

# Coerce annotation columns to factors with defined levels
annotation$Type <- factor(annotation$Type, levels = c("MAGs from this study", "Other"))
annotation$Host <- factor(annotation$Host, levels = c("Human", "Gorilla"))
annotation$Species <- factor(annotation$Species, levels = c("C. infans", "C. sp900539255")) # Ensure C. infans comes first
annotation$Completeness <- factor(annotation$Completeness, levels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"))

# Ensure rownames match column names of matrix
annotation <- annotation[colnames(norm_cazy_matrix), , drop = FALSE]

cat("✅ Annotations prepared and coerced to factors.\n")

# --- DEBUGGING: Inspect annotation dataframe *after* preparation and filtering ---
print("--- Debugging Final Annotation Data ---")
print(str(annotation))
print(summary(annotation))
print("Unique values in annotation$Type (should match levels or be a subset):")
print(unique(annotation$Type))
print("Unique values in annotation$Species (should match levels or be a subset):")
print(unique(annotation$Species))
print("Are rownames of annotation identical to colnames of norm_cazy_matrix?")
print(all(rownames(annotation) == colnames(norm_cazy_matrix)))
print("--- End Debugging Final Annotation Data ---\n")

# --- Define Annotation Colors ---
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
cat("✅ Annotation color scheme defined.\n")

# --- REORDERING STEP FOR HEATMAP GROUPING ---
# This step reorders the columns of the matrix and the rows of the annotation
# so that genomes of the same species are grouped together.
ordered_genome_names <- rownames(annotation)[order(annotation$Species)]

# Apply this order to the annotation dataframe
annotation_ordered <- annotation[ordered_genome_names, , drop = FALSE]

# Apply this same order to the columns of the normalized matrix
norm_cazy_matrix_ordered <- norm_cazy_matrix[, ordered_genome_names]
cat("✅ Genomes reordered by Species for heatmap plotting.\n")

# --- Plot Heatmap (GH families only) ---
# Create a color ramp function for the heatmap cells
custom_heatmap_colors <- colorRampPalette(c("#FFF2CC", "#990000"))(100)

pheatmap(norm_cazy_matrix_ordered[grep("^GH", rownames(norm_cazy_matrix_ordered)), ],
         col = custom_heatmap_colors,
         fontsize = 16,
         fontsize_row = 12,
         annotation_col = annotation_ordered, # Use the *ordered* annotation
         annotation_colors = annotation_colors,
         border_color = "grey",
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 12,
         legend_breaks = c(0, 1, 2, 3),
         cluster_cols = FALSE # Prevents *internal* clustering within the now-grouped species
)
cat("✅ Heatmap successfully plotted with species grouped by annotation.\n")


############################ STATS #############################################
################################################################################
################################################################################

# --- Re-run this block to ensure 'univariate_gh_results' is created and available ---
cat("✅ Re-running univariate statistical comparisons for GH families to ensure data availability.\n")

# Filter norm_cazy_matrix to include only GH families
gh_norm_cazy_matrix <- norm_cazy_matrix[grep("^GH", rownames(norm_cazy_matrix)), ]
cat("✅ Filtered matrix to include only GH families.\n")

# Prepare an empty list to store p-values for GH families
gh_p_values <- list()

# Loop through each GH family (row of gh_norm_cazy_matrix)
for (i in 1:nrow(gh_norm_cazy_matrix)) {
  cazy_family_name <- rownames(gh_norm_cazy_matrix)[i]
  family_data <- as.numeric(gh_norm_cazy_matrix[i, ])
  test_result <- wilcox.test(family_data ~ annotation$Species)
  gh_p_values[[cazy_family_name]] <- test_result$p.value
}
# Warnings about 'ties' are expected here and are generally fine.

# Convert p-values list to a numeric vector
gh_p_values_vec <- unlist(gh_p_values)

# Apply multiple testing correction (e.g., Benjamini-Hochberg for FDR)
adjusted_gh_p_values <- p.adjust(gh_p_values_vec, method = "fdr")

# Create a dataframe of results
univariate_gh_results <- data.frame(
  CAZy_Family = names(adjusted_gh_p_values),
  P_Value = gh_p_values_vec,
  Adjusted_P_Value_FDR = adjusted_gh_p_values,
  stringsAsFactors = FALSE
)

# Order results by adjusted p-value
univariate_gh_results <- univariate_gh_results[order(univariate_gh_results$Adjusted_P_Value_FDR), ]

cat("✅ 'univariate_gh_results' dataframe has been recreated.\n")

# --- Now, retrieve and print all specific results for GH23 and GH73 ---
cat("\n--- Specific Results for GH23 and GH73 ---\n")

# Retrieve the p-values from the 'univariate_gh_results' dataframe
gh23_result_row <- univariate_gh_results[univariate_gh_results$CAZy_Family == "GH23", ]
gh73_result_row <- univariate_gh_results[univariate_gh_results$CAZy_Family == "GH73", ]

# Retrieve the mean values from the data
species_groups <- annotation$Species # Ensure this is aligned

# For GH23
if("GH23" %in% rownames(gh_norm_cazy_matrix)){
  gh23_data_all_genomes <- as.numeric(gh_norm_cazy_matrix["GH23", ])
  mean_gh23_c_infans <- mean(gh23_data_all_genomes[species_groups == "C. infans"])
  mean_gh23_c_sp900 <- mean(gh23_data_all_genomes[species_groups == "C. sp900539255"])
  
  cat("\n--- GH23 Results ---\n")
  print(gh23_result_row)
  cat(paste0("  Mean Log-transformed Hits (C. infans): ", round(mean_gh23_c_infans, 3), "\n"))
  cat(paste0("  Mean Log-transformed Hits (C. sp900539255): ", round(mean_gh23_c_sp900, 3), "\n"))
} else {
  cat("GH23 not found in GH matrix.\n")
}

# For GH73
if("GH73" %in% rownames(gh_norm_cazy_matrix)){
  gh73_data_all_genomes <- as.numeric(gh_norm_cazy_matrix["GH73", ])
  mean_gh73_c_infans <- mean(gh73_data_all_genomes[species_groups == "C. infans"])
  mean_gh73_c_sp900 <- mean(gh73_data_all_genomes[species_groups == "C. sp900539255"])
  
  cat("\n--- GH73 Results ---\n")
  print(gh73_result_row)
  cat(paste0("  Mean Log-transformed Hits (C. infans): ", round(mean_gh73_c_infans, 3), "\n"))
  cat(paste0("  Mean Log-transformed Hits (C. sp900539255): ", round(mean_gh73_c_sp900, 3), "\n"))
} else {
  cat("GH73 not found in GH matrix.\n")
}


#################### LAST VERSION ############### ?

################## ADJUSTING THE SCALE BAR ####################################

################## ADJUSTING THE SCALE BAR ####################################

# --- Load Libraries ---
library(dplyr)
library(tidyr)
library(tibble)
library(readr)
library(stringr)
library(vegan)
library(pheatmap)
library(viridis)
library(readxl)

# --- Set Working Directory ---
setwd("/Users/valter/Downloads/R_DRAM/C_infans_vs_C_sp900/Cazy")
cat("✅ Working directory set.\n")

# --- Load Data ---
dram <- read_tsv("dram_annotations_C_infans_Csp900.tsv")
metadata <- read_excel("metadata_metabolism_2.xlsx") %>%
  rename(
    Genome = Genome,
    Type = Type,
    Host = Host,
    Taxonomy = Taxonomy,
    Completeness = Completeness
  )
cat("✅ Files loaded: DRAM annotations and metadata.\n")

# --- DEBUGGING: Inspect raw metadata after loading ---
print("--- Debugging Raw Metadata ---")
print("Unique values in raw metadata$Type:")
print(unique(metadata$Type))
print("Unique values in raw metadata$Taxonomy:")
print(unique(metadata$Taxonomy))
print("Number of NAs in raw metadata$Taxonomy:")
print(sum(is.na(metadata$Taxonomy)))
print("--- End Debugging Raw Metadata ---\n")

# --- Prepare CAZy Data ---
cazy <- dram %>%
  select(fasta, cazy_id) %>%
  mutate(cazy_id = str_split(cazy_id, "; ")) %>%
  unnest(cazy_id)
cat("✅ CAZy IDs extracted and split.\n")

cazy_tally <- cazy %>%
  mutate(cazy_id = str_remove(cazy_id, "_.*")) %>%
  group_by(fasta, cazy_id) %>%
  tally(name = "hits") %>%
  drop_na()
cat("✅ CAZy tally created.\n")

# --- Merge Metadata ---
cazy_meta <- cazy_tally %>%
  left_join(metadata, by = c("fasta" = "Genome")) %>%
  mutate(bin_label = fasta) # Keep fasta/genome as unique label
cat("✅ Metadata merged.\n")

# --- Create CAZy Matrix ---
cazy_matrix <- cazy_meta %>%
  group_by(cazy_id, bin_label) %>%
  summarise(hits = sum(hits), .groups = "drop") %>%
  pivot_wider(names_from = bin_label, values_from = hits, values_fill = 0) %>%
  arrange(cazy_id) %>%
  column_to_rownames("cazy_id") %>%
  as.matrix()
cat("✅ CAZy matrix created.\n")

# --- Normalize Matrix ---
norm_cazy_matrix <- decostand(cazy_matrix, method = "log", MARGIN = 2)
cat("✅ Matrix normalized using log transformation.\n")

# --- Prepare Annotation ---
annotation <- metadata %>%
  filter(Genome %in% colnames(norm_cazy_matrix)) %>%
  mutate(
    Species = case_when(
      str_detect(Taxonomy, "Campylobacter infans") ~ "C. infans",
      str_detect(Taxonomy, "Campylobacter sp900539255") ~ "C. sp900539255",
      TRUE ~ NA_character_
    ),
    Completeness = case_when(
      Completeness >= 90 ~ "90-100%",
      Completeness >= 80 ~ "80-90%",
      Completeness >= 70 ~ "70-80%",
      Completeness >= 60 ~ "60-70%",
      Completeness >= 50 ~ "50-60%",
      TRUE ~ "<50%"
    ),
    Type = Type
  ) %>%
  select(Genome, Host, Type, Species, Completeness) %>%
  column_to_rownames("Genome")

# Coerce annotation columns to factors with defined levels
annotation$Type <- factor(annotation$Type, levels = c("MAGs from this study", "Other"))
annotation$Host <- factor(annotation$Host, levels = c("Human", "Gorilla"))
annotation$Species <- factor(annotation$Species, levels = c("C. infans", "C. sp900539255"))
annotation$Completeness <- factor(annotation$Completeness, levels = c("50-60%", "60-70%", "70-80%", "80-90%", "90-100%"))

# Ensure rownames match column names of matrix
annotation <- annotation[colnames(norm_cazy_matrix), , drop = FALSE]

cat("✅ Annotations prepared and coerced to factors.\n")

# --- DEBUGGING: Inspect annotation dataframe *after* preparation and filtering ---
print("--- Debugging Final Annotation Data ---")
print(str(annotation))
print(summary(annotation))
print("Unique values in annotation$Type (should match levels or be a subset):")
print(unique(annotation$Type))
print("Unique values in annotation$Species (should match levels or be a subset):")
print(unique(annotation$Species))
print("Are rownames of annotation identical to colnames of norm_cazy_matrix?")
print(all(rownames(annotation) == colnames(norm_cazy_matrix)))
print("--- End Debugging Final Annotation Data ---\n")

# --- Define Annotation Colors ---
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
cat("✅ Annotation color scheme defined.\n")

# --- REORDERING STEP FOR HEATMAP GROUPING (Updated for Species then Type) ---
# This step reorders the columns of the matrix and the rows of the annotation
# so that genomes are grouped FIRST by Species, then by Type within each Species.
ordered_genome_names <- rownames(annotation)[order(annotation$Species, annotation$Type)]

# Apply this order to the annotation dataframe
annotation_ordered <- annotation[ordered_genome_names, , drop = FALSE]

# Apply this same order to the columns of the normalized matrix
norm_cazy_matrix_ordered <- norm_cazy_matrix[, ordered_genome_names]
cat("✅ Genomes reordered by Species, then Type, for heatmap plotting.\n")

# --- Plot Heatmap (GH families only) ---
# Create a color ramp function for the heatmap cells
custom_heatmap_colors <- colorRampPalette(c("#FFF2CC", "#990000"))(100)

pheatmap(norm_cazy_matrix_ordered[grep("^GH", rownames(norm_cazy_matrix_ordered)), ],
         col = custom_heatmap_colors,
         fontsize = 14,
         fontsize_row = 12,
         annotation_col = annotation_ordered, # Use the *ordered* annotation
         annotation_colors = annotation_colors,
         border_color = "grey",
         legend = TRUE,
         annotation_legend_side = "bottom",
         show_colnames = FALSE,
         legend_side = "right",
         annotation_names_col = TRUE,
         fontsize_annotation = 14,
         legend_breaks = c(0, 1, 2, 3),
         cluster_cols = FALSE # Prevents *internal* clustering within the now-grouped sections
)
cat("✅ Heatmap successfully plotted with columns grouped by Species, then Type.\n")



############## Brand new 28/01/2026 #########################################

# --- 1. Filter and Custom Reorder Rows ---
# Get all GH names
all_gh <- grep("^GH", rownames(norm_cazy_matrix_ordered), value = TRUE)

# Define the priority order
priority_gh <- c("GH23", "GH73")
# Get the rest, excluding the priority ones, and sort them alphabetically
remaining_gh <- sort(setdiff(all_gh, priority_gh))

# Combine them into the final row order
final_row_order <- c(priority_gh, remaining_gh)

# Reorder the matrix
gh_matrix_reordered <- norm_cazy_matrix_ordered[final_row_order, ]

# --- 2. Define a Fixed Scale for Hits (Completeness Scale) ---
# We can set 'breaks' to ensure the color scale is uniform
# This maps colors to specific value ranges
my_breaks <- seq(0, max(gh_matrix_reordered), length.out = 101)

# --- 3. Plot the Heatmap ---
pheatmap(gh_matrix_reordered,
         col = custom_heatmap_colors,
         breaks = my_breaks,         # Applies the completeness scale
         fontsize = 12,
         fontsize_row = 10,
         annotation_col = annotation_ordered,
         annotation_colors = annotation_colors,
         border_color = "grey",
         
         # --- Square Shape ---
         cellwidth = 15, 
         cellheight = 15, 
         
         # --- Clean Up ---
         cluster_cols = FALSE, 
         cluster_rows = FALSE,       # Keeps our manual GH23, GH73 order
         legend = FALSE, 
         annotation_legend = FALSE, 
         show_colnames = FALSE,
         annotation_names_col = TRUE
)

### Save in pdf:



### TEST

# --- 1. Filter and Reorder (Same as before) ---
all_gh <- grep("^GH", rownames(norm_cazy_matrix_ordered), value = TRUE)
priority_gh <- c("GH23", "GH73")
remaining_gh <- sort(setdiff(all_gh, priority_gh))
final_row_order <- c(priority_gh, remaining_gh)
gh_matrix_reordered <- norm_cazy_matrix_ordered[final_row_order, ]

# --- 2. Save to PDF with Increased Margins ---
# We specify width and height in inches to ensure there is "breathing room"
pheatmap(gh_matrix_reordered,
         filename = "GH_Heatmap_Wide_Margins.pdf",
         width = 12,      # Increase this if row names are cut off
         height = 10,     # Increase this if top/bottom annotations are cut off
         col = custom_heatmap_colors,
         breaks = seq(0, 3, length.out = 101),
         fontsize = 12,
         fontsize_row = 10,
         annotation_col = annotation_ordered,
         annotation_colors = annotation_colors,
         border_color = "grey",
         
         # --- Square Shape ---
         cellwidth = 15, 
         cellheight = 15, 
         
         # --- Legend & Scale ---
         legend = TRUE,
         legend_breaks = c(0, 1, 2, 3),
         legend_labels = c("0", "1", "2", "3"),
         main = "\nCAZy hits (log)\n", # Adding \n adds "padding" around the title
         
         # --- Margin & Spacing Adjustments ---
         cluster_cols = FALSE, 
         cluster_rows = FALSE,
         show_colnames = FALSE,
         annotation_names_col = TRUE,
         annotation_legend = TRUE,
         annotation_legend_side = "bottom"
)

cat("✅ PDF saved with increased margins.\n")



