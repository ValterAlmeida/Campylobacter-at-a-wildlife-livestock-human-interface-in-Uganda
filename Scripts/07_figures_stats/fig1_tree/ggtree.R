## Phylogenetic tree

library(ggtree)
library(treeio)

# Set working directory to file location
setwd("/Users/valter/Downloads/R/Campy_Nat")

# Read the tree file
tree <- read.tree("Campy_2025.treefile")

ggtree(tree) + 
  geom_tiplab() +  # Add tip labels
  theme_tree2()    # Add scale bar

ggtree(tree, layout = "circular") +  # Circular layout
  geom_tiplab(size = 2,              # Smaller label size
              offset = 0.001) +      # Space between tips and labels
  geom_tippoint(size = 1) +         # Add small points at tips
  theme(legend.position = "none")   # Remove legend if not needed


## TEST 1

library(ggtree)
library(ape)

# Circular layout with reduced label clutter
p <- ggtree(tree, layout = "circular", size = 0.2) %<+% metadata +
  geom_tippoint(aes(color = host), size = 1, alpha = 0.7) +
  scale_color_manual(values = c("human" = "#ff7f0e", 
                                "gorilla" = "#2ca02c",
                                "goat" = "#d62728",
                                "cattle" = "#9467bd")) +
  theme(legend.position = "right") +
  ggtitle("Campylobacter Phylogenetic Overview")

print(p)

## TEST 2

# Create metadata matrix
heat_data <- metadata %>%
  select(user_genome, host, location) %>%
  mutate(host = factor(host),
         location = factor(location)) %>%
  column_to_rownames("user_genome")

# Combine tree with heatmap
p_heatmap <- gheatmap(p, heat_data, 
                      offset = 0.05, width = 0.3,
                      colnames = FALSE) +
  scale_fill_viridis_d(option = "plasma")

print(p_heatmap)


# TEST 3

# Only label key species
p_labels <- p +
  geom_tiplab(aes(label = ifelse(host == "human", species, "")), 
              size = 2, color = "black", offset = 0.005)

print(p_labels)


## TEST 4

# Simplified Effective Workflow
library(ggtree)
library(ape)
library(tidyverse)
library(readxl)

# 1. Load Data ---------------------------------------------------------------
# Read metadata
metadata <- read_excel("metadata.xlsx") %>%
  select(user_genome = 1, species = 2, host = 3, location = 4) %>%
  mutate(
    host = case_when(
      tolower(host) %in% c("human", "homo sapiens") ~ "Human",
      tolower(host) %in% c("gorilla", "gorilla spp.") ~ "Gorilla",
      tolower(host) %in% c("goat", "capra hircus") ~ "Goat",
      tolower(host) %in% c("cattle", "bos taurus") ~ "Cattle",
      TRUE ~ "Other/Unknown"
    )
  )

# Read tree
tree <- read.tree("Campy_2025.treefile")

# 2. Basic Quality Check -----------------------------------------------------
# Check label matches
tree_labels <- tree$tip.label
meta_labels <- metadata$user_genome

missing_in_meta <- setdiff(tree_labels, meta_labels)
missing_in_tree <- setdiff(meta_labels, tree_labels)

message("Labels in tree missing from metadata: ", length(missing_in_meta))
message("Labels in metadata missing from tree: ", length(missing_in_tree))

# 3. Core Visualization ------------------------------------------------------
# Create basic tree with key annotations
basic_tree <- ggtree(tree, layout = "circular", size = 0.3) %<+% metadata +
  geom_tippoint(aes(color = host), size = 1.5, alpha = 0.7) +
  geom_tiplab(
    aes(label = ifelse(host == "Human", 
                       gsub("s__Campylobacter_? ?", "", species), 
                       "")),
    size = 2.5,
    color = "black",
    offset = 0.005
  ) +
  scale_color_manual(
    values = c(
      "Human" = "#E64B35",
      "Gorilla" = "#4DBBD5",
      "Goat" = "#00A087",
      "Cattle" = "#3C5488",
      "Other/Unknown" = "grey70"
    )
  ) +
  theme_tree2() +
  labs(title = "Campylobacter Phylogenetic Relationships",
       subtitle = "Color-coded by Host Species",
       caption = "Tip labels shown for human-associated strains")

# 4. Strategic Highlighting --------------------------------------------------
# Highlight Uganda strains
uganda_tree <- basic_tree +
  geom_hilight(
    data = . %>% filter(location == "uganda"),
    fill = "#F0E442",
    alpha = 0.2
  ) +
  labs(subtitle = "Yellow highlight shows Ugandan isolates")

# 5. Simple Subsampling -----------------------------------------------------
# Focus on key groups
key_hosts <- c("Human", "Gorilla", "Goat", "Cattle")
sub_meta <- metadata %>% filter(host %in% key_hosts)
sub_tree <- keep.tip(tree, sub_meta$user_genome)

sub_plot <- ggtree(sub_tree, layout = "rectangular") %<+% sub_meta +
  geom_tiplab(aes(color = host), size = 3) +
  scale_color_manual(values = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488")) +
  theme_tree2() +
  hexpand(0.3)  # Add horizontal expansion

# 6. View Results -----------------------------------------------------------
# Print both versions
print(basic_tree)  # Circular overview
print(sub_plot)    # Focused rectangular view

# Save PDF versions
ggsave("campy_circular_view.pdf", basic_tree, width = 12, height = 12)
ggsave("campy_focused_view.pdf", sub_plot, width = 10, height = 15)
