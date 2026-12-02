## ============================================================
## Merge CheckM2 + GTDB-Tk + blaOXA completeness check + ResFinder/
## PointFinder results into one master table, for the 45 C. infans /
## C. sp900 / C. vicugnae genomes covered by the reviewer-requested
## AMR revision.
##
## Working directory: /Users/valter/Downloads (where the source files
## actually live — NOT Campy_Nature Comms/Files)
## Follows the same style as Metagenomics_2026/merge_checkm2_gtdbtk.R
## ============================================================

library(tidyverse)

setwd("/Users/valter/Downloads")

# ── 0. The 45 genomes this revision covers ───────────────────
target_genomes <- c(
  "178_sub.hc18", "211.go29", "56.hh12", "94_sub.hh13", "BF181_maxbin.011",
  "bin.111.go27", "bin.11.go26", "bin.156.hh15", "bin.22.hc16", "bin.304.hh",
  "bin.512.hc", "bin.63.hh11", "bin.67.hc17", "bin.98.hc17",
  "GCA_009827235.1_ASM982723v1_genomic", "GCA_022723245.1_ASM2272324v1_genomic",
  "GCA_022734655.1_ASM2273465v1_genomic", "GCA_022739255.1_ASM2273925v1_genomic",
  "GCA_037302995.1_ASM3730299v1_genomic", "GCA_037334345.1_ASM3733434v1_genomic",
  "GCA_900539255.1_UMGS113_genomic", "GCA_900766765.1_SRS475627_10_genomic",
  "GCA_900772045.1_SRS820613_28_genomic", "GCA_902465685.1_UHGG-TPA_MGYG-HGUT-00755_genomic",
  "GCA_902479625.1_UHGG-TPA_MGYG-HGUT-02813_genomic", "GCA_934667445.1_ERR7738533_bin.68_genomic",
  "GCA_934692235.1_ERR7745335_bin.520_genomic", "GCA_934717465.1_ERR7738353_bin.56_genomic",
  "GCA_934726075.1_ERR7738211_bin.102_genomic", "GCA_934726175.1_ERR7745719_bin.258_genomic",
  "GCA_934728225.1_ERR7745561_bin.49_genomic", "GCA_934728275.1_ERR7738232_bin.112_genomic",
  "GCA_937975125.1_ERR2619726_bin.91_CONCOCT_v1.1_MAG_genomic",
  "GCA_938045135.1_ERR2619723_bin.54_CONCOCT_v1.1_MAG_genomic",
  "GCA_958349105.1_ERR10960912_bin.9_MetaWRAP_v1.3_MAG_genomic",
  "GCA_958370705.1_SRR17382065_bin.37_MetaWRAP_v1.3_MAG_genomic",
  "GCA_963591955.1_H07622-L1_cleanbin_000012_GreatApes_genomic",
  "GCF_002139895.1_ASM213989v1_genomic", "GCF_013416015.1_ASM1341601v1_genomic",
  "KY206_7", "maxbin.010.go28", "maxbin.030.go30", "maxbin.082_sub.hc18",
  "maxbin.142.hh11", "maxbin.144.hc16"
)
stopifnot(length(target_genomes) == 45)

# ── 1. CheckM2 (full study collection — filter to our 45) ────
checkm2 <- read_tsv("01 - Checkm2_quality_report.tsv") %>%
  filter(Name %in% target_genomes) %>%
  select(Name, Completeness, Contamination)

# ── 2. GTDB-Tk (full study collection — filter to our 45) ────
gtdbtk <- read_tsv("02 - gtdbtk_all_dRep_MAGs_Refs.tsv") %>%
  filter(user_genome %in% target_genomes) %>%
  select(user_genome, classification)

# 6 genomes show as "Campylobacter ovis" here — per our conversation these
# are actually C. vicugnae (older GTDB-Tk mis-binning). Correcting:
vicugnae_ids <- c("211.go29", "bin.11.go26", "bin.111.go27",
                   "maxbin.010.go28", "maxbin.030.go30",
                   "GCF_002139895.1_ASM213989v1_genomic")
gtdbtk <- gtdbtk %>%
  mutate(classification = if_else(
    user_genome %in% vicugnae_ids,
    str_replace(classification, "s__Campylobacter ovis", "s__Campylobacter vicugnae (reclassified from ovis)"),
    classification
  ))

other_genus <- gtdbtk %>%
  filter(!str_detect(classification, "g__Campylobacter;")) %>%
  pull(user_genome)
if (length(other_genus) > 0) {
  cat("QC NOTE: genomes classified outside g__Campylobacter proper:\n")
  print(other_genus)
}

# ── 3. blaOXA completeness check ──────────────────────────────
# Downloaded already as "completeness_summary.tsv"
blaoxa <- read_tsv("completeness_summary.tsv") %>%
  mutate(Name = str_remove(genome, "\\.fa$")) %>%
  select(Name, blaOXA_completeness_status = status, blaOXA_completeness_note = note)

# ── 4. ResFinder + PointFinder run status ─────────────────────
# "all_genomes_summary.tsv" only confirms which runs succeeded (all 45 OK) —
# it does NOT contain the actual gene/mutation calls. Those live in
# per_genome_results/<genome>/PointFinder_results.txt and
# ResFinder_results_tab.txt on NeSI, at:
#   /nesi/project/massey03212/Nat_comms/Genomic_analysis/06_Abricate/resfinder_pointfinder/per_genome_results/
# Download that whole directory to ~/Downloads/per_genome_results/ before
# the gene/mutation columns below will populate with real data.
run_status <- read_tsv("all_genomes_summary.tsv")

rf_dir <- "per_genome_results"

parse_acquired_genes <- function(genome_name) {
  candidates <- c(
    file.path(rf_dir, genome_name, "ResFinder_results_tab.txt"),
    file.path(rf_dir, genome_name, "ResFinder_results_table.txt")
  )
  f <- candidates[file.exists(candidates)][1]
  if (is.na(f)) return(NA_character_)
  df <- tryCatch(read_tsv(f, show_col_types = FALSE), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return("NONE_DETECTED")
  gene_col <- names(df)[str_detect(tolower(names(df)), "gene")][1]
  if (is.na(gene_col)) gene_col <- names(df)[1]
  paste(sort(unique(df[[gene_col]])), collapse = ";")
}

# PointFinder_results.txt was run with -u/--unknown_mut, so it lists EVERY
# difference from the reference allele, not just characterized resistance
# mutations — confirmed by inspecting real output: most rows have
# Resistance == "Unknown" (background divergence from comparing non-
# jejuni/coli genomes against the jejuni/coli reference; e.g. rpsL
# frameshift/frame-restored pairs a few codons apart are a classic signature
# of this, not real biology). Split into two columns: only Resistance !=
# "Unknown" rows are genuine, citable candidate resistance mutations.
#
# NOTE: pheno_table_campylobacter.txt was checked as an alternative summary
# but does NOT reliably surface these — e.g. genomes with a confirmed,
# PMID-cited 23S r.2075A>G mutation still only show "ampicillin: No
# resistance" in that file. Real gap in this tool version's phenotype-table
# logic for RNA-gene mutations, so PointFinder_results.txt filtered here is
# the authoritative source, not the phenotype table.
parse_point_mutations <- function(genome_name, known_only) {
  f <- file.path(rf_dir, genome_name, "PointFinder_results.txt")
  if (!file.exists(f)) return(NA_character_)
  df <- tryCatch(read_tsv(f, show_col_types = FALSE), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return("NONE_DETECTED")

  if (known_only) {
    df <- df %>% filter(Resistance != "Unknown")
    if (nrow(df) == 0) return("NONE_DETECTED")
    out <- paste0(df$Mutation, " (", df$Resistance, "; PMID:", df$PMID, ")")
  } else {
    df <- df %>% filter(Resistance == "Unknown")
    if (nrow(df) == 0) return("NONE")
    out <- df$Mutation
  }
  paste(out, collapse = ";")
}

if (dir.exists(rf_dir)) {
  resfinder_pf <- tibble(Name = target_genomes) %>%
    mutate(
      resfinder_acquired_genes            = map_chr(Name, parse_acquired_genes),
      pointfinder_known_resistance_muts   = map_chr(Name, parse_point_mutations, known_only = TRUE),
      pointfinder_unclassified_diffs_n    = map_int(Name, function(g) {
        f <- file.path(rf_dir, g, "PointFinder_results.txt")
        if (!file.exists(f)) return(NA_integer_)
        df <- tryCatch(read_tsv(f, show_col_types = FALSE), error = function(e) NULL)
        if (is.null(df)) return(NA_integer_)
        sum(df$Resistance == "Unknown")
      })
    )
} else {
  cat("NOTE: '", rf_dir, "' not downloaded yet — gene/mutation columns will be NA.\n", sep = "")
  cat("Run status only (all should say OK):\n")
  print(run_status)
  resfinder_pf <- tibble(Name = target_genomes,
                          resfinder_acquired_genes = NA_character_,
                          pointfinder_known_resistance_muts = NA_character_,
                          pointfinder_unclassified_diffs_n = NA_integer_)
}

cat("\n--- Genomes with a KNOWN candidate resistance mutation ---\n")
resfinder_pf %>%
  filter(!pointfinder_known_resistance_muts %in% c(NA, "NONE_DETECTED")) %>%
  select(Name, pointfinder_known_resistance_muts) %>%
  print(n = Inf)

# ── 4b. Per-gene detection status from PointFinder_table.txt ─────────────
# This is the piece PointFinder_results.txt alone can't tell you: whether a
# gene was even DETECTED in the genome at all ("No hit found") vs detected
# but wild-type ("No known mutations found") vs detected with a known
# resistance mutation. Confirmed by inspecting real output that gyrA, porA,
# cmeA, cmeB, cmeR get ZERO hits across all 45 genomes — almost certainly
# because PointFinder's reference alleles for those genes are too divergent
# from C. infans/C. sp900/C. vicugnae to BLAST-match, not because the genes
# are absent. This must be reported as "could not be assessed" in the
# manuscript, not conflated with "no mutation found".
pointfinder_genes <- c("gyrA", "23S", "rpsL", "porA", "cmeA", "cmeB", "cmeR")

parse_gene_status <- function(genome_name, gene) {
  f <- file.path(rf_dir, genome_name, "PointFinder_table.txt")
  if (!file.exists(f)) return(NA_character_)
  text <- read_file(f)
  if (!str_detect(text, "Known Mutations")) return("PARSE_FAILED")

  known_section <- text %>%
    str_split("Known Mutations", n = 2) %>% pluck(1, 2) %>%
    str_split("Unknown Mutations", n = 2) %>% pluck(1, 1)

  pat <- regex(paste0("^", gene, "\\n(.*?)(?=\\n\\n\\S|\\z)"),
               multiline = TRUE, dotall = TRUE)
  m <- str_match(known_section, pat)
  block <- str_trim(m[1, 2])

  if (is.na(block)) return("GENE_BLOCK_NOT_FOUND")
  if (str_starts(block, "No hit found")) return("NOT_DETECTED")
  if (str_starts(block, "No known mutations found")) return("DETECTED_WILDTYPE")
  if (str_starts(block, "Mutation")) return("DETECTED_KNOWN_MUTATION")
  paste0("OTHER:", str_sub(block, 1, 40))
}

gene_status <- tibble(Name = target_genomes)
for (g in pointfinder_genes) {
  col_name <- paste0("pf_", g, "_status")
  gene_status[[col_name]] <- map_chr(target_genomes, parse_gene_status, gene = g)
}

cat("\n--- Per-gene detection summary across all 45 genomes ---\n")
for (g in pointfinder_genes) {
  col_name <- paste0("pf_", g, "_status")
  cat(g, ": "); print(table(gene_status[[col_name]], useNA = "ifany"))
}

# ── 5. Merge everything ───────────────────────────────────────
master <- tibble(Name = target_genomes) %>%
  left_join(checkm2, by = "Name") %>%
  left_join(gtdbtk, by = c("Name" = "user_genome")) %>%
  left_join(blaoxa, by = "Name") %>%
  left_join(resfinder_pf, by = "Name") %>%
  left_join(gene_status, by = "Name") %>%
  relocate(classification, Completeness, Contamination, .after = Name)

# ── 6. Sanity checks ──────────────────────────────────────────
cat("--- Sanity checks ---\n")
cat("Target genomes:         ", length(target_genomes), "\n")
cat("Matched in CheckM2:     ", sum(!is.na(master$Completeness)), "\n")
cat("Matched in GTDB-Tk:     ", sum(!is.na(master$classification)), "\n")
missing_checkm2 <- master %>% filter(is.na(Completeness)) %>% pull(Name)
missing_gtdbtk  <- master %>% filter(is.na(classification)) %>% pull(Name)
if (length(missing_checkm2) > 0) { cat("Missing CheckM2 for (likely public comparator genomes not run through CheckM2):\n"); print(missing_checkm2) }
if (length(missing_gtdbtk) > 0)  { cat("Missing GTDB-Tk for:\n"); print(missing_gtdbtk) }

# ── 7. Write output ────────────────────────────────────────────
write_tsv(master, "08 - master_AMR_summary.tsv")
cat("\nDone. Output written to: 08 - master_AMR_summary.tsv\n")

