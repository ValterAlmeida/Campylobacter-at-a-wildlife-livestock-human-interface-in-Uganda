# Campylobacter at a wildlife–livestock–human interface in Uganda

Code for the manuscript "Genome-resolved metagenomics of Campylobacter at a wildlife–livestock–human interface in Uganda" (Almeida et al., Nature Communications, accepted 2026). Campylobacter species are leading causes of bacterial gastroenteritis globally, but their diversity and transmission dynamics at wildlife–livestock–human interfaces are poorly understood. We investigated Campylobacter diversity across sympatric mountain gorillas, livestock and humans in Uganda, and assessed its clinical relevance in humans.

## Repository layout

| Folder | Content | Main tools (versions as in the manuscript Methods) |
|---|---|---|
| `Scripts/01_read_processing` | Read QC, trimming, host-read removal | FastQC 0.11.9, Trimmomatic 0.39, BBMap 38.95 |
| `Scripts/02_assembly_binning` | Assembly, read mapping, binning, bin consolidation | MEGAHIT 1.2.9, seqmagick 0.8.4, Bowtie2 2.4.5, SAMtools 1.15.1, MetaBAT2, MaxBin2 2.2.7, CONCOCT 1.1.0, DAS Tool 1.1.5 |
| `Scripts/03_mag_qc_taxonomy` | MAG quality, dereplication, taxonomy, read classification | CheckM2 1.0.1, dRep 3.4.2, GTDB-Tk 2.4.0 (GTDB R09-RS220), Kraken2 2.1.3, Bracken 2.7 |
| `Scripts/04_phylogeny_ani` | Phylogeny and ANI | IQ-TREE2 2.2.2.2, FastANI 1.33 |
| `Scripts/05_mapping_abundance` | Competitive read mapping to the 23 dereplicated Campylobacter MAGs, two-step mapping to C. jejuni, relative abundance tables | Bowtie2 2.5.4, SAMtools 1.21, R 4.5.1 |
| `Scripts/06_function_amr` | Gene prediction, annotation, metabolism, AMR and virulence screens | Prodigal 2.6.3, Prokka 1.14.5, DRAM 1.3.5, KofamScan, KEGG-Decoder, ABRicate 1.0.0, ResFinder/PointFinder, BLAST+ 2.16.0, HMMER 3.4 |
| `Scripts/archive` | Earlier or exploratory scripts that are not needed to reproduce the manuscript results | |
| `docs` | `Bioinformatics_Pipeline.qmd` and its PDF: step-by-step description of the pipeline | |

Software versions and the evidence for each are listed in `docs/software_versions.md`.

## Running the scripts

The scripts were run on the NeSI/REANNZ high-performance computing platform with Slurm and environment modules. Paths such as `/nesi/...` (cluster) and `~/Downloads/...` (local R scripts) are examples from the original runs and must be edited to your own locations. Slurm account names are those of the original project.

## Figures and tables

Scripts are in `Scripts/07_figures_stats/` (R, run locally). Paths inside the scripts are examples from the original runs and must be edited.

| Item | Scripts |
|---|---|
| Fig. 1 (tree view; the final tree was annotated in iTOL) | `fig1_tree/ggtree.R` |
| Fig. 2 (ANI heatmap) | `fig2_ani/ANI_Heatmap.R` |
| Fig. 3 (cattle vs goat, k-mer classification; Fisher and Wilcoxon tests) | `fig3_kmer_heatmap/Cattle_goat.R`, `Campy_Nat_comms.R` |
| Supplementary Fig. 2 (k-mer classification, humans and gorillas) | `suppfig2_kmer_hosts/Human_species.R`, `Gorilla_species.R` |
| Fig. 4a,b (abundance, healthcare vs community) | `fig4_human_abundance/Read_counts_abundances.R`, `Abundance_code_valter.R` |
| Fig. 4c,d (C. infans and age, Cook's distance) | `fig4_human_abundance/Age_Abundance_code_valter_clean.R`, `Infans_age.R` |
| Supplementary Fig. 6 (all unique MAGs) | `suppfig6_concatenated_mapping/Read_counts_concatenated_index.R` |
| Supplementary Fig. 3 (C. jejuni mapping) | `suppfig3_cjejuni_mapping/` and `Scripts/05_mapping_abundance/bt2_*` |
| Supplementary Fig. 4 (schematic), Supplementary Fig. 5 (alignment scores) | `suppfig4_5_schematic_alignment_score/` |
| Supplementary Figs. 8 and 9 (metabolism, CAZy; Fisher tests) | `suppfig8_9_metabolism/` and `Scripts/06_function_amr/` |
| Supplementary Tables 2 and 3 (AMR and virulence) | `amr_virulence/07_build_master_AMR_summary.R` and `Scripts/06_function_amr/` |
| Coverage normalisation (Supplementary Fig. 1 validation) | `coverage_normalisation/norm_jgi_cov_table.py` |
| Supplementary Fig. 1, Supplementary Data 1 | `Scripts/05_mapping_abundance/` (`01_` to `05_`) |
| Source Data file (also the prevalence tests of Supplementary Table 1) | `source_data/build_source_data.py` |

Fig. 1 tree inference was run with `Scripts/03_mag_qc_taxonomy/GTDB-Tk.sh` and `Scripts/04_phylogeny_ani/IQ-TREE2.sh`. The iTOL annotation and the Geneious primer alignment (Supplementary Fig. 7) were done in graphical interfaces and have no script.

## Data

Sequencing data: NCBI BioProject PRJNA1213876 and CNCB BioProject PRJCA065957. Source data for the figures are provided with the paper as a Source Data file.

## Third-party software

Kraken2 and Bracken output was combined and summarised with KrakenTools (https://github.com/jenniferlu717/KrakenTools, GPL-3.0), which is not redistributed here. Please obtain it from the original repository.

## Citation

Please cite this repository using the Zenodo DOI ([10.5281/zenodo.24737226](https://doi.org/10.5281/zenodo.24737226)) and the manuscript. See `CITATION.cff`.

## Licence

MIT, see `LICENSE`.
