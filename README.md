# Campylobacter at a wildlife–livestock–human interface in Uganda

Code for the manuscript "Genome-resolved metagenomics of Campylobacter at a wildlife–livestock–human interface in Uganda" (Almeida et al.). Campylobacter species are leading causes of bacterial gastroenteritis globally, but their diversity and transmission dynamics at wildlife–livestock–human interfaces are poorly understood. We investigated Campylobacter diversity across sympatric mountain gorillas, livestock and humans in Uganda, and assessed its clinical relevance in humans.

## Repository layout

| Folder | Content | Main tools (versions as in the manuscript Methods) |
|---|---|---|
| `Scripts/01_read_processing` | Read QC, trimming, host-read removal | FastQC 0.11.9, Trimmomatic 0.39, BBMap 38.95 |
| `Scripts/02_assembly_binning` | Assembly, read mapping, binning, bin consolidation | MEGAHIT 1.2.9, seqmagick 0.8.4, Bowtie2 2.4.5, SAMtools 1.15.1, MetaBAT2, MaxBin2 2.2.7, CONCOCT 1.1.0, DAS Tool 1.1.5 |
| `Scripts/03_mag_qc_taxonomy` | MAG quality, dereplication, taxonomy, read classification | CheckM2 1.0.1, dRep 3.4.2, GTDB-Tk 2.4.0 (GTDB R10-RS226), Kraken2 2.1.3, Bracken 2.7 |
| `Scripts/04_phylogeny_ani` | Phylogeny and ANI | IQ-TREE2 2.2.2.2, FastANI 1.33 |
| `Scripts/05_mapping_abundance` | Competitive read mapping to the 23 dereplicated Campylobacter MAGs, two-step mapping to C. jejuni, relative abundance tables | Bowtie2 2.5.4, SAMtools 1.21, R 4.5.1 |
| `Scripts/06_function_amr` | Gene prediction, annotation, metabolism, AMR and virulence screens | Prodigal 2.6.3, Prokka 1.14.5, DRAM 1.3.5, KofamScan, KEGG-Decoder, ABRicate 1.0.0, ResFinder/PointFinder, BLAST+ 2.16.0, HMMER 3.4 |
| `Scripts/archive` | Earlier or exploratory scripts that are not needed to reproduce the manuscript results | |
| `docs` | `Bioinformatics_Pipeline.qmd` and its PDF: step-by-step description of the pipeline | |

## Running the scripts

The scripts were run on the NeSI/REANNZ high-performance computing platform with Slurm and environment modules. Paths such as `/nesi/...` (cluster) and `~/Downloads/...` (local R scripts) are examples from the original runs and must be edited to your own locations. Slurm account names are those of the original project.

## Figures and tables

| Item | Scripts |
|---|---|
| Supplementary Fig. 1, Supplementary Data 1 | `Scripts/05_mapping_abundance` (`01_` to `05_`) |
| Fig. 1, 2 | TODO: add script(s) |
| Fig. 3, Supplementary Fig. 2 and Supplementary Table 1 | TODO: add script(s) |
| Fig. 4, Supplementary Fig. 6 | TODO: add script(s) |
| Supplementary Fig. 3, 4, 5 | `Scripts/05_mapping_abundance` (`bt2_*`); TODO: add the alignment-score comparison script |
| Supplementary Fig. 8, 9 | `Scripts/06_function_amr`; TODO: add the Fisher test script |
| Source Data file | TODO: add the script that builds it |

## Data

Sequencing data: NCBI BioProject PRJNA1213876 and CNCB BioProject PRJCA065957. Source data for the figures are provided with the paper as a Source Data file.

## Third-party software

Kraken2 and Bracken output was combined and summarised with KrakenTools (https://github.com/jenniferlu717/KrakenTools, GPL-3.0), which is not redistributed here. Please obtain it from the original repository.

## Citation

Please cite this repository using the Zenodo DOI (to be added at release) and the manuscript. See `CITATION.cff`.

## Licence

MIT, see `LICENSE`.
