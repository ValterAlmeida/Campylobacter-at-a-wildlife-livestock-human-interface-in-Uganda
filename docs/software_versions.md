# Software versions and supporting evidence

Versions were checked against run logs and job scripts from the original analyses on NeSI. Where no log was retained, this is stated.

## Confirmed from run logs

| Tool | Version | Evidence |
|---|---|---|
| MEGAHIT | 1.2.9 | "MEGAHIT v1.2.9" in 20 run logs |
| GTDB-Tk | 2.4.0, reference data r220 (GTDB R09-RS220) | `gtdbtk.log` of two runs (11 March 2025 and 24 April 2025) |

## From the module lines of the job scripts

| Tool | Version(s) |
|---|---|
| FastQC | 0.11.9 |
| Trimmomatic | 0.39 |
| BBMap | 38.95 (host-read filtering); 39.01 (mapping scripts for the C. jejuni investigation) |
| Bowtie2 | 2.4.5 (read mapping for binning); 2.5.4 (Campylobacter MAG mapping scripts, `Scripts/05_mapping_abundance`) |
| SAMtools | 1.15.1; 1.21 (`Scripts/05_mapping_abundance`); 1.9 (C. jejuni minimap2 scripts) |
| minimap2 | 2.28 |
| BEDTools | 2.31.1 |
| CONCOCT | 1.1.0 |
| CheckM2 | 1.0.1 |
| FastANI | 1.33 |
| Prodigal | 2.6.3 |
| Prokka | 1.14.5 |
| ABRicate | 1.0.0 |
| DRAM | 1.3.5 |
| HMMER | 3.4 |
| BLAST+ and BLASTDB | 2.16.0 and 2025-08 |
| AMRFinderPlus | 4.2.7 |
| Bracken | 2.7 |

## Kraken2 (k-mer classification, Fig. 3 and Supplementary Fig. 2)

The job script that produced the 2025 Kraken2/Bracken tables was not retained. What the files support:

- The tables are dated February to April 2025. Kraken2 2.1.6 was installed on NeSI in August 2025, so it was not used. The manuscript reports Kraken2 2.1.3 (installed 2023); 2.1.2 (installed 2021) cannot be excluded from the dates alone.
- The tables contain *C. vicugnae*, *C. devanensis* and *C. porcelli*. The NeSI database `standard-2022-07` has no taxonomy entries for them. The only NeSI database that does is `standard-2025-03` (built from the 28 December 2024 release).
- A later run (Kraken2 2.1.6, PlusPF database of 26 February 2026) exists in a separate analysis folder and was not used for the figures.

## Not independently confirmed

The manuscript value is given first, then the value in the script in this repository.

| Tool | Manuscript | Script |
|---|---|---|
| IQ-TREE2 | 2.2.2.2 | 2.2.0.5 (both exist as NeSI modules; no Campylobacter log retained) |
| DAS Tool | 1.1.5 | 1.1.1 in `Das_Tool.sh`; 1.1.5 in `binning_software.sh` |
| MaxBin2 | 2.2.7 | 2.2.6 |
| MetaBAT2 | 2.17 / 2.15 | 2.15 |
| seqmagick | 0.8.4 | 0.7.0 |
| MAFFT | 7.450 | 7.487 |

## Not used in the manuscript

SPAdes assemblies were generated during method development but are not part of the manuscript results.
