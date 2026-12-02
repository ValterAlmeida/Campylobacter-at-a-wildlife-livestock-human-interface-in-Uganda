#GTDB-Tk - Taxonomic classification

#!/bin/bash -e
#SBATCH --account       massey03212
#SBATCH --job-name      GTDB-Tk
#SBATCH --time          05:00:00
#SBATCH --mem           128GB
#SBATCH --cpus-per-task 16
#SBATCH --error         %x_%j.err
#SBATCH --output        %x_%j.out

module purge
module load GTDB-Tk/2.4.0-foss-2023a-Python-3.11.6
# Reference data used in the manuscript runs: GTDB R09-RS220 (r220), /opt/nesi/db/gtdbtk_220 (recorded in gtdbtk.log)

gtdbtk classify_wf -x fa --cpus $SLURM_CPUS_PER_TASK --genome_dir _DASTool_bins/ --out_dir gtdbtk_out/
