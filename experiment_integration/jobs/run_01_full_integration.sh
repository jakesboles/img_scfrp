#!/bin/bash
#SBATCH --account b1169
#SBATCH --partition b1169
#SBATCH --job-name 01_full_integration
#SBATCH --nodes 1
#SBATCH --ntasks-per-node 16
#SBATCH --mem 150G
#SBATCH --time 16:00:00
#SBATCH --output /projects/b1169/boles/img_scfrp/experiment_integration/logs/%x_%j.log
#SBATCH --verbose
#
# Resources scaled up from monocultures/jobs/run_05_integration_harmony.sh
# (96G/12h, for monoculture alone) -- this stage's combined cell set is
# monoculture's whole cohort plus coculture's microglia-only subset, so
# meaningfully larger than either arm's own integration step. Adjust if
# the actual run needs more.

module load R/4.4.0
module load hdf5/1.14.1-2-gcc-12.3.0

Rscript /projects/b1169/boles/img_scfrp/experiment_integration/r_scripts/01_full_integration.R
