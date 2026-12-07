#!/bin/bash
# ==============================================================================
#  Part 3: PBS array job (Imperial RCS, CX3). Submit from the PROJECT ROOT, one
#  experiment at a time, because each experiment is planned from the last:
#    qsub -v EXPERIMENT=1 "code/part 3/part3_run_hpc.sh"
#    qsub -v EXPERIMENT=2 "code/part 3/part3_run_hpc.sh"
#    qsub -v EXPERIMENT=3 "code/part 3/part3_run_hpc.sh"
#  50 jobs x 4 replicates = 200 replicates per scenario.
#  Keep three .o and three .e files from each submission for your repository.
# ==============================================================================
#PBS -N part3_debt
#PBS -l walltime=00:30:00
#PBS -l select=1:ncpus=1:mem=1gb
#PBS -J 1-50

# Exactly the module line that worked for the Part 1 cluster script on CX3
# (23 Nov). The first Part 1 attempt could not start R ("libdeflate.so.0"
# missing); loading this exact version fixed it.
module load R/4.4.1-gfbf-2023b

cd "$PBS_O_WORKDIR" || exit 1
echo "Experiment ${EXPERIMENT}, array index ${PBS_ARRAY_INDEX}, host $(hostname), start $(date)"
Rscript --vanilla "code/part 3/part3_run_hpc.R" "${EXPERIMENT}" "${PBS_ARRAY_INDEX}" 4
status=$?
echo "Finished $(date) with exit status ${status}"
exit ${status}
