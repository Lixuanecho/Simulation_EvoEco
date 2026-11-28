#!/bin/bash
#PBS -N demographic
#PBS -l walltime=00:30:00
#PBS -l select=1:ncpus=1:mem=1gb
#PBS -J 1-20
#PBS -o hpc_logs/
#PBS -e hpc_logs/

# PBS array job for figure panel b (Imperial CX3): 20 sub-jobs, each runs
# demographic_cluster.R once. PBS_ARRAY_INDEX (1..20) becomes iter in R, which
# sets the random seed (set.seed(iter)) and the output file name
# (demographic_cluster_<iter>.rda), so every sub-job uses a different seed and
# no sub-job overwrites another.
#
# Copy (or git clone) the whole project to the cluster, then submit it FROM THE
# PROJECT ROOT (the folder that contains code/, results/ and hpc_logs/):
#   cd ~/Simulation_EvoEco
#   qsub "code/part 1/run_demographic_cluster.sh"
# Check progress with: qstat -u $USER -t
#
# Where things are saved (all relative to the project root):
#   results/part 1/demographic_cluster_<iter>.rda   saved by the R script
#   hpc_logs/<jobid>[<index>].<server>.OU            stdout of each sub-job
#   hpc_logs/<jobid>[<index>].<server>.ER            stderr of each sub-job
#                                  (e.g. hpc_logs/51056[1].pbs-8.OU from the 28 Nov run)
# The two "#PBS -o / -e hpc_logs/" lines above send the PBS logs to hpc_logs/.
# Because they name a folder rather than a file, PBS picks the file names shown
# above. PBS reads a relative path from the folder qsub was run from, and the
# folder must already exist. Without these two lines, PBS writes the logs to
# the folder qsub was run from, as demographic.o<jobid>.<index> and
# demographic.e<jobid>.<index> (like the 3 sample logs of the 23 Nov run).

echo "Sub-job ${PBS_ARRAY_INDEX} of ${PBS_JOBID} started on $(hostname) at $(date)"

# Load R on the compute node (list available versions with: module spider R).
# module load also sets the library paths R needs, so Rscript must not be
# called directly from its install path.
module load R/4.4.1-gfbf-2023b

# Jobs start in $HOME (not $TMPDIR), so move to the folder qsub was run from,
# which must be the project root. Stop with a clear message if it is not.
cd "$PBS_O_WORKDIR" || exit 1
if [ ! -f "code/part 1/demographic_cluster.R" ]; then
  echo "ERROR: submit this job from the project root (the folder that contains" >&2
  echo "       code/ and results/). qsub was run from: $PBS_O_WORKDIR" >&2
  exit 1
fi

# The R script saves its result straight into results/part 1/, so no mv step
# is needed.
Rscript --vanilla "code/part 1/demographic_cluster.R"
status=$?

echo "Sub-job ${PBS_ARRAY_INDEX} finished at $(date) with exit status ${status}"
exit ${status}
