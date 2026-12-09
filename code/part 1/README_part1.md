## Part 1: Stochastic demographic model (figure panels a and b)

### How to run
Everything runs from the project root (the `Simulation_EvoEco` folder, which
contains `code/` and `results/`). In a terminal, the whole Part 1 figure is
made with one command (a few seconds; it runs `panel_a.R` and `panel_b.R` and
then puts the two panels side by side):

```sh
Rscript "code/part 1/figure_part1.R"
```

or step by step:

```sh
Rscript "code/part 1/panel_a.R"              # panel a (~1 s)
Rscript "code/part 1/panel_b_extinction.R"   # summarise the 20 HPC result files
Rscript "code/part 1/panel_b.R"              # panel b
```

or in R/RStudio with the working directory set to the project root:

```r
source("code/part 1/figure_part1.R")         # everything, or step by step:
source("code/part 1/panel_a.R")
source("code/part 1/panel_b_extinction.R")
source("code/part 1/panel_b.R")
```

`panel_b.R` runs `panel_b_extinction.R` itself if
`results/part 1/panel_b_extinction.csv` is missing or older than any of the
`.rda` files (for example right after new results are copied back from the
cluster). Only base R is used.
Each script also finds the project root if it is started from a sub-folder of
the project, and stops with a clear message if it is started outside it.

### Figure
`figure_part1.R` draws the Part 1 figure on one 10 x 5 in page with the same
plotting functions as the single panels (5 x 5 in each):

- **Panel a**: total population size (log scale) over 24 time steps, starting
  from 100 adults (red) or 10 adults (blue). Solid lines: deterministic model;
  dashed lines: 5 example stochastic runs per starting size (local run,
  `set.seed(2026)`). The lines are labelled N0 = 100 and N0 = 10 at their
  right-hand end.
- **Panel b**: probability of extinction by time step 120 against the initial
  number of adults (3, 10, 30, 100), from 800 HPC runs per size. Error bars are
  exact binomial 95% confidence intervals (`binom.test`). Each point is
  labelled with its percentage and count, e.g. 40.6% (325/800);
  `place_labels()` in `panel_b.R` puts every label where it covers no line,
  error bar, point or axis.

### Simulations for panel b (HPC)
Use two terminals: one on your computer, and one logged in to the cluster with
`ssh <username>@login.cx3.hpc.imperial.ac.uk`.

1. Your computer, in the folder that contains `Simulation_EvoEco`: upload the project.

   ```sh
   scp -r Simulation_EvoEco <username>@login.cx3.hpc.imperial.ac.uk:~/
   ```

2. Cluster: submit from the project root.

   ```sh
   cd ~/Simulation_EvoEco
   mkdir -p hpc_logs
   rm -f "results/part 1/"demographic_cluster_*.rda   # old results, so they cannot mix with new ones
   qsub "code/part 1/run_demographic_cluster.sh"     # 20 sub-jobs, ~15 s each
   qstat -u $USER -t                                  # Q = queued, R = running, X = finished
   ```

3. Cluster, once `qstat` shows nothing: check and pack the results.

   ```sh
   ls "results/part 1/"demographic_cluster_*.rda | wc -l   # should be 20
   tar -czf ~/hpc_results.tar.gz "results/part 1/"demographic_cluster_*.rda hpc_logs
   ```

4. Your computer, in the project root: download, unpack and make panel b.

   ```sh
   scp <username>@login.cx3.hpc.imperial.ac.uk:hpc_results.tar.gz .
   tar -xzf hpc_results.tar.gz && rm hpc_results.tar.gz
   Rscript "code/part 1/panel_b_extinction.R"
   Rscript "code/part 1/panel_b.R"
   ```

Each sub-job saves `results/part 1/demographic_cluster_<iter>.rda`, and the PBS
logs go to `hpc_logs/`. Packing them with `tar` avoids typing the space in
`part 1` inside a remote `scp` path.

Local test without the cluster (saved in `results/part 1/local_test/`, so the
cluster results are never overwritten):

```sh
Rscript "code/part 1/demographic_cluster.R"
```

### Files
| File | Purpose |
|---|---|
| `code/part 1/Demographic.R` | Model functions (deterministic and stochastic). |
| `code/part 1/panel_a.R` | Panel a: deterministic run and 5 stochastic runs (seed 2026) from 100 and from 10 adults. |
| `code/part 1/demographic_cluster.R` | One HPC sub-job: 40 runs for each of 4 initial sizes, 120 steps. |
| `code/part 1/run_demographic_cluster.sh` | PBS array job (20 sub-jobs) that runs the script above. |
| `code/part 1/panel_b_extinction.R` | Counts extinctions in the 20 HPC files (exact binomial 95% CI). |
| `code/part 1/panel_b.R` | Panel b: probability of extinction by t = 120 against initial adults, with 95% CIs and labels. |
| `code/part 1/figure_part1.R` | Part 1 figure: runs `panel_a.R` and `panel_b.R`, then draws both panels side by side (10 x 5 in). |

### Outputs
| Folder | Files |
|---|---|
| `results/part 1 figures/` | `figure_part1.pdf`, `figure_part1.png` (both panels; the PNG is shown in README.md), `panel_a.pdf`, `panel_b.pdf` |
| `results/part 1/` | `demographic_cluster_1.rda` ... `demographic_cluster_20.rda` (HPC), `panel_a_data.rda`, `panel_b_extinction.csv`, `panel_b_extinction.rda` |
| `hpc_logs/` | `51056[<index>].pbs-8.OU` and `.ER`: stdout and stderr of 3 sample sub-jobs (1-3) of the 28 Nov run that made the current `.rda` files (PBS names them like this because the job script sends its logs to a folder). `demographic.o3055172.<index>` and `demographic.e3055172.<index>`: 3 sample sub-jobs of an earlier run on 23 Nov. |
