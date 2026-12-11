# Simulation_EcoEvo
 
This repository holds the stochastic simulation models for the *Scientific computing and simulation for ecology and evolution* coursework. It includes all the code, the simulation output needed to rebuild every figure, sample logs from Imperial College London's CX3 high-performance computing (HPC) service, and the development diaries.
 
| Part | Question | Code | Report figures |
| --- | --- | --- | --- |
| [One](#part-one-stochastic-demographic-population-model) | How do the deterministic and stochastic versions of a stage-structured population model differ, and how does extinction risk depend on initial population size? | `code/part 1/` | Figure 1 |
| [Two](#part-two-neutral-model-of-an-ecological-community) | What community does a neutral model reach at dynamic equilibrium, starting from maximum and from minimum species richness? | `code/part 2/` | Figure 2 |
| [Three](#part-three-neutral-model-of-extinction-debt-after-habitat-loss) | After habitat loss, how do habitat amount, fragmentation per se and connectivity change how fast the extinction debt is paid? | `code/part 3/` | Figures 3 and 4 |
 
## How to run
 
All commands should be run from the **project root**, that is, the folder that contains `README.md`, `code/` and `results/`. Folder names contain spaces, so keep the quotation marks.
 
```bash
git clone https://github.com/Lixuanecho/Simulation_EvoEco.git
cd Simulation_EvoEco
```
 
```bash
Rscript "code/part 1/figure_part1.R"      # Figure 1, reads the 20 HPC result files (about 1 s)
Rscript "code/part 2/neutral_model.R"     # Figure 2, simulates from scratch (about 2 s)
python3 "code/part 3/part3_diagram.py"    # Figure 3, conceptual diagram (under 1 s)
Rscript "code/part 3/part3_summarise.R"   # Part 3 summary, built from the 99 committed HPC result files (about 10 s)
Rscript "code/part 3/part3_figure.R"      # Figure 4, based on the summary above (about 1 s)
```
 
Then run the test suites:
 
```bash
Rscript "code/part 2/test_neutral_model.R"   # 50 checks (about 30 s)
Rscript "code/part 3/test_part3_model.R"     # 23 checks (about 2 s)
```
 
The cluster output from the HPC service is already saved in `results/`.
 
## Repository structure
 
```text
Simulation_EvoEco/
├── README.md                  documentation and the development diaries
├── PDF of results
├── code/
│   ├── part 1/                demographic model, panel scripts, PBS job script
│   ├── part 2/                neutral model and its tests
│   └── part 3/                fragmentation model, HPC scripts, summary, figures, tests
└── results/
    ├── part 1/                raw/ (20 HPC files), hpc_logs/ (3 samples), summary tables
    ├── part 1 figures/        Figure 1 and its two panels
    ├── part 2/                numbers behind Figure 2, test log
    ├── part 2 figures/        Figure 2
    ├── part 3/                raw/ (99 HPC files), hpc_logs/ (9 samples), summary
    └── part 3 figures/        Figures 3 and 4
```
 
- Numerical results are written to `results/part N/`, and generated figures to `results/part N figures/`.
- The simulation output is committed on purpose. The assignment brief requires the RDA files and sample `.o`/`.e` files from the HPC runs to be submitted. All 123 RDA files total 1.5 MB.
 
## Requirements
 
- R 4.3.3 locally and 4.4.1 on CX3 (module `R/4.4.1-gfbf-2023b`)
- Python 3.6 locally
- Access to Imperial HPC (CX3)
 
## Part one: Stochastic demographic population model

### The model and the code

This four-stage demographic model compares deterministic population growth with demographic stochasticity. Only adults reproduce, while survival, maturation and reproduction follow the probabilities specified in the assignment brief.

- **Deterministic model:** population dynamics follow fixed mean demographic rates.
- **Demographic stochasticity:** individuals experience independent random demographic events.
- **Environmental stochasticity (extension):** individuals experience shared environmental variation, while mean demographic rates remain unchanged.

Figure 1 compares population trajectories over 24 time steps and extinction probabilities by step 120. Extinction probabilities are estimated from 800 independent simulations per initial population size, with exact binomial 95% confidence intervals.

The environmental extension compares extinction risk under demographic stochasticity alone and under combined demographic and environmental stochasticity.

### How to run it

From the project root:

```bash
# Reproduce Figure 1 using the saved HPC results
Rscript "code/part 1/figure_part1.R"

# Environmental stochasticity extension
Rscript "code/part 1/run_environmental_part1.R"
Rscript "code/part 1/figure_part1_environmental.R"
```

The original model is implemented in `Demographic.R`, with 20 HPC result files stored in `results/part 1/raw/`. The environmental extension is implemented separately in `environmental_model.R`, with results saved in `results/part 1/environmental/`.

All figures are saved in `results/part 1 figures/`. HPC access is not required to reproduce them.

### How it was tested

The demographic model was checked against analytical branching-process predictions and by reproducing HPC sub-job 1 locally using the same random seed.

```bash
Rscript "code/part 1/demographic_cluster.R"
```

The environmental extension was validated against conditional extinction probabilities and theoretical expectations. All four simulated extinction probabilities fell within the corresponding theoretical validation criteria.


## Part two: Neutral model of an ecological community

### The model and the code

This zero-sum neutral model follows a community of J individuals with identical demographic probabilities. At each step, one individual dies and is replaced by the offspring of another randomly selected individual. Speciation occurs with probability ν. One generation consists of J/2 death–birth events.

Figure 2 examines:

- **Panel a:** convergence towards dynamic equilibrium from maximum and minimum initial species richness.
- **Panel b:** equilibrium species abundance distributions grouped into abundance octaves.

With the default settings (J = 100, ν = 0.1), the theoretical equilibrium richness is 25.89 species. Forward simulations use a 106-generation burn-in period, followed by 2,000 snapshots per run at intervals of 11 generations.

Backward-time coalescence provides independent predictions of richness trajectories and exact equilibrium samples.

### How to run it

```bash
Rscript "code/part 2/neutral_model.R"
```

The default parameters can be modified at the beginning of `neutral_model.R`.

```r
community_size  <- 100
duration        <- 200
speciation_rate <- 0.1
seed            <- 2026
```

Outputs:

- `results/part 2/neutral_model_part2.rda`
- `results/part 2 figures/neutral_model_part2.pdf`

### How it was tested

```bash
Rscript "code/part 2/test_neutral_model.R"
```

The test suite contains 50 checks covering boundary conditions, abundance conservation, reproducibility, agreement with theoretical expectations and computational performance.

Forward simulations and coalescence predictions are compared against the Ewens sampling formula. Test results are saved in `results/part 2/test_neutral_model_log.txt`.


## Part three: Neutral model of extinction debt after habitat loss

### The model and the code

This stochastic individual-based model examines how habitat amount, fragmentation per se and interfragment dispersal influence extinction debt.

The pre-loss community contains 5,000 individuals sampled directly from neutral equilibrium using coalescence. Following habitat loss, J individuals are retained and allocated to equal-sized fragments. The landscape is closed, with no external immigration or post-loss speciation.

Three experiments progressively extend the model:

| Experiment | Question | Design |
| --- | --- | --- |
| 1. Habitat amount | How does remnant size determine the timescale of species loss? | J = 100–2,000; θ₀ = 10 or 40 |
| 2. Fragmentation | How does subdivision affect local and landscape richness? | J = 500; k = 1–100; m = 0 |
| 3. Connectivity | How does dispersal alter diversity across spatial scales? | J = 500; k = 10 or 50; m = 0–1 |

The model tracks fragment-scale richness (α), landscape-scale richness (γ), richness half-life and long-term extinction debt. Richness half-life is distinguished from debt repayment time because fragmentation can alter asymptotic richness.

Forward simulations are compared with coalescent predictions and the Ewens sampling formula for isolated fragments.

Each scenario uses 132 independent replicates, distributed across 99 HPC tasks (33 per experiment). Raw results and sample HPC logs are retained for reproducibility.

### How to run it

```bash
# Figure 3: conceptual diagram
python3 "code/part 3/part3_diagram.py"

# Summarise saved HPC results
Rscript "code/part 3/part3_summarise.R"

# Figure 4: simulation results
Rscript "code/part 3/part3_figure.R"

# Numerical results reported in the coursework
Rscript "code/part 3/part3_numbers.R"
```

The main model is implemented in `part3_model.R`. HPC simulations are managed by `part3_run_hpc.R` and `part3_run_hpc.sh`.

Outputs are stored in `results/part 3/`, with figures saved in `results/part 3 figures/`. All figures can be reproduced without HPC access.

A reduced local simulation can also be run:

```bash
Rscript "code/part 3/part3_local_test.R"
```

### How it was tested

```bash
Rscript "code/part 3/test_part3_model.R"
```

The test suite checks abundance conservation, dispersal boundaries, reproductive sampling, reproducibility, richness metrics and agreement between forward simulations and coalescent predictions.
 

## Development Diaries

### Development_diary_1 (2026-11-24 22:27)

### Catch-up on 16-23 Nov

- In the first few days, I built a clear framework for the demographic and neutral models and reviewed the lectures and assignments in detail.
- From today until the end of the course, I'll push a development diary entry every day. These entries will serve as a space for brainstorming.

### 18–21 Nov

**Understanding the model**

- Over the past few days I used Claude to work through what every function and definition in `Demographic.R` and matrix info for part 1.pdf actually means.
- In particular, I looked at the deterministic simulation functions (`initial_state`, `simulation_length` and `projection_matrix`) and at how the randomness gets added in.

**Prediction for panel a**

- Once I'd got my head around how the model works, my guess was that in the deterministic model, the populations starting from 10 and 100 individuals would follow parallel trends on a log scale over longer time steps.

**Bug fixes in `Demographic.R`**

When I ran `Demographic.R`, I found a few bugs and fixed them. I used Claude to explain how the functions work, but I wrote the code myself once I properly understood them:

(1) `multinomial()` calls `rmultinom(n=11, ...)`, but only one draw (n = 1) is ever used, so I changed it.

(2) `survival_maturation()` calls a function called `sum_vect()`, but it's never defined anywhere. I spotted this after Isabel asked James about it in class.
My fix was to define `sum_vect(x, y)` so it pads the shorter vector with zeros and then adds the two element-wise.

(3) I noticed that when `sum(probs) > 1`, the code just prints a message and carries on, so `death` goes negative and `rmultinom` throws an error. So I switched it to `stop()` and added a floating-point tolerance.

(4) `population_size` is pre-allocated, so that `if` condition can never be true, and I deleted it.

**Random seeds and seed hacking**

Apart from that, I was curious whether the same `set.seed()` would give exactly the same results.

So I ran the stochastic simulation five times and found that in some runs, the population in Part 1 panel a that starts with 10 individuals dies out within the 24 time steps.

I asked Claude why. It said that changing `rmultinom(n=11)` to `n=1` changes how the random number stream gets used up, so the same seed now gives different results.

To avoid cherry-picking runs based on the results (i.e. seed hacking), I used the results from the first run in the figure.

### 22 Nov

**Scripts for panel a and panel b**

I finished off three scripts. `panel_a.R` runs locally: the deterministic model once, plus five stochastic runs each from 100 and from 10 adults, with `set.seed(2026)`. `demographic_cluster.R` is for the cluster, and `panel_b_extinction.R` pulls the cluster output together. The plan was to run it on the HPC and use the results to plot panel b.

**Prediction for panel b**

I talked through the design and implementation with Claude. My prediction on Sunday was that extinction probability tends to zero as the initial population gets very large, and is highest at small initial adult population sizes (log scale).

**First attempt on the HPC**

I did manage to log into Imperial's HPC, but my first session on CX3 was pretty rough. The `module` command and the R module just wouldn't load, and once I'd sourced Lmod, `module load` hung. I tried calling Rscript directly using its full install path, but all 20 sub-jobs exited within seconds, and the error files showed `libdeflate.so.0: cannot open shared object file`. Claude gave me loads of ideas over about three hours, but I still couldn't get it to run. I haven't tested `demographic_cluster.R` locally yet; I plan to do that tomorrow.

### Development_diary_2 (2026-11-25 22:37)

### Catch-up on 23–25 Nov

**HPC progress**
 
- RCS emailed about "HPC CX3 Phase 2 held jobs": some jobs were held because PBS Pro tried to start them on CPUs that the previous job had not yet freed. This may have affected some of my jobs too, but the libdeflate.so.0 error in my first attempt was more likely caused by R not being loaded through module load.
- With James's help, I rewrote the job script to run `module load R/4.4.1-gfbf-2023b` followed by a plain `Rscript --vanilla demographic_cluster.R`. This produced the `.rda` files needed for panel b.

**How panel b works**

- My understanding of the panel b workflow: an HPC array job simulates and saves every time series, then two local scripts count the extinctions and plot them.
- Claude helped me understand where the randomness in panel b comes from. The simulations are stochastic, but once the random seed is fixed, the figure itself is not random. Each point is an estimate from 800 stochastic runs, so it carries sampling error. Each adult breeds with probability p = 2.6 / mean clutch size (≈ 4.89) ≈ 0.53, and clutch sizes are drawn from `clutch_distribution`.

**Part 1 panel b pseudocode**
 
One sub-job (`demographic_cluster.R`)
 
```
iter <- PBS_ARRAY_INDEX, or 1 when testing locally
set.seed(iter)
for N0 in (3, 10, 30, 100):
    repeat 40 times:
        series <- stochastic_simulation(start = (0, 0, 0, N0), steps = 120)
        append series to results[["adults_N0"]]
    print how many of the 40 series end at 0      # goes to the .o file
save results and settings to demographic_cluster_<iter>.rda
```
 
One time step (`stochastic_step`)
 
```
new <- (0, 0, 0, 0)
for each stage i in 1..4:                          # survival and maturation
    new <- new + multinomial(state[i], growth_matrix[, i])   # deaths dropped
breeders  <- rbinom(1, state[4], p_rec)            # p_rec = 2.6 / 4.89
offspring <- sum of 'breeders' clutch sizes drawn from clutch_distribution
new[1]    <- new[1] + offspring                    # breeders = adults at the start of the step
return new
# stochastic_simulation() repeats this 120 times and stops early once the total is 0
```
 
Extinction summary (`panel_b_extinction.R`)
 
```
for each file demographic_cluster_*.rda:           # warn if there are not 20
    load it into its own environment
    for N0 in (3, 10, 30, 100):
        final <- total population (sum of all stages) at the last step of each of its 40 series
        n_runs[N0]    <- n_runs[N0] + 40
        n_extinct[N0] <- n_extinct[N0] + count(final == 0)
p_extinct <- n_extinct / n_runs
ci        <- binom.test(n_extinct, n_runs)$conf.int    # exact 95% CI
write panel_b_extinction.csv
```
 
Plot (`panel_b.R`)
 
```
plot p_extinct with CI bars on a log x-axis
label each point, e.g. "40.6% (325/800)"
colour 10 adults blue and 100 adults red, as in panel a
```
 
### Development_diary_3 (2026-11-28 19:27)

**Git workflow**

I initially planned to finish coding each part before pushing it. After speaking with James, I realised I should push all datasets and code changes as I go so the repository records how the work develops. I fixed inconsistencies across the Part 1 scripts and pushed the first version. I ran the scripts from the repository root, and each exited with code 0. They now save data to `results/part N/` and figures to `results/part N figures/`.

**Panel a**

I noticed that the five stochastic trajectories changed each time I ran the script. I used `set.seed(2026)` to make the final figure reproducible. Of the five runs starting with 10 adults, one had just one individual left at t = 22–24 and survived to the end. The other four finished above the deterministic trajectory.

I wanted to know how common that pattern was, so I asked Claude to run 1,000 simulations starting with 10 adults. At step 24, 59% of the runs were below the deterministic trajectory, but only 1.5% had gone extinct by then. I kept the five trajectories required for the final figure.

**Panel b error bars**

I compared ±1 standard error (SE) with exact 95% binomial confidence intervals (CIs). I calculated the SE as $\sqrt{p(1-p)/n}$, where $p$ is the observed extinction proportion and $n = 800$ runs per starting population size.

| Initial adults | Extinctions / 800 | Estimated proportion ±1 SE | Exact 95% CI |
|---|---|---|---|
| 3 | 325 | 0.389–0.424 | 0.372–0.441 |
| 10 | 50 | 0.054–0.071 | 0.047–0.082 |
| 30 | 1 | 0–0.0025 | 0.00003–0.0069 |
| 100 | 0 | 0–0 | 0–0.0046 |

I chose exact 95% CIs. Under a normal approximation, ±1 SE gives about 68% coverage. I could also see the limitation of using SE at 100 adults. With 0 extinctions in 800 runs, the estimated SE was zero, while the exact 95% CI still had an upper limit of 0.0046.

I combined panels a and b into one figure.

![Fig. 1](results/part%201%20figures/figure_part1.png)

**Fig. 1.** Population size and extinction probability in deterministic and stochastic versions of a stage-structured demographic model. a) Total population size across all life stages over 24 time steps, starting with N₀ = 100 (red) or N₀ = 10 (blue) adults. b) Probability of extinction by step 120 against initial adult population size. Each point shows the proportion of 800 independent stochastic runs (20 parallel jobs × 40 runs) that went extinct. Labels give the percentage and number of runs that went extinct. Error bars show exact binomial 95% confidence intervals.

**Checking my Diary 1 prediction**

I predicted that extinction risk would be highest in small populations and approach zero as the starting population grew. I found this pattern in the HPC results. By step 120, the observed extinction proportion fell from 40.6% with 3 adults (325/800) to 6.25% with 10 (50/800), 0.125% with 30 (1/800), and 0% with 100 (0/800).

**Why extinction risk fell so quickly**

I interpreted this decline in terms of independent lineages. Each founding adult starts one line, and the population survives as long as any line persists. Claude used the probability generating function of the branching process to calculate the probability that one line dies out by step 120, giving $q \approx 0.742$. With $N$ founding adults, the probability that all lines die out is $q^N$. Each additional adult therefore reduces extinction risk by about 26% relative to its previous value.

I compared the predictions from $q^N$ with my simulation results. The predicted risks were about 41%, 5.1%, 0.013%, and nearly zero for 3, 10, 30, and 100 adults, respectively. All four fell within their exact 95% CIs. In this model, demographic stochasticity has its greatest relative effect in small populations. Without density dependence or environmental stochasticity, fluctuations across independent lineages increasingly offset one another as the population grows, so relative deviations from the deterministic trajectory become smaller.

### Development_diary_4 (2026-11-29 18:43)

**Started Part 2**

My coding logic for this part is based on neutral theory. The community is represented by a vector of J = 100 individuals, each carrying a species label. One individual is randomly selected to die, and another is randomly selected to reproduce, with its offspring filling the vacant position. With probability ν, the offspring forms a new species; otherwise, it inherits the species identity of its parent. One generation consists of J/2 neutral steps.

**Function inputs, outputs and design**

- `species_abundance_octaves`: Takes a species abundance vector as input and returns a vector whose nth element represents the number of species with abundances in the interval $[2^{n-1}, 2^n)$.
- `neutral_step`: Takes the community, ν and `next_id` as inputs and returns `list(community, next_id)`. One individual is sampled uniformly from the J individuals to die, and a parent is sampled uniformly from the remaining J−1 individuals. With probability ν, a new species is formed; otherwise, the offspring inherits the parent's species identity. The total community size J remains constant.
- `neutral_generation`: Samples all death, parent selection and speciation events at once, but updates the community sequentially because the community state at each step may influence subsequent reproductive outcomes.
- `simulate_run`: Takes the initial community, ν, number of generations to record, burn-in period, sampling interval and sample size as inputs, and returns `list(richness, mean_octaves)`. It simulates community dynamics generation by generation, records species richness over the first T generations (panel a), and samples the community every Δ generations after the burn-in period B to calculate the mean species abundance distribution across octaves (panel b).

**Prediction for panel a**

Drawing an analogy with the immigration–extinction equilibrium in island biogeography, I predict that species richness in communities starting from two extreme initial conditions will converge towards the same dynamic equilibrium. The community starting with J species will lose species through ecological drift, whereas the community starting with a single species will gain species through speciation. Both trajectories are expected to approach an equilibrium at which the expected rates of speciation and extinction are equal.

**AI use**

I used Claude to help me understand Hubbell's neutral theory, species abundance distributions and the concepts underlying two key functions (`species_abundance_octaves` and `neutral_step`). Claude also assisted me in drafting the forward simulation functions (`neutral_step`, `neutral_generation` and `simulate_run`), which I then revised.

**Useful AI prompt**

"Explain how species richness changes over time by drawing an analogy with the immigration–extinction equilibrium in island biogeography." I drew on my previous undergraduate research on island biogeography to develop this analogy.

---

### Development_diary_5 (2026-11-30 22:03)

#### Part 2: Pseudocode for Coalescence Simulation

**Inputs:** Community size $J$ and speciation probability $\nu$.

**a)** Initialise `lineages` as a vector of length $J$ containing only ones.

**b)** Pre-allocate a zero-filled vector `abundances` of length $J$ and set the species counter $S=0$.

**c)** Set the number of active lineages $N=J$ and the number of events $m=J-1$.

**d)** Calculate the conditional speciation probability for $n=J,\ldots,2$:

$$
q_n=\frac{\nu}{\nu+(1-\nu)\frac{n-1}{J-1}}
$$

For $\nu<1$, this is equivalent to the lecture formula:

$$
q_n=\frac{\theta}{\theta+n-1},
\qquad \theta=\frac{\nu(J-1)}{1-\nu}
$$

**e)** Pre-generate a random lineage index $j_k$ for each event, where $n_k=J-k+1$:

$$
j_k=\lfloor U_{1,k}n_k\rfloor+1
$$

**f)** Pre-generate a partner index $i_k\neq j_k$:

$$
i'_k=\lfloor U_{2,k}(n_k-1)\rfloor+1,
\qquad i_k=i'_k+\mathbf{1}(i'_k\geq j_k)
$$

**g)** Pre-generate the event type $X_k=\mathbf{1}(U_{3,k}<q_{n_k})$, where all $U$ are independent uniform random draws on $(0,1)$.

**h)** For each event $k=1,\ldots,m$, set $j=j_k$ and $i=i_k$:

- If $X_k=1$ (speciation), increase $S$ by one and record `lineages[j]` in `abundances[S]`.
- If $X_k=0$ (coalescence), merge the two lineages:

  $$
  \mathrm{lineages}[i]\leftarrow
  \mathrm{lineages}[i]+\mathrm{lineages}[j]
  $$

**i)** Replace the selected lineage with the last active lineage: `lineages[j] <- lineages[N]`.

**j)** Set $N\leftarrow N-1$. Only the first $N$ entries remain active.

**k)** Repeat (h)–(j) until $N=1$.

**l)** Increase $S$ by one and record the final lineage in `abundances[S]`.

**m)** END: Return the first $S$ species abundances in descending order, satisfying $\sum_{s=1}^{S}A_s=J$.

---

#### Part 2: Function testing and model validation

See `code/part 2/test_neutral_model.R` for the full code.

* Each function is unit-tested against known inputs and expected outputs, including edge cases.
* Abundance conservation is checked throughout both simulations: community size remains constant in the forward simulation, while the combined abundance of active lineages and recorded species remains equal to \(J\) in the coalescence simulation.
* Simulated species richness and octave-binned abundance distributions are compared with theoretical expectations, including the Ewens sampling formula.
* Coalescence results are compared with forward simulations to check that the two agree statistically.

#### Part 2: Predictions

* Panel a: See Diary 4 for predictions. Based on neutral theory, the mean equilibrium species richness was predicted to be approximately 25.89 for $J = 100$ and $\nu = 0.1$ (calculated analytically from the Ewens sampling formula).
* Panel b: A right-skewed species abundance distribution was expected, with many rare species and few abundant species, along with statistical agreement between the forward simulations and the coalescence predictions.

**AI use**

I used ChatGPT to understand coalescence theory, conditional probability and geometric distributions, and to help interpret pseudocode and design tests. I then implemented the algorithm based on classroom pseudocode and validated it using boundary conditions, abundance conservation, theoretical expectations and forward simulations.

**Useful AI prompt**

Explain the conditional probabilities in the coalescence algorithm and why geometric waiting times can be omitted when simulating equilibrium species abundances.

---

### Development_diary_6 (2026-12-02 22:24)

**Revisiting the coalescence pseudocode from Diary 5**

1. Each individual in the sample starts as its own lineage.
2. Working backward in time, at each step pick one of the n active lineages uniformly at random. This represents the most recent death at that lineage's site.
3. With probability ν, the individual that replaced the dead one is the founder of a new species. The lineage ends, and all the sample individuals it carries form one species.
4. With probability 1 − ν, draw the parent's location from the same dispersal kernel as in the forward model and move the lineage there. If another lineage already occupies that site, the two coalesce.
5. Once all lineages have ended, each cluster of sample individuals sharing a lineage is one species, and its size is that species' abundance. This gives the sample's species abundance distribution (SAD).

Reference - Rosindell, J., Wong, Y. and Etienne, R.S., 2008. A coalescence approach to spatial neutral ecology. *Ecological Informatics*, *3*(3), pp.259-271.

**Part 2 design decisions and changes since Diary 5**

In the coalescence simulation for panel a, I used the same lineage history for both initial conditions. I only distinguished between the two starting conditions when I traced the lineages back to generation 0: for the maximum-richness starting condition, each remaining lineage contributes one species; for the minimum-richness starting condition, all remaining lineages together contribute just one species. A single coalescence simulation can therefore give a richness estimate for each starting condition.

Burn-in choice：

I decided to use the coalescence model to estimate the burn-in period. My understanding of the question that burn-in addresses is: **When sampling begins, how likely is it that the initial conditions can still affect the results? I therefore needed to choose a fairly conservative value. My final choice was 5 SD above the mean**. 

Compared with adding 3 SD, waiting another 25 generations reduces the probability that the initial conditions could still affect the results from about **1/100** to about **1/1,500**.

| Burn-in rule | Generations to wait before sampling | Probability that at least two lineages can still be traced back to generation 0 |
|---|---|---|
| Mean time only | 43 generations | 41.17% |
| Mean time + 3 SD | 81 generations | 1.01% |
| Mean time + 5 SD | 106 generations | 0.068% |

---

**Workflow review of Part 2：**

For Part 2, I broke the assignment down into panel a, panel b and the stretch goal. After working through the underlying mathematics and biology, I wrote the code and then added tests for edge cases. When the tests revealed a problem, I revised the plotting code. I’ll follow the same workflow for Part 3.

**Part 3 – Narrowing down my research question**

For Part 3, I will use a neutral community model to test how fragmentation per se affects the rate of extinction debt repayment. The model will compare one large patch with several small, isolated patches of the same combined area. Starting immediately after habitat loss, I will track changes in species richness at both the patch and landscape scales. Based on the literature, I have two predictions.

1. Patch scale (α diversity). Stronger ecological drift in smaller patches may cause species to disappear locally sooner. I therefore expect mean species richness per patch to decline faster in the fragmented landscape than in the single large patch.
2. Landscape scale (γ diversity). A species that disappears from one patch may still survive in another. If different patches retain different species, I expect total species richness across the fragmented landscape to decline more slowly over the longer term than in the single large patch.

Reference
- Thompson, S.E., Chisholm, R.A. and Rosindell, J., 2019. Characterising extinction debt following habitat fragmentation using neutral theory. *Ecology letters*, *22*(12), pp.2087-2096.
- Tilman, D., May, R.M., Lehman, C.L. and Nowak, M.A. (1994) 'Habitat destruction and the extinction debt', *Nature*, 371(6492), pp. 65–66.
- Fahrig, L. (2017) 'Ecological responses to habitat fragmentation per se', *Annual Review of Ecology, Evolution, and Systematics*, 48, pp. 1–23.

**AI use**

I used ChatGPT to help me find recent papers on habitat fragmentation and extinction debt and identify potential research gaps.

**Useful AI prompt**

Search Google Scholar for the most recent studies and highly cited foundational papers on habitat fragmentation and extinction debt.

### Development_diary_7 (2026-12-03 22:53)

### Part 3: Experimental Design Decisions

**Question**

With the total amount of habitat held constant, does simply cutting the habitat into pieces (i.e., fragmentation per se; Fahrig 2017) change how quickly the extinction debt is paid off? 

Initial hypothesis: what fragmentation per se changes is where species loss stops.

**Model**

A closed neutral model. At each step, one individual dies at random, and the vacancy is filled by the offspring of another individual. The parent comes from the same fragment with probability 1 − m, and from a different fragment with probability m.

- Why a neutral model: no species is better or worse than any other, so who reproduces and who dies is purely down to chance. Any difference between the experiments can therefore only come from how the habitat is divided, not from species traits.

- Why a closed model: no new species arise after habitat loss, so species can only be lost, never gained. The whole decline is the debt being paid off.

- One generation = J/2 death–birth events: each event involves two individuals (one dies, one acts as the parent), so over J/2 events each individual is involved once on average.

---

**Initial community**

5,000 individuals, with a few very common species and most species very rare, similar to a real forest. θ₀ controls how species-rich the original community is. I use θ₀ = 10 and 40 (one species-poor, one species-rich) to test whether the conclusions depend on initial richness.

**Three experiments:**

J individuals are kept at random (as if most of a forest had been cut down and the surviving trees were a random subset). My initial plan is to keep them in three ways:

- Experiment 1: kept as one continuous block. This is the control.
- Experiment 2: cut into k fragments that are completely isolated from one another. This adds fragmentation per se on top of habitat loss.
- Experiment 3: cut into k fragments with migration probability m. This tests whether connectivity can offset fragmentation.

**Metrics to be used**

Track both γ (how many species remain in the whole landscape) and α (how many species remain in each fragment, on average). Fragmentation may make each fragment lose species faster, yet allow the landscape as a whole to keep more species.

Half-life t½: the number of generations it takes, from the moment the habitat is destroyed, for the number of species to fall by half.

**Thoughts on figure design:**

- Use a logarithmic x-axis: 0, 1, 10, 10², 10³, 10⁴. This way, the first few generations and timescales of 10,000 generations can be compared in the same figure.

- Use shaded bands to show the uncertainty range, to enhance the reliability of the results.

**Next step:**  

Start writing code based on these ideas.

**AI use**

I asked Claude to explain, in intuitive and concrete terms, what γ, α and t½ represent. When I was reading the literature (the same reference as in Diary 6), Claude first translated the paper into a side-by-side format, with the English original on the left and Chinese on the right, to help me skim the information quickly. When I came across concepts I didn't understand, Claude explained specifically what biological information these results could tell me. This supported my understanding and decision-making.

---
### Development_diary_8 (2026-12-05 21:00)

#### Review and corrections of Diaries 6 & 7

1. For consistency, the term "patch" will be replaced with "fragment", so that it contrasts with "landscape": fragment scale (α diversity) vs landscape scale (γ diversity).
2. The prediction in Diary 6 will be replaced by the design in this diary entry. Building on the original metrics, this diary extends the model itself. The research questions have been expanded to a more comprehensive scope.
3. The research questions have been expanded on the basis of the "Three experiments" section of Diary 7.

---

#### Part 3: Model design and code writing

After reading the references, my preliminary ideas for the questions I want the model to answer are as follows:

1. Under the one-remnant design, at what rate is the extinction debt paid off? And how do different values of θ₀ affect the timescale of the extinction debt (calculated in units of half-life)?
2. If the habitat remaining after habitat loss is divided into k fragments, what effect do different values of k have on species richness over a timescale of generations? Do the results of simulating the model match the calculated Ewens expectations?
3. Connectivity is defined as the number of individuals immigrating into each fragment per generation. Under different dispersal scenarios (none, 0.05, 0.5, 5), what changes occur in species richness across the landscape as a whole? In addition, take a snapshot and use it to assess the direction in which different dispersal scenarios and values of k change diversity at the fragment scale (α diversity) and at the landscape scale (γ diversity).

The design of the figures in the Results will also be based on the questions above. For the pseudocode of the design, see tomorrow's diary entry.

#### Part 3: Predicted results

- The more diverse a community is initially, the faster it loses species in proportional terms.
- Simulated species richness should be broadly consistent with the Ewens expectation.
- Because this is a closed system, species richness will increasingly converge and may eventually even fall to a single species.
- Fragmentation will accelerate the rate of species loss at the fragment scale.
- With stronger connectivity, dispersal can increase the number of species in each fragment, but fragments will become increasingly similar to one another, and overall species richness will decline.

**Next step**

The assignment requires us to "specify a stochastic individual based simulation model", but my design consists of a neutral community model + a closed model + random loss, and it does not involve random population fluctuations. Tomorrow, through rigorous logical design, I will consider whether this part meets the requirements.

In my design, individuals do not differ from one another in any way other than species and location, and they have no states that change over their lifetime (age, size, resources).

The reasons for excluding speciation also need further thought with reference to the literature, to establish whether my justification is reasonable.

**AI use**

Claude helped me organise the points of agreement and the basic background knowledge in the conclusions of the relevant papers I had downloaded, and clearly explained the biological principles involved in extinction debt. I now have a deeper understanding of the habitat loss model I am going to design.

---

### Development_diary_9 (2026-12-06 23:52)

#### Review and corrections of Diary 8

The Part 3 model is a stochastic individual-based model, and the judgement in Diary 8 was wrong. Randomness enters at four points: (1) whether each individual survives habitat loss, and which fragment it ends up in; (2) which individual dies; (3) whether the parent is local (1 − m) or an immigrant (m); and (4) which individual is chosen as the parent. 

My earlier mistake was to confuse the individual with the community: individuals themselves do not change, but the set of individuals that makes up the community changes all the time. Closing the landscape removes immigration from outside and speciation, which leaves ecological drift as the only process. Rather than removing randomness, this makes random fluctuation the only driver of change.


The reason for excluding speciation: if the speciation rate (ν) were still applied after habitat loss, new species would keep appearing out of nowhere in the small fragments and would offset the extinctions that should occur. Only by setting ν_post = 0, so that ecological drift is the only process left in the remnant, does the measured t½ reflect the rate at which the extinction debt is paid off.



#### Part 3: Model design (based on `neutral_model.R` from Part 2)

1. The zero-sum neutral step from Part 2 is kept: one individual dies and is replaced by the offspring of another individual, and this offspring becomes a new species with probability ν (ν = 0 after habitat loss). In Part 3 this step takes place inside each of the k fragments, and with probability m the parent of the new individual comes from another fragment.
2. The burn-in is removed. Instead, Part 2's `coalescence_abundances()` is used to draw the pre-loss landscape directly at equilibrium.
3. Part 2's `coalescence_probs()` is used to run the coalescent, which checks the results of the forward individual-based simulation. If the two independent methods agree, the simulation and the calculations are implemented correctly.

**AI use**

Claude helped me calculate the effect of including speciation (ν) on the model itself: "Retaining ν = θ₀/(J₀ − 1 + θ₀) after loss lengthened t½ by a third at J = 500, θ₀ = 10." To make the rate at which the extinction debt is paid off clearer, I removed speciation from the post-loss model.

---

### Development_diary_10 (2026-12-08 01:50)
 
#### Part 3 code design
 
The simulations in Part 3 are inspired by Thompson et al. (2019). My extension changes the question from how much is owed to how quickly it is paid off, focusing on the time course of species loss.
 
The experiments in Part 3 map onto different parts of their framework. Experiment 1 varies J, the number of individuals in the remaining habitat, which corresponds to what they call "effective area". Experiment 2 holds J fixed and increases the number of fragments k from 1 to 100. This corresponds to their clustered landscapes. Experiment 3 varies the dispersal rate m between fragments. This rate is equivalent to effective connectivity.
 
**Input parameters**
 
- pre-loss community size (J0)
- retained community size (J)
- number of fragments (k)
- dispersal probability (m)
- pre-loss fundamental biodiversity number (θ0)
- post-loss speciation probability (ν_post)
- recording generations (record_gens)
 
**Pseudocode for forward simulation of the neutral model after habitat loss**
 
- **a)** Calculate $\nu_{\text{pre}} = \theta_0/(J_0 - 1 + \theta_0)$ (inverse of $\theta = \nu(J_0 - 1)/(1 - \nu)$).
- **b)** Set `abundances <- coalescence_abundances(J0, ν_pre)`.
- **c)** Initialise a vector `community` of length $J_0$ holding `abundances[s]` copies of species $s$, in random order.
- **d)** Keep $J$ individuals of `community`, drawn at random without replacement. Set $N_f = J/k$; positions $(f - 1)N_f + 1$ to $fN_f$ form fragment $f$.
- **e)** Initialise $g = 0$; record $\gamma$ (number of species in `community`) and $\alpha$ (mean number of species per fragment).
- **f)** Choose a dying position $d$ uniformly at random.
- **g)** Choose a parent position $p$ uniformly from the other $N_f - 1$ positions in the fragment of $d$.
- **h)** If $k > 1$, pick `randnum` $\sim U(0, 1)$; if `randnum` $< m$, instead choose $p$ uniformly from the $(k - 1)N_f$ positions in other fragments.
- **i)** Pick a new `randnum` $\sim U(0, 1)$; if `randnum` $< \nu_{\text{post}}$, assign a new species to `community[d]`; otherwise set `community[d] <- community[p]`.
- **j)** Repeat (f)–(i) $J/2$ times (one generation; for odd $J$, rounded up or down with probability 1/2), then set $g \leftarrow g + 1$.
- **k)** If $g \in$ `record_gens`, record $\gamma$ and $\alpha$.
- **l)** If $g <$ `max(record_gens)`, repeat from (f) to here.
- **m)** END: $\gamma$ and $\alpha$ at each recording generation are stored in `out`.
 
**Explanation:**
 
- (a)–(c): The pre-loss community is generated using the coalescent algorithm from the lecture.
- (f)–(i): Following the neutral model rules from the lecture, an individual dies and the vacancy is filled either by the offspring of another individual or, with probability ν, by a new species.
- (j): One generation equals J/2 steps.
- Additions beyond the lecture notes: (d) habitat loss and division into equal-sized fragments; (h) dispersal between fragments (Wright's island model).
 
**Pseudocode of the coalescence test for isolated fragments (m = 0)**
 
- **a)** Set $N_f = J/k$. For $n = N_f, \dots, 2$ lineages, calculate the per-death probability of an event (coalescence or speciation) in a fragment and the probability that an event is speciation (Part 2 `coalescence_probs`).
- **b)** For fragment $f$, cumulatively sum geometric waiting times (in deaths) backwards in time to give `event_time` for each of the $N_f - 1$ events; classify each event as speciation with the probability from (a).
- **c)** For each interval $\Delta t$ between successive `record_gens`, draw the deaths in fragment $f$ from $\text{Binomial}(\Delta t \cdot J/2,\ N_f/J)$; cumulatively sum them to give `local_steps` for each $t \in$ `record_gens`.
- **d)** Set `done` = number of events with `event_time` $\le$ `local_steps`, `remain` = $N_f - \text{done}$ and `n_spec` = number of speciation events among the first `done` events.
- **e)** Set $\alpha_f = n_{\text{spec}} + S(\text{remain})$, where $S(n) = \sum_{i=0}^{n-1} \frac{\theta_0}{\theta_0 + i}$ is the Ewens expected richness of $n$ lineages.
- **f)** Repeat (b)–(e) for every fragment; set $\gamma = \sum_f n_{\text{spec}} + S\left(\sum_f \text{remain}\right)$ and $\alpha = \text{mean}(\alpha_f)$.
- **g)** Repeat (b)–(f) `n_reps` times; average $\gamma$ and $\alpha$.
- **h)** END: predicted $\gamma$ and $\alpha$ at each $t \in$ `record_gens` are stored in a matrix.
 
**Explanation:**
 
- Adapted from the lecture notes (speciation $\nu$, coalescence $(1-\nu)(N-1)/(J-1)$): here $J$ becomes the fragment size $N_f$, $\nu$ becomes $\nu_{\text{post}}$, and each death hits one of the $n$ lineages with probability $n/N_f$.
- The algorithm in the lecture notes traces back until only one lineage remains, which yields the equilibrium state.
- This study traces back only to the moment of habitat loss. We therefore first draw the number of deaths in the fragment during this period from a binomial distribution, and then determine which events occurred before that point.
- (e)–(f): The remaining lineages are a random sample of the pre-loss community, so the expected number of species is calculated with the Ewens sampling formula.
 
**AI use**
 
The pseudocode was written with help from Claude, using the coalescence algorithm in the lecture slides as a reference. After I had made the design decisions, I wrote the tests and the figure styling with help from Claude.
 
---
### Development_diary_11 (2026-12-10 0:26)

**After the HPC runs**

The number of replicates per scenario was increased from 2 (local runs) to 50 (HPC).

The 95% confidence intervals are markedly narrower in all six panels, indicating more precise estimates. The curves in panels c, d and f are also smoother along the x-axis. Otherwise, the numerical results are essentially unchanged.

**Results versus predictions**

| Prediction (Diary 8) | Result | Evidence from HPC|
|:---|:---|:---|
| Communities with higher initial diversity lose species proportionally faster. | Supported | For a given J, species richness halves 1.8–2.0 times faster at θ₀ = 40 than at θ₀ = 10; the governing quantity is J/θ₀. |
| Species richness broadly matches the Ewens expectation. | Supported | In Experiment 1, all coalescent predictions fall within their confidence intervals (10/10); in Experiment 2, the discrepancy is within 0.8 generations. |
| A closed system may eventually be reduced to a single species. | Partially supported | Holds for a single remnant and for connected fragments; isolated fragments plateau at S(k). |

### Parameter concerns

*Does J₀ affect the results?*

- J = 500, 1000 and 2000 correspond to retaining 10%, 20% and 40% of the original habitat. Thompson et al. (2019) likewise used habitat cover h = 10%, 20% and 40%. Under this design, with J up to 2000, J₀ must exceed 2000 and be large enough for the reduction to be biologically interpretable as habitat loss.

- J₀ enters the model only through θ₀: ν_pre = θ₀/(J₀ − 1 + θ₀). Once θ₀ is fixed directly, J₀ drops out of all results.

*Why J = 500 in Experiments 2 and 3?*

- J = 500 is the median of the five J values.

*Choice of k*

- At k = 100, each fragment already contains only 5 individuals. 
- At k = 250, each fragment contains only 2 individuals and becomes fixed for a single species after the first death. 
- At k = 500, no other individual remains in a fragment to act as a parent, so the model is undefined; k must therefore not exceed J/2.

**Next step**

I submitted three PBS arrays of 50 tasks each, with a 30-minute walltime limit per task. Most tasks finished in 1–2 minutes, and the longest took about 13 minutes. After the runs had finished, I saw James’s Canvas announcement specifying a maximum of 100 jobs for Part 3. I had hoped to check this with James, but the deadline passed at 18:00 on 9 December. I will therefore rerun Part 3 with 33 jobs per experiment (99 in total) to keep the rerun within the 100-job limit.

**AI use**

I used Claude to learn how to submit PBS array jobs from the command line.

### Development_diary_12 (2026-12-10 19:52)

**Conceptual diagram workflow**

1. **Before loss.** Each run starts from a community at neutral equilibrium with J₀ = 5,000 individuals and θ₀ = 10 or 40; each colour represents one species.
2. **Habitat loss.** J individuals are retained at random. Three experiments follow:
   - Exp 1 varies the habitat retained (J = 100–2,000) as a single remnant, at θ₀ = 10 and 40.
   - Exp 2 fixes J = 500 and θ₀ = 10 and varies the number of isolated fragments (k = 1–100).
   - Exp 3 fixes J = 500 and θ₀ = 10 and, for k = 10 and 50, varies the dispersal probability between fragments (m = 0–1).
3. **Neutral step.** At each step, a random individual dies and is replaced by the offspring of a parent from the same fragment (probability 1 − m) or another fragment (probability m). No speciation occurs after loss, so species can only be lost.
4. **Responses.** Landscape richness (γ) and mean richness per fragment (α) are tracked over time. Exp 1 compares the richness half-life (t½, generations until richness halves from its post-loss value) across J and θ₀, and Exp 2 across k; Exp 3 compares γ and α at generation 100 across m. Results for m = 0 are compared with coalescent predictions.

**HPC rerun under the 100-job limit**

As planned in Diary 11, I reran Part 3 on CX3 on 10 December with 33 array tasks per experiment (PBS arrays 150130, 150133 and 150134; 99 jobs in total), within the 100-job limit announced on Canvas. Each task runs every scenario of its experiment four times, giving 132 replicates per scenario. Tasks took about 36-40 s (Exp 1), 20-22 s (Exp 2) and 85-109 s (Exp 3). I then regenerated `part3_summary.rda` and Figure 4 (`part3_results_figure.pdf`).

**Correction to Diary 11**

Diary 11 stated that replicates increased from 2 to 50; 50 was in fact the number of array tasks. At four replicates per task, that run had 200 replicates per scenario. The final results use 132. Point estimates and conclusions are unchanged, but the 95% CIs are wider.

**AI use**

I used Claude to check the HPC logs, re-run my summary and figure scripts.