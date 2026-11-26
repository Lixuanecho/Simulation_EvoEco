# Simulations_EcoEvo

## Development Diary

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
 