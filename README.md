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