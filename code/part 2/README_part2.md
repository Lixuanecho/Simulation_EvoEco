## Part 2: Neutral model of an ecological community

### How to run
From the project root (the working directory must be the root):

```r
source("code/part 2/neutral_model.R")        # figure + results (~2 s)
source("code/part 2/test_neutral_model.R")   # 50 tests, ~30 s
```

or in a terminal, also from the project root:

```sh
Rscript "code/part 2/neutral_model.R"
Rscript "code/part 2/test_neutral_model.R"
```

Only base R is used (R >= 3.6), so there are no packages to install.

### Files
| File | Purpose |
|---|---|
| `code/part 2/neutral_model.R` | Model, analysis and figure. Parameters are at the top. |
| `code/part 2/test_neutral_model.R` | Unit, statistical and end-to-end tests. |
| `results/part 2 figures/neutral_model_part2.pdf` | The figure (regenerated on every run). |
| `results/part 2/neutral_model_part2.rda` | The numbers behind the figure (`part2_results`, regenerated on every run). |
| `results/part 2/test_neutral_model_log.txt` | PASS/FAIL report of the last test run. |

### Parameters (top of `code/part 2/neutral_model.R`)
| Name | Meaning | Default |
|---|---|---|
| `community_size` | J, number of individuals (whole number >= 2) | 100 |
| `duration` | T, generations shown in panel a (>= 1) | 200 |
| `speciation_rate` | nu, P(offspring is a new species), 0-1 | 0.1 |
| `seed` | random seed; the same seed gives the same figure | 2026 |

Invalid values stop the script with a clear message.

### How it works
- **Forward model.** A community is an integer vector of species labels. In each
  neutral step one individual dies and is replaced by the offspring of a different
  individual. With probability nu the offspring is a new species, which gets a label
  that has never been used. One generation is J/2 steps; for odd J this is rounded up
  or down at random. `neutral_generation()` draws all of a generation's random numbers
  at once, for speed. A test confirms it behaves exactly like repeated `neutral_step()`
  calls.
- **Panel a.** One run from each initial condition: every individual its own species
  (richness J), or all one species (richness 1). Richness is recorded every generation.
- **Burn-in (from coalescence theory).** Once the history of the present community
  merges back to a single lineage since time 0, its species structure no longer
  depends on how it started. The time this takes is a sum of independent geometric
  waiting times with a known mean and variance. The burn-in is mean + 5 SD, which is
  106 generations for the defaults. Tests show that the starting state still matters
  in fewer than 0.3% of cases.
- **Panel b.** After burn-in, each run carries on. Octaves are recorded every
  tau/4 generations, where tau is the mean coalescence time (every 11 generations for
  the defaults), up to 2000 snapshots per run, and then averaged.
- **Coalescence (stretch goal).** Lineages are traced backwards in time. Each event is a
  speciation with probability theta / (theta + n - 1), where theta = nu (J - 1) / (1 - nu),
  and otherwise a merger of two lineages. Two versions are used:
  (i) the full lineage-merging algorithm gives exact samples of the equilibrium
  community (circles in panel b);
  (ii) a time-limited version stops at time 0 and gives the expected richness through
  time from either starting state (dashed lines in panel a).
  Both are checked against forward simulation and against the exact Ewens sampling
  formula.
- **Staying under one minute.** Before running, the script estimates the work from
  the parameters alone, so the plan never depends on computer speed and the figure
  stays reproducible. Any panel whose forward simulation would exceed the budget is
  drawn from the coalescence instead, and the figure says so. Examples: J = 100 000
  takes about 5 s; J = 5000 with T = 500 takes about 5 s.

### Testing (`code/part 2/test_neutral_model.R`)
1. Known-answer unit tests for richness, abundances, octaves (including exact powers
   of two), `sum_vect` and initial conditions.
2. Properties that must hold in every random outcome. For example, with J = 2 and
   nu = 0 the two individuals always end up the same species. Also: the number of steps
   per generation, the random rounding for odd J, and new species labels.
3. Statistical tests with fixed seeds, passing within 4 standard errors: generation
   vs. repeated single steps; coalescence vs. the exact expected richness and Ewens
   octaves; time-limited coalescence vs. 3000 independent forward runs; and how
   often the burn-in is too short.
4. End-to-end tests: the same seed gives identical results; invalid inputs are
   rejected; and 8 very different parameter sets (J from 2 to 100 000, T from 1 to
   3000, nu from 0 to 1) all run without error in under 6 s each.
