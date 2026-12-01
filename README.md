# Craving in Daily Life: EMA Analysis Code

![tests](https://github.com/sergejgrunevski/EMA_Urge_Value_Daily_Life/actions/workflows/tests.yml/badge.svg?branch=main)

Analysis code for an ecological momentary assessment (EMA) study of drug and
food craving in people with opioid use disorder (OUD) and control
participants. The pipeline covers prompt compliance, urge and
willingness-to-pay (WTP) models, multilevel hidden Markov models (HMMs) of
craving states, medication (MOUD) adherence, and the manuscript's tables and
figures.

## Requirements

- R 4.4 (the analyses used 4.4.0, as recorded in `renv.lock`). Some of the
  pinned package versions may not build on later R releases.
- [renv](https://rstudio.github.io/renv/), to install the package versions the
  analyses were run with.
- A C++ toolchain: Rtools on Windows, or the Xcode command-line tools on
  macOS. Some packages build from source, and `src/hmm/hmm_code_resources.R`
  compiles a small C++ function with Rcpp when it is sourced.
- NLopt. The pinned nloptr (2.0.3, an lme4 dependency) cannot build its
  bundled copy of NLopt with CMake 4 or later, so install NLopt first
  (`brew install nlopt` on macOS, `sudo apt-get install libnlopt-dev` on
  Ubuntu) and nloptr will use it instead.
- On Linux, the system libraries some packages compile against (fonts, text
  shaping, graphics, networking). `.github/workflows/tests.yml` lists the set
  that suffices on Ubuntu 24.04.
- The simHMM package, used only by `scripts/diagnostics/hmm_check_simulation.R`.
  It is not on CRAN; `renv.lock` installs it from GitHub, together with its
  CRAN dependency multimode. If that fails, `renv::restore()` stops; install
  it with `renv::install("smildiner/simHMM")` and run `renv::restore()` again.
- Optional: a SLURM cluster for the Monte Carlo simulation (see below).

## Setup

1. Clone the repository and open it as an RStudio project, or start R with
   the repository root as the working directory. All paths are built with
   `here::here()`, which finds the root from the `.here` file (or, failing
   that, the `.Rproj` file or `.git` folder), so a downloaded ZIP works too.
2. Restore the package library:

   ```r
   install.packages("renv")
   renv::restore()
   ```

## Data

The three de-identified data files are in `data/public/`:

| File | Contents |
|---|---|
| `prompt_data.csv` | One row per morning, general, or night prompt. `promptType` gives the prompt type; columns belonging to another type are `NA`. |
| `wtp_data.csv` | One row per willingness-to-pay response (participant, day, good, quantity). |
| `demographics_clinical.csv` | One row per participant: demographics and clinical measures. |

Participants are identified by an anonymized `participant` ID and a `group`
(`OUD` or `CONTROL`). Calendar dates are not included; `emaDay` numbers the
study days within each participant. Participant-level exclusions are already
applied. Two analysis-specific exclusions are made in the code: the two OUD
participants who never used heroin (`NON_HEROIN_USER_IDS` in
`src/core/main_code_resources.R`) are dropped from every heroin-value
analysis, and participants on a monthly injectable medication are dropped
from the MOUD adherence models.

The scripts that build these files from the raw study data are not part of
this repository.

## Running the analyses

Run the scripts from the repository root in this order. Each one saves its
results to `results/`, creating folders as needed, and later scripts load
those results.

| Step | Script | Produces |
|---|---|---|
| 1 | `scripts/analysis/descriptives_correlations.R` | Compliance, urge mean/SD models, urge correlations (`results/models/first_results.RDATA`) |
| 2 | `scripts/analysis/value_models.R` | WTP value-model selection (`results/models/value_models.RDATA`) |
| 3 | `scripts/analysis/hmms_prior_determination.R` | Printed HMM prior tables (optional; nothing later depends on it) |
| 4 | `scripts/analysis/hmms_drug.R`, `hmms_sweet.R`, `hmms_savory.R` | HMM fits and state regressions (`results/models/*_hmm_results.RDATA`; chains in `results/monte_carlo/`) |
| 5 | `scripts/analysis/moud.R` | MOUD adherence models (`results/models/moud_results.RDATA`) |
| 6 | `scripts/diagnostics/hmm_posterior_predictive_check.R` | Posterior predictive check of the drug HMM (`results/ppc/`) |
| 7 | `scripts/diagnostics/hmm_monte_carlo_simulation.R`, then `hmm_check_simulation.R` | Monte Carlo parameter recovery (`results/simulation/`, `results/models/drug_hmm_validation.RDATA`) |
| 8 | `scripts/output/tables.R`, `scripts/output/figures.R` | Word tables in `results/tables/` and figures in `results/figures/` |

The HMM fits (step 4) and the simulation (step 7) are slow. Step 7 refits the
drug HMM on 500 simulated datasets and was run on a SLURM cluster; the job
scripts are not included. Inside a SLURM job the simulation uses the cores in
`SLURM_CPUS_PER_TASK`; elsewhere it uses every core on the machine, so it can
also be run locally, given time.

`tables.R` loads the results of every earlier step, including the
simulation, so no table (Table 1 included) can be built until step 7 has
run. `figures.R` needs steps 1, 2, 4, and 6.

On Windows, run steps 4, 6, and 7 on macOS or Linux, or interactively in
RStudio. They run HMM chains in forked processes, which Windows does not
support: started with `Rscript` they stop with an error, and in RStudio they
fall back to one chain at a time.

## Tests

Unit tests for the helper functions in `src/` are in `tests/testthat/` and
use the testthat package, which `renv::restore()` installs. They run on
generated data, so they need neither the data files nor any saved results,
and can be run before or after the analyses. GitHub Actions runs them on
every push (`.github/workflows/tests.yml`). To run them yourself, from the
repository root:

```r
testthat::set_max_fails(Inf)
testthat::test_dir(here::here("tests", "testthat"))
```

or from a terminal:

```sh
Rscript -e 'testthat::set_max_fails(Inf); testthat::test_dir(here::here("tests", "testthat"))'
```

`helper_project_sources.R` sources the `src/` files under test before the
tests run, so nothing needs to be loaded first. Sourcing
`src/hmm/hmm_code_resources.R` compiles its Rcpp function, which takes a few
seconds and needs the C++ toolchain listed under Requirements.

Most tests are property-based: each draws many random inputs from a fixed
seed and checks a property that must hold for all of them, reporting the trial
that failed. Every trial counts as a separate expectation, so one broken
property can produce dozens of failures; `set_max_fails(Inf)` stops testthat
from abandoning the run after the first ten. The coefficient-table tests fit
and profile mixed models and take the longest.

## Repository layout

```
.
├── .github/workflows/      CI: runs the tests on every push
├── .here                   marks the project root for here::here()
├── CITATION.cff            citation metadata (read by GitHub and Zenodo)
├── EMA_Urge_Value_Daily_Life.Rproj
├── LICENSE.md
├── README.md
├── THIRD_PARTY_LICENSES.md license notice for adapted MIT code
├── renv.lock               package versions used for the analyses
├── renv/                   renv project files (library is restored locally)
├── data/
│   └── public/             de-identified data files
├── results/                outputs written by the scripts
├── scripts/
│   ├── analysis/           analyses, in the order above
│   ├── diagnostics/        HMM posterior predictive check and simulation study
│   └── output/             manuscript tables and figures
├── src/
│   ├── core/               shared setup: packages, paths, constants, data readers
│   ├── analysis/           helpers for compliance, mixed models, correlations,
│   │                       value models, and drug-use summaries
│   ├── hmm/                HMM fitting, state identification, priors, simulation
│   ├── tables/             table formatting and coefficient-table specifications
│   └── figures/            figure helpers
└── tests/
    └── testthat/           unit tests for the src/ helpers
```

Scripts only call functions; every function is defined in `src/`. Every
script loads `src/core/main_code_resources.R` except
`hmm_monte_carlo_simulation.R`, which needs only the HMM helpers.

Several functions in `src/hmm/hmm_code_resources.R` are adapted from other
code and keep their original names and style. `obtain_gamma_custom`,
`vit_mHMM_custom`, their helpers, and the Rcpp forward pass are adapted from
[mHMMbayes](https://github.com/emmekeaarts/mHMMbayes) (GPL-3).
`burn_custom` is adapted from `burn()` in
[simHMM](https://github.com/smildiner/simHMM) (GPL-3).
`get_all_metrics_par` is adapted from `get_all_metrics()` in
[bipolar](https://github.com/smildiner/bipolar) (MIT); its copyright and
license notice are in `THIRD_PARTY_LICENSES.md`.

## License

Licensed under the GNU General Public License, version 3 only; see `LICENSE.md`.
