# Climate-conditioned amplification of chikungunya in mainland France, 2010–2025

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE.md)
[![R ≥ 4.3](https://img.shields.io/badge/R-%E2%89%A5%204.3-276DC3.svg)](https://www.r-project.org/)
[![Status: under review](https://img.shields.io/badge/article-under%20review-orange.svg)](#citation)
<!-- TODO: Zenodo DOI badge, e.g. [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.TODO.svg)](https://doi.org/10.5281/zenodo.TODO) -->

Analysis code for the article

> **Same imports, more transmission: increasing climatic amplification of chikungunya virus, mainland France, 2010–2025 – a modelling study**\
> Szabolcs Balint Suveges, Fabiola Waindja Fotso, Raluca Eftimie\
> *Manuscript under review.* The full reference and DOI will be added on publication.

This repository contains the complete analysis behind the article as one reproducible pipeline. It runs from the public input data to every number, table and figure in the manuscript. A single command reruns the whole analysis:

```sh
Rscript run_pipeline.R
```

<p align="center">
  <img src="docs/pipeline.svg" alt="Analysis pipeline: input data, transmission model, calibration, analyses and outputs" width="100%">
</p>

## Overview

Mainland France had 809 locally acquired chikungunya cases in 2025, after a few sporadic clusters in earlier years. This analysis asks how much of the change in local amplification of imported cases can be attributed to the climate. It is a **retrospective, mechanistic** analysis, not a forecast.

* **Model.** A non-autonomous SEIR (humans) – SEI (*Aedes albopictus*) system of ODEs, driven by daily national temperature, relative humidity and photoperiod (ERA5, 2009–2026). Vector traits follow Brière thermal-performance curves, with photoperiod-driven diapause and humidity-dependent breeding-habitat capacity. Imported viraemic travellers enter as an observed, data-driven forcing.
* **Amplification.** For each year *y*, the model gives *G<sub>y</sub>(κ)*, the expected number of local cases generated per imported case under that year's climate and introduction timing.
* **Calibration.** One parameter, the habitat scale κ, is estimated by maximum likelihood from the 16 annual counts of locally acquired cases (2010–2025). The expected count is *μ<sub>y</sub> = I<sub>y</sub> G<sub>y</sub>(κ)*.
  * **Observation models.** Negative binomial (NB2, dispersion θ profiled) is the primary model and Poisson the comparison.
  * **Search.** A global search over log κ, followed by noise-robust refinement.
  * **Interval and validation.** A profile-likelihood interval for κ, and re-validation of every optimum at a 100× tighter ODE tolerance.
* **Analyses.** The fitted κ is held fixed within every comparison.
  * Conditional climate counterfactuals (temperature and/or humidity trends removed; the 2010 climate repeated).
  * Common introduction schedules, which separate weather from import timing.
  * Factorial allocation into climate and introduction effects.
  * Leave-one-year-out calibration influence.
  * Sensitivity across the κ profile-likelihood interval.
  * Seven structural model variants and a calibration without 2025, each recalibrated.
  * A temperature × humidity response surface.
  * A 150-draw Latin-hypercube parameter ensemble with partial rank correlations (PRCC).

The methods and their justification are described in the article and its supplement.

## Quick start

**Requirements.**
* R ≥ 4.3.
* The CRAN packages listed in [`DESCRIPTION`](DESCRIPTION): deSolve, dplyr, tidyr, readr, lubridate, tibble, purrr, ggplot2, patchwork and jsonlite.
* Optional: `pdftoppm` (poppler, or MiKTeX on Windows). When present, the PNG figures are rasterised from the vector PDFs. Otherwise they are drawn directly.

```sh
git clone https://github.com/unky4/chikv-climate-france.git
cd chikv-climate-france

# install the exact package versions used for the article (recommended) ...
Rscript -e 'install.packages("renv"); renv::restore()'
# ... or the current CRAN versions
Rscript -e 'install.packages(c("deSolve","dplyr","tidyr","readr","lubridate","tibble","purrr","ggplot2","patchwork","jsonlite"))'

Rscript tests/run_tests.R                 # fast unit tests (< 1 min)
Rscript run_pipeline.R --no-ensemble      # everything except the parameter ensemble
Rscript run_pipeline.R                    # complete analysis
```

The number of parallel workers is `CHIKV_CORES` (default: cores − 1, at most 7). More workers run faster but use more memory, and the number of workers does not change the results.

**Expect the complete analysis to take many hours.** Most of the time goes to the parameter ensemble, in which each of the 150 draws is recalibrated. As an example, on a desktop PC with a single worker the ensemble alone took about 9 hours. `--no-ensemble` skips it and runs much faster.

All expensive stages are **cached**, so an interrupted run resumes where it stopped. A run started with `--no-ensemble` and later rerun without the flag computes only the ensemble.

## Pipeline

`run_pipeline.R` executes 13 stages in order. Before the first stage, any input file missing from `data/` is downloaded and rebuilt (see [Data](#data)).

| # | Stage | What it does | Code |
|---|---|---|---|
| 1 | Data | Load and validate climate, case and importation tables | `R/01_data.R` |
| 2 | Calibration | NB2 and Poisson fits of κ, profile-likelihood intervals, tight-tolerance validation | `R/04_calibration.R` |
| 3 | Scenario evaluation | Counterfactual climates × introduction schedules at the fitted κ; burdens, period ratios, factorial allocation | `R/05_scenarios.R`, `R/09_summaries.R` |
| 4 | Unit-import scaling | I<sub>y</sub> G<sub>y</sub> compared with full ODE runs using the actual imports | `R/04_calibration.R` |
| 5 | Leave-one-year-out | Each season withheld in turn; refit under both models | `R/06_loo.R` |
| 6 | Per-year κ | Descriptive Poisson inversion κ<sub>y</sub> for every outbreak year | `R/04_calibration.R` |
| 7 | κ-interval sensitivity | Headline contrasts across the NB profile interval; re-solved at rtol 10⁻⁸ and 10⁻¹⁰ | `R/08_kappa_sensitivity.R` |
| 8 | Structural variants | Base case, 7 alternative model structures and a calibration without 2025, each recalibrated under both models | `R/07_sensitivity.R` |
| 9 | Response surface | Mean amplification over temperature × humidity shifts | `R/07_sensitivity.R` |
| 10 | Parameter ensemble | 150 Latin-hypercube draws, each recalibrated; PRCC | `R/07_sensitivity.R` |
| 11 | Checks | Numerical and integrity checks with PASS / WARN / FAIL status | `R/10_checks.R` |
| 12 | Tables | Tidy CSV tables | `R/11_outputs.R` |
| 13 | Manuscript displays | Figures and tables of the article, and the values quoted in its text | `R/12_manuscript_displays.R` |

The model itself is defined in `R/02_biology.R` (parameters and climate-dependent traits) and `R/03_model.R` (ODE system, forcing, importation, amplification). `R/00_config.R` holds the study constants, paths, caching and parallel helpers.

## Repository layout

```
├── run_pipeline.R              # runs the complete analysis
├── R/                          # all analysis code (sourced in order by R/_source_all.R)
├── data/                       # the four input tables + README (sources, licences)
├── data-raw/
│   ├── download_data.R         # rebuilds data/ from the public sources
│   └── ecdc_clusters_france_2025_2026.csv   # archived ECDC cluster table (France)
├── tests/run_tests.R           # unit tests (base R, no long ODE runs)
├── docs/pipeline.svg           # the figure above
├── outputs/                    # created by the pipeline (git-ignored)
│   ├── Figure_*.pdf/.png, Table_*.csv, values_for_text.csv   # the article's displays
│   ├── raw/                    # every result as tidy CSV (the displays are drawn from these)
│   ├── cache/                  # cached stage results
│   └── session_info.txt        # R and package versions of the run
├── DESCRIPTION                 # dependencies
├── renv.lock                   # exact package versions used for the article
├── config_local_example.R      # optional machine-specific settings
└── CITATION.cff
```

## Data

All input data are public and included in [`data/`](data/):

* daily ERA5 climate from the Open-Meteo API;
* reported cases from the ECDC Surveillance Atlas and ECDC seasonal surveillance;
* 2025 figures from the Santé publique France bulletin and the Odissé open-data portal.

[`data/README.md`](data/README.md) describes every file and gives its source, licence and required attribution.

[`data-raw/download_data.R`](data-raw/download_data.R) rebuilds the input tables from the original sources (base R + jsonlite):

```sh
Rscript data-raw/download_data.R            # only files missing from data/
Rscript data-raw/download_data.R --force    # all four
```

With the same source data, the builders reproduce the committed files byte for byte. A later download can differ slightly where a source has been revised since. The MD5 hashes of the input files are part of the cache signature, so changed data always trigger a fresh computation.

## Outputs and the article

| Article display | File in `outputs/` |
|---|---|
| Figure 1: importations and temperature record | `Figure_1.pdf` / `.png` |
| Figure 2: annual amplification, period ratios, peak R<sub>t</sub> | `Figure_2` |
| Figure 3: counterfactual climates | `Figure_3` |
| Figure 4: robustness (structural variants, PRCC) | `Figure_4` |
| Figures S1–S4 (humidity record; calibration; model agreement; PRCC and response surface) | `Figure_S1` … `Figure_S4` |
| Table 1 and Tables S1–S7 (same rows, columns and rounding as printed; S5 and S7 hold their parts A and B one below the other) | `Table_1.csv`, `Table_S1.csv` … `Table_S7.csv` |
| Every number quoted in the article or supplement that is not in a table, in titled sub-tables in text order | `values_for_text.csv` |

Every number in these files is read from the tables in `outputs/raw/`. [`docs/OUTPUTS.md`](docs/OUTPUTS.md) lists every output table.

## Reproducibility

* **Deterministic.** Every number is reproduced exactly when the pipeline is rerun with the same R and package versions. The ODEs are solved with deSolve's `lsoda` at fixed tolerances, and the optimisers start from fixed grids. The only random step is the Latin-hypercube design of the parameter ensemble, which uses a fixed seed (`SEED` in `R/00_config.R`).
* **Cached and resumable.** Each expensive stage is stored under `outputs/cache/v1.0.0_<signature>/`. The signature hashes the computation code, the input data and the study configuration, and each file name also carries a hash of the stage's own settings. Changing any of these triggers recomputation; nothing stale is reused. The leave-one-out refits are cached per year and the ensemble per chunk of draws.
* **Verified.** Stage 11 runs a suite of numerical checks and writes them to `outputs/raw/checks.csv`. Examples:
  * likelihood implementations against closed forms;
  * profile bounds at the χ² quantile;
  * unit-import scaling against full ODE runs;
  * re-solves at tighter tolerances;
  * convergence of every refit and ensemble draw.
* **Recorded.** `outputs/session_info.txt` and `outputs/raw/run_info.csv` record the R and package versions, the code and data hashes, and when the run was made. The article's results were produced with R 4.6.2 and the package versions in `renv.lock`.
* **Tested.** `Rscript tests/run_tests.R` runs the unit tests of the statistical machinery in under a minute.

## Configuration

Paths and the number of workers can be changed with environment variables or with an untracked `config_local.R` (copy [`config_local_example.R`](config_local_example.R)):

| Variable | Default | Meaning |
|---|---|---|
| `CHIKV_CORES` | cores − 1 (≤ 7) | parallel worker processes |
| `CHIKV_DATA_DIR` | `data/` | input data folder |
| `CHIKV_OUTPUT_DIR` | `outputs/` | output folder |

## Citation

If you use this code, please cite the article and the archived software release:

```
Suveges SB, Fotso FW, Eftimie R. Same imports, more transmission: increasing climatic amplification
of chikungunya virus, mainland France, 2010–2025 – a modelling study. Manuscript under review.

Suveges SB (2026). chikvfrance: analysis code, version 1.0.0. Zenodo.
https://doi.org/10.5281/zenodo.TODO
```

Citation metadata are in [`CITATION.cff`](CITATION.cff).

## Licence

The code is released under the [MIT licence](LICENSE.md). The input data come from third-party sources and keep their own licences; see [`data/README.md`](data/README.md).

## Acknowledgements

Fabiola Waindja Fotso wrote the initial prototype implementation of the model, on which this code was built.

## Funding

This research was funded by the Agence Nationale de la Recherche (ANR), France, grant ANR-25-CE23-0563-01.

## Contact

Dr Szabolcs B. Suveges, Laboratoire de Mathématiques de Besançon (LmB), University Marie & Louis Pasteur, Besançon, France (szabolcs.suveges@univ-fcomte.fr). Questions and bug reports: please open a [GitHub issue](https://github.com/unky4/chikv-climate-france/issues).
