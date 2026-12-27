# Bayesian Spatial Modeling of Cortical Thickness: A Simulation Study

Can a hierarchical Bayesian model recover known age trajectories and regional variation in cortical thickness? This repository tests that question on fully synthetic data, where I set the truth and check whether the posterior finds it. No participant data are included.

## Design

- 500 simulated subjects, 4 timepoints each, ages 9 to 16
- 34 Desikan-Killiany regions (one hemisphere), grouped into 6 lobes
- One penalized spline age trajectory per lobe
- Region effects with a conditional autoregressive (CAR) prior, so neighboring regions borrow strength

## Model

For region $r$, subject $i$, and visit $j$, with standardized thickness $y_{rij}$:

$$y_{rij} = \boldsymbol{x}_{rij}^\top \boldsymbol{\alpha} + \boldsymbol{b}_{rij}^\top \boldsymbol{\beta} + \theta_{ri} + \varepsilon_{rij}, \quad \varepsilon_{rij} \sim \mathcal{N}(0, \sigma^2)$$

$$\theta_{ri} \sim \mathcal{N}(\phi_r, \sigma^2_{\theta_r}), \quad \boldsymbol{\phi} \sim \text{CAR}(\boldsymbol{W}, \sigma^2_\phi)$$

$\boldsymbol{W}$ encodes which regions are neighbors (hand-specified). I fit the model in NIMBLE with three parallel MCMC chains.

## Repository

| File | Contents |
|---|---|
| `Simulation_Study.qmd` | Settings, narrative, and pipeline |
| `R/rois.R` | Regions, lobes, and Desikan-Killiany names |
| `R/regions.R` | Adjacency structure and plots |
| `R/simulate.R` | Data generation |
| `R/fit.R` | Initial values, model, and samplers |
| `R/diagnose.R` | Convergence checks and posterior plots |

## Run it

Requires R, Quarto, a LaTeX installation, and a C++ toolchain for NIMBLE.

```r
install.packages(c(
  "coda", "data.table", "ggforce", "ggraph", "igraph", "lme4", "mgcv", "mvtnorm",
  "nimble", "patchwork", "pbapply", "pracma", "reshape2", "spdep",
  "tidygraph", "tidyverse", "viridis"
))
```

```bash
quarto render Simulation_Study.qmd
```

## Results

_Pending the 34-region run._

## Limitations

- Results come from a single simulated dataset (replication is planned).
- The adjacency list still needs anatomical verification.

## Author

Apostolos Stamenos
