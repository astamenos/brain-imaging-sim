# Bayesian Spatial Modeling of Cortical Thickness: A Simulation Study

Can a hierarchical Bayesian model recover known age trajectories and regional variation in cortical thickness? This repository tests that question on fully synthetic data, where I set the truth and check whether the posterior finds it. No participant data are included.

## Design

- 500 simulated subjects, 4 timepoints each, ages 9 to 16
- 34 Desikan-Killiany regions (one hemisphere), grouped into 6 lobes
- One penalized spline age trajectory per lobe
- Region effects with a conditional autoregressive (CAR) prior, so neighboring regions borrow strength

## Model

### Indices

- Lobe $\ell = 1,\dots,6$
- Region $r = 1,\dots,34$, each in exactly one lobe $\ell(r)$
- Subject $i = 1,\dots,500$
- Visit $j = 1,\dots,4$

### Likelihood

Thickness is standardized across all observations to give $y_{rij}$.

```math
y_{rij} \mid \eta_{rij}, \sigma \overset{ind}{\sim} \mathcal{N}(\eta_{rij}, \sigma^2)
```

```math
\eta_{rij} = \boldsymbol{x}_{ij}^\top \boldsymbol{\alpha} + \boldsymbol{b}_{ij}^\top \boldsymbol{\beta}_{\ell(r)} + \theta_{ri}
```

- $\boldsymbol{x}_{ij}$: intercept and unpenalized age term, shared by all lobes
- $\boldsymbol{b}_{ij}$: two penalized spline basis functions of age
- $\boldsymbol{\beta}_{\ell}$: spline coefficients for lobe $\ell$
- $\theta_{ri}$: intercept for subject $i$ in region $r$

The basis comes from `mgcv` (`bs = "ps"`, `k = 4`, `m = c(1, 2)`): a quadratic P-spline with a second-order difference penalty $\boldsymbol{S}$.

### Priors

**Unpenalized coefficients** (independent)

```math
\alpha_p \sim \mathcal{N}(0, 10^2), \quad p = 1, 2
```

**Lobe trajectories** (independent given a shared $\tau$)

```math
\boldsymbol{\beta}_\ell \mid \tau \sim \mathcal{N}_2(\boldsymbol{0}, \tau^2 \boldsymbol{S}^{-1})
```

**Subject by region intercepts**

```math
\theta_{ri} \mid \phi_r, \sigma_{\theta_r} \sim \mathcal{N}(\phi_r, \sigma^2_{\theta_r})
```

**Region effects**: intrinsic CAR with a sum-to-zero constraint

```math
p(\boldsymbol{\phi} \mid \sigma_\phi) \propto \sigma_\phi^{-33} \exp\left(-\frac{1}{2\sigma_\phi^2} \sum_{r \sim r'} (\phi_r - \phi_{r'})^2\right), \quad \sum_r \phi_r = 0
```

Here $r \sim r'$ denotes neighboring regions (binary weights, hand-specified). Neighbors can sit in different lobes. Before the constraint, each full conditional centers on the neighbor average:

```math
\phi_r \mid \boldsymbol{\phi}_{-r} \sim \mathcal{N}\left(\frac{1}{n_r} \sum_{r' \sim r} \phi_{r'}, \frac{\sigma_\phi^2}{n_r}\right)
```

**Scale parameters** (log-normal)

```math
\log \sigma \sim \mathcal{N}(\log \hat\sigma, 1)
```

```math
\log \sigma_{\theta_r} \sim \mathcal{N}(\log \hat\sigma_\theta, 1)
```

```math
\log \sigma_\phi \sim \mathcal{N}(\log \hat\sigma_\phi, 1)
```

```math
\log \tau \sim \mathcal{N}(\log \hat\tau, 1)
```

The hats come from a preliminary `lme4` fit to the same data. These priors are therefore empirical Bayes.

```mermaid
flowchart TD
    tau["τ<br/>log τ ~ N(log τ̂, 1)"]
    sphi["σ_φ<br/>log σ_φ ~ N(log σ̂_φ, 1)"]
    sth["σ_θ,r<br/>log σ_θ,r ~ N(log σ̂_θ, 1)"]
    sig["σ<br/>log σ ~ N(log σ̂, 1)"]
    alpha["α<br/>α_p ~ N(0, 10²)"]
    beta["β_ℓ (lobe)<br/>β_ℓ ~ N₂(0, τ² S⁻¹)"]
    phi["φ (region)<br/>φ ~ CAR(W, σ_φ), Σφ_r = 0"]
    theta["θ_ri (subject × region)<br/>θ_ri ~ N(φ_r, σ²_θ,r)"]
    eta["η_rij = x_ijᵀα + b_ijᵀβ_ℓ(r) + θ_ri"]
    y(["y_rij ~ N(η_rij, σ²)"])

    tau --> beta
    sphi --> phi
    phi --> theta
    sth --> theta
    alpha --> eta
    beta --> eta
    theta --> eta
    eta --> y
    sig --> y
```

### What lobes do

A region's lobe decides which spline it follows. Lobe trajectories do not pool toward a global curve.

## Data generation

- Ages: 4 distinct values per subject from 9 to 16, in half-year steps
- $\boldsymbol{\alpha} = (3, -2)^\top$, $\sigma = 0.1$, $\sigma_\phi = 0.5$, $\tau = 0.5$
- $\sigma_{\theta_r}$: evenly spaced from 0.1 to 0.6 within each lobe (0.1 for the single insula region)
- $\boldsymbol{\beta}_\ell$ and $\theta_{ri}$: drawn from the distributions above
- $\boldsymbol{\phi}$: drawn from the CAR precision (ridge of $10^{-7}$), then centered

Truth is set on the original thickness scale. Posterior draws are back-transformed before comparison.

## Sampling

NIMBLE, 3 chains, 20,000 iterations each, first 20% discarded. Random walk block samplers update $\boldsymbol{\beta}$ and $\log \sigma_{\theta_r}$; a random walk sampler updates $\log \sigma_\phi$.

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
