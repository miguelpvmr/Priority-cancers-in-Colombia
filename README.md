# Spatio-Temporal Analysis of Stomach Cancer Mortality in Colombia (2010–2024): A Bayesian Hierarchical Perspective

**Undergraduate Thesis — B.Sc. in Data Science | Universidad del Norte, Colombia | 2026**

## Overview

This research investigates the geographical distribution and temporal evolution of stomach cancer mortality in Colombia between 2010 and 2024. It combines exploratory data analysis, spatial statistics, and hierarchical Bayesian disease mapping to characterize territorial inequalities, estimate departmental relative mortality risks, and examine their ecological associations with environmental, socioeconomic, and healthcare-access conditions.

The repository provides the computational foundation for a broader research initiative on priority cancers in Colombia. The current implementation focuses on stomach cancer.

## Study scope

| Dimension | Description |
|---|---|
| Study design | Ecological, retrospective analysis |
| Geographical coverage | 32 departments and Bogotá D.C. |
| Descriptive analysis | 2010–2024 |
| Bayesian spatial modeling | 2020–2024, aggregated |
| Outcome | Stomach cancer mortality (ICD-10 C16.0–C16.9) |
| Statistical framework | Poisson likelihood, ICAR and BYM2 models |
| Bayesian inference | Markov chain Monte Carlo (NUTS) |

The temporal analysis examines annual and five-year mortality patterns. Bayesian inference is spatial rather than a fully dynamic spatio-temporal model.

## Research objectives

- Characterize demographic, geographical, and temporal mortality patterns.
- Evaluate spatial autocorrelation and estimate smoothed departmental relative risks with posterior uncertainty.
- Investigate ecological associations between mortality and selected territorial covariates, comparing alternative Bayesian model specifications.

## Data sources

| Source | Information |
|---|---|
| DANE — National Administrative Department of Statistics | Mortality records, population denominators and socioeconomic indicators |
| DANE — National Geostatistical Framework (MGN) | Departmental geographical boundaries |
| CRA — Water and Basic Sanitation Regulatory Commission | Water Quality Risk Index (IRCA), as documented in the thesis |

The analysis integrates territorial indicators related to multidimensional poverty, healthcare access, water quality, water access and sanitation. Consult the thesis for indicator definitions and reference periods.

## Analytical pipeline

```mermaid
flowchart TD
    A[Mortality and population data] --> C[Data preparation and harmonization]
    B[Geographical boundaries] --> C
    C --> D[Exploratory mortality analysis]
    D --> E[Observed and expected mortality ratios]
    E --> F[Spatial autocorrelation and adjacency]
    F --> G[Baseline Bayesian BYM2 model]
    H[Territorial covariates] --> I[Covariate-adjusted BYM2 models]
    G --> I
    I --> J[Model diagnostics and DIC comparison]
    J --> K[Posterior risk summaries and disease maps]

### Statistical methodology

Expected deaths are calculated using annual national mortality rates and departmental population denominators. Observed-to-expected mortality ratios are then examined annually and across three consecutive five-year periods.

Spatial dependence is represented using Queen contiguity. The departmental graph contains 32 connected territorial units, 74 unique adjacency relationships and one geographically isolated territory: San Andrés, Providencia and Santa Catalina.

The Bayesian model assumes a Poisson likelihood:

$$Y_i \sim \operatorname{Poisson}(E_i\theta_i)$$

The covariate-adjusted BYM2 linear predictor combines fixed effects with spatially structured and unstructured random effects:

$$\log(\theta_i)=\alpha+\mathbf{x}_i^\top\boldsymbol{\beta}+\sigma\left(\sqrt{1-\rho}v_i+\sqrt{\rho/s}u_i\right).$$

Here, $E_i$ denotes expected deaths, $\theta_i$ the relative risk, $\sigma$ the overall residual heterogeneity, $\rho$ the mixing parameter, and $s$ the spatial scaling factor. The isolated territory receives an independent normal effect, with the connected-component scaling factor also applied in the implemented predictor.

Models were estimated using four chains, 1,000 warm-up iterations and 1,000 retained iterations per chain (4,000 posterior draws), with seed 1234. Model assessment includes convergence diagnostics and the Deviance Information Criterion (DIC).

## Key findings

-   **76,122** stomach cancer deaths were recorded between 2010 and 2024; 60.95% occurred among men.
-   The largest number of deaths was observed in the 75--79 age group.
-   Quindío, Risaralda, Huila, Nariño and Bogotá D.C. showed mortality ratios above the national reference in all three five-year periods.
-   Global Moran's I remained positive and statistically significant across the three periods (0.522, 0.483 and 0.445).

### Posterior relative risks (baseline BYM2, 2020--2024)

  Territory       Posterior relative risk
  ------------- -------------------------
  Risaralda                         1.895
  Quindío                           1.628
  Huila                             1.562
  Bogotá D.C.                       1.433
  Nariño                            1.407

### Territorial covariates

  Covariate                                      Relative risk per SD   95% credible interval
  -------------------------------------------- ---------------------- -----------------------
  IRCA                                                          0.886            0.711--1.082
  Barriers to healthcare access                                 1.193            1.022--1.386
  Lack of access to an improved water source                    0.481            0.375--0.602

These estimates are conditional ecological associations, not causal effects. The inverse water-access association may reflect residual confounding rather than a protective relationship.

The multivariable model achieved the lowest DIC (296.88), compared with 305.78 for the baseline model. A water-access-only model remained competitive (DIC 298.43), so the multivariable specification should not be interpreted as decisively superior.

## Technologies and reproducibility

-   **Python / JupyterLab:** computational notebooks and analytical workflow.
-   **pandas / NumPy:** data manipulation and numerical computation.
-   **GeoPandas:** geographical data processing.
-   **libpysal / esda:** spatial weights and autocorrelation.
-   **Stan / CmdStanPy:** Bayesian model implementation and posterior inference.

Clone the repository:

``` bash
git clone https://github.com/miguelpvmr/Priority-cancers-in-Colombia.git
cd Priority-cancers-in-Colombia
```

To reproduce the analysis, configure a Python environment with the required libraries and a working CmdStan installation, obtain the source datasets, configure local data paths, and execute the computational notebooks following the analytical pipeline above. Fixed random seeds facilitate reproducibility.

## Limitations

-   Expected mortality is based on a crude national reference rather than age- and sex-specific rates; departmental prioritization is preliminary.
-   Department-level associations cannot establish individual-level or causal relationships.
-   Territorial covariates have imperfect temporal correspondence with the mortality period; residual confounding may remain.
-   Potential underregistration, cause-of-death misclassification and COVID-19-related disruptions were not independently quantified.
-   The isolated territory shares the scaling factor derived from the connected graph, affecting the interpretation of its latent variance.

## Future research

The next stage will refine the analytical pipeline through demographic adjustment, component-specific spatial scaling, additional territorial covariates and finer geographical resolution. The framework is intended to support extensions to lung, colorectal, breast, prostate and cervical cancer, as well as fully Bayesian spatio-temporal and multidisease models.

## Author and academic supervision

**Miguel Ángel Pérez Vargas**\
B.Sc. in Data Science --- Universidad del Norte\
Department of Mathematics, Physics and Data Science\
Barranquilla, Colombia

**Thesis advisors:** Endy Paola Salom Acosta, M.Sc., and Keyla Vanessa Alba Molina, M.Sc.

## Citation

If you use this research or its computational methodology, please cite the undergraduate thesis:

``` bibtex
@mastersthesis{PerezVargas2026StomachCancer,
  author = {Pérez Vargas, Miguel Ángel},
  title = {Spatio-Temporal Analysis of Stomach Cancer Mortality in Colombia (2010--2024): A Bayesian Hierarchical Perspective},
  school = {Universidad del Norte},
  year = {2026},
  type = {Undergraduate thesis},
  address = {Barranquilla, Colombia},
  url = {https://github.com/miguelpvmr/Priority-cancers-in-Colombia}
}
```

## Research use

This project is intended for academic research and exploratory public health analysis. Its estimates should not be used as the sole basis for clinical decisions or definitive territorial resource allocation.

\`\`\`
