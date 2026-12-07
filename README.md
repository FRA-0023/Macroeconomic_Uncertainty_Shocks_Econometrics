# Macroeconomic Uncertainty Shocks: Time Series Econometrics (1960–2025)

[![Language](https://img.shields.io/badge/Language-R-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![Methodology](https://img.shields.io/badge/Econometrics-ARMA%20%7C%20ADL%20%7C%20SVAR--IV%20%7C%20LP-1f4e79)](reports/part3_svar_local_projections.pdf)
[![Sample](https://img.shields.io/badge/Sample-1960%3A07%20to%202025%3A12%20(T%3D786)-16a085)](Data.csv)
[![Deliverables](https://img.shields.io/badge/Deliverables-3%20Vector%20PDFs-c0392b)](reports/part1_arma_unit_roots.pdf)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## Executive Summary

Measuring how macroeconomic uncertainty transmits to real activity requires separating endogenous business-cycle co-movement from exogenous uncertainty shocks while respecting the integration properties of each series. Naive single-equation regressions or unverified lag specifications conflate persistent secular slowdowns, pandemic outliers, and reverse causality from output contractions back into uncertainty.

This repository delivers an end-to-end empirical pipeline in R across 786 monthly U.S. observations (`1960:07–2025:12`), progressing from univariate ARMA identification and sequential unit-root testing (Part 1), through dynamic ADL modeling, Engle–Granger cointegration, and Pesaran–Shin–Smith bounds testing (Part 2), to structural VARs identified via Cholesky ordering, external financial-uncertainty instruments (SVAR-IV), and Newey–West Local Projections (Part 3).

---

## Repository Structure

```text
Macroeconomic_Uncertainty_Shocks_Econometrics/
├── Data.csv                           # Monthly U.S. macro dataset (1960:07–2025:12, T = 786)
├── TimeSeriesFunctions.R              # Shared econometric utilities (ADL, LR multipliers, bootstrap IRFs)
├── part1_arma_unit_roots.Rmd          # Part 1: ARMA identification, OOS forecasting, ADF unit-root testing
├── part2_adl_cointegration.Rmd        # Part 2: Stationary ADL, COVID outliers, Engle–Granger & PSS bounds
├── part3_svar_local_projections.Rmd   # Part 3: VAR, Cholesky SVAR, SVAR-IV, LP, LP-IV & first differences
├── reports/
│   ├── part1_arma_unit_roots.pdf      # Compiled vector PDF report for Part 1
│   ├── part2_adl_cointegration.pdf    # Compiled vector PDF report for Part 2
│   └── part3_svar_local_projections.pdf # Compiled vector PDF report for Part 3
├── .gitignore
├── LICENSE
└── README.md
```

---

## Methodology & Key Empirical Findings

### Part 1: Univariate ARMA Modeling & Unit Root Testing
- **Source & Report:** [part1_arma_unit_roots.Rmd](part1_arma_unit_roots.Rmd) | [PDF Report](reports/part1_arma_unit_roots.pdf)
- **Model Selection & Overfitting (`1985:01–2015:12`, $T = 372$):** An interior $6 \times 6$ information-criterion search identifies $\text{ARMA}(1, 2)$ by BIC (`2501.77`) and $\text{ARMA}(3, 3)$ by AIC (`2478.92`). Component-wise likelihood-ratio overfitting selects $\text{ARMA}(1, 3)$ ($\text{LR} = 4.7387$, $p = 0.0295$ over $\text{ARMA}(1, 2)$, while extra AR terms in $\text{ARMA}(3, 3)$ are jointly insignificant with $p = 0.1047$).
- **Diagnostics & Structural Break:** $\text{ARMA}(1, 3)$ removes residual autocorrelation at short ($m = 6$, $p = 0.4450$) and long ($m = 12$, $p = 0.3227$) horizons. Recursive CUSUM exhibits a hump peaking in `1999:12` (`+0.96`), reflecting a mean annualized industrial production growth drop from `3.42` pp (`1985:01–2000:06`) to `0.20` pp (`2000:07–2015:12`).
- **Out-of-Sample Forecasting (`H = 36`):** Over `2016:01–2018:12`, $\text{ARMA}(1, 3)$ achieves the lowest RMSE (`5.6917`) across all four candidate specifications.
- **Unit Root Procedure (`1960:07–2025:12`):** Industrial production growth $g_t = \Delta IP_t$ is stationary $I(0)$ ($\tau_\mu = -6.905$, $k_g = 10$, Breusch–Godfrey $p = 0.9597$ at lag 12). Following the Enders sequential procedure on $IP_t$ ($k_{IP} = 11$), $\phi_3 = 4.5472$ drops the deterministic trend and $\phi_1 = 7.6652$ imposes $\gamma = 0$ with positive drift ($\hat{\alpha}_0 = 1.2426$, $p = 0.0041$), confirming $IP_t \sim I(1)$ with drift once the post-2000 broken drift is accounted for.

### Part 2: ADL Modeling, Outlier Control & Cointegration
- **Source & Report:** [part2_adl_cointegration.Rmd](part2_adl_cointegration.Rmd) | [PDF Report](reports/part2_adl_cointegration.pdf)
- **Integration Orders (`1960:07–2025:12`):** Macro uncertainty (`unc`, $\tau_2 = -3.611$) and unemployment (`unrate`, $\tau_2 = -3.378$) are $I(0)$, whereas the federal funds rate (`fedfunds`, $\tau_1 = -1.250$, KPSS $\mu = 4.194$) is $I(1)$.
- **Stationary ADL & Pandemic Outliers (`1961:06–2025:12`, $N = 775$):** Extreme Cook's $D$ observations cluster in `2020:04–2020:07` (peaking at `2.199` in `2020:05`). Including `2020:03–2020:06` impulse dummies in `ADL(4,2,10,2)+COVID` restores clean residual autocorrelation (`BG(4) p = 0.286`, `BG(12) p = 0.312`) alongside HC1 inference (`Breusch–Pagan p = 1.62e-10`).
- **Long-Run Multipliers & IRFs:** A `+1 SD` uncertainty shock (`0.07015`) implies a long-run annualized growth contraction of `-2.4237` pp (`long-run multiplier = -34.5515`, `SE = 5.5238`, $z = -6.255$) and an immediate impact contraction of `-1.625%` on the industrial production level at $h = 0$.
- **Cointegration Tests:** Engle–Granger static regressions (`IP ~ fedfunds` ADF `-2.651` vs 5% CV `-3.344`; `IP ~ fedfunds + unrate` ADF `-2.688` vs 5% CV `-3.752`) fail to reject no cointegration. In the Pesaran–Shin–Smith UECM (`Case III, k = 3`), Step 1 $F = 13.194$ exceeds the 1% $I(1)$ bound (`5.61`), while Step 2 $t_{L(IP,1)} = -2.925$ remains inside the 5% inconclusive region (`[-2.86, -3.78]`) with `L(fedfunds, 1)` insignificant ($p = 0.320$).

### Part 3: Structural VARs, External Instruments & Local Projections
- **Source & Report:** [part3_svar_local_projections.Rmd](part3_svar_local_projections.Rmd) | [PDF Report](reports/part3_svar_local_projections.pdf)
- **Reduced-Form VAR & Identification:** Jointly models $(IP_t, \text{UNC}_t, \text{UNRATE}_t, \text{FEDFUNDS}_t)$ in natural logs for industrial production (`1960:07–2025:12`, $T = 786$), evaluating lag selection, stability, Granger causality, Cholesky ordering sensitivity, and forecast error variance decompositions.
- **External Instrument SVAR (SVAR-IV):** Replaces recursive timing assumptions with financial uncertainty (`FU` and `FU` innovations) as an external proxy, reporting Montiel Olea, Stock, and Watson (2021) weak-instrument-robust confidence bands.
- **Local Projections & First-Difference Robustness:** Cross-validates VAR dynamics against horizon-by-horizon Newey–West Local Projections (`LP-Cholesky`, `LP-IV`), cumulated first-difference VAR/LP specifications, and direct cumulative-difference LPs ($IP_{t+h} - IP_{t-1}$).

---

## Tech Stack & Quickstart

### Prerequisites
- **R** (>= 4.2) and **Pandoc / LaTeX** (e.g., TinyTeX) for PDF compilation.
- Required CRAN packages:
  ```r
  install.packages(c(
    "stargazer", "forecast", "urca", "lmtest", "dynlm", "sandwich",
    "strucchange", "vars", "VAR.etp", "lpirfs", "varexternal", "car", "knitr", "rmarkdown"
  ))
  ```

### Clone & Reproduce
```bash
git clone https://github.com/FRA-0023/Macroeconomic_Uncertainty_Shocks_Econometrics.git
cd Macroeconomic_Uncertainty_Shocks_Econometrics
```

Render any part directly from R (each `.Rmd` reads `Data.csv` and `TimeSeriesFunctions.R` from the repository root):
```r
rmarkdown::render("part1_arma_unit_roots.Rmd")
rmarkdown::render("part2_adl_cointegration.Rmd")
rmarkdown::render("part3_svar_local_projections.Rmd")
```

Set `show_interpretation <- FALSE` in the setup chunk of any `.Rmd` file to output the compact code-and-tables version without narrative interpretation blocks.

---

## License

This project is released under the [MIT License](LICENSE).

---

## Author

**Francesco Colombini**
- GitHub: [@FRA-0023](https://github.com/FRA-0023)
- LinkedIn: [Francesco Colombini](https://www.linkedin.com/in/francescocolombini/)
