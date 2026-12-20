# STS3409: Interactive Maximum Likelihood Estimation for Vietnam Climate Indicators

**Course:** STS3409 – Computational Statistics (Group Assignment 1)  
**Instructor:** Dr. Ahmad Hakiim Jamaluddin  
**Study Region:** Vietnam (ASEAN)  
**Live ShinyR App:** [https://farhatinfathillah.shinyapps.io/myshinyapp/](https://farhatinfathillah.shinyapps.io/myshinyapp/)  
**GitHub Repository:** [https://github.com/Chang33456/STS3409_Group_H](https://github.com/Chang33456/STS3409_Group_H)

---

## 1. Project Overview & Data Specifications

This repository delivers an end-to-end, reproducible **Maximum Likelihood Estimation (MLE)** workflow on 65 calendar years of daily climate data for Vietnam, sourced from **NASA Earthdata (Giovanni / GLDAS CLSM025 Daily v2.0)** and stored in `Rcoding and csv/`:

| Raw File | Climate Variable | Raw Unit | Clean Column | Converted Unit |
| :--- | :--- | :--- | :--- | :--- |
| `Rcoding and csv/Air_Temp.csv` | Near-surface air temperature | K | `Tair_K`, `Tair_C` | °C (`Tair_K - 273.15`) |
| `Rcoding and csv/Wind_speed.csv` | Near-surface wind speed | m/s | `Wind_ms` | m/s |
| `Rcoding and csv/Air_Pres.csv` | Surface air pressure | Pa | `Psurf_Pa`, `Psurf_hPa` | hPa (`Psurf_Pa / 100`) |

- **Actual Observation Period:** `1950-01-01` to `2014-12-30` (**23,740** daily records per variable; exceeds the GA1 minimum of 50 years / 18,250 observations).
- **Data Quality:** Zero missing dates, zero duplicate dates, and zero `-9999` fill values after skipping the 8-line Giovanni header. *(Note: the raw CSV header lists `2023-01-31` as the requested end date, while actual rows end on `2014-12-30`, giving 64 full calendar years plus 364/365 days in 2014.)*
- **Monsoon Regimes:** Northeast Monsoon (Nov–Mar: `9,830` days), Southwest Monsoon (May–Sep: `9,945` days), Inter-Monsoon (Apr & Oct: `3,965` days).

---

## 2. Repository Structure

```text
STS3409_Group_H/
├── Rcoding and csv/
│   ├── Air_Pres.csv                         # Raw surface air pressure (Pa)
│   ├── Air_Temp.csv                         # Raw near-surface air temperature (K)
│   ├── Wind_speed.csv                       # Raw near-surface wind speed (m/s)
│   └── Rcoding.R                            # Offline data cleaning, audit, ACF & dictionary script
├── ShinyR/
│   └── ShinyR.R                             # Interactive ShinyR dashboard (core deliverable)
├── Vietnam_Climate_Outputs/                 # Pre-generated outputs exported from Rcoding.R
│   ├── acf_temporal_diagnostics.csv         # ACF & Ljung-Box tests (Daily / 10-day Thinned / Annual Maxima)
│   ├── data_dictionary.csv                  # Variable metadata, units, formulas & summary stats
│   ├── distribution_justification.csv       # Skewness & literature justification for MLE candidates
│   ├── raw_ingestion_audit.csv              # Raw vs. clean row counts & missing/sentinel audit
│   ├── seasonal_summary.csv                 # Summary statistics by monsoon regime
│   ├── vietnam_climate_annual_extremes.csv  # Annual maxima & minima (CSV)
│   ├── vietnam_climate_annual_extremes.rds  # Annual maxima & minima (RDS)
│   ├── vietnam_climate_annual_maxima.csv    # Annual block maxima with peak dates (CSV)
│   ├── vietnam_climate_annual_maxima.rds    # Annual block maxima with peak dates (RDS)
│   ├── vietnam_climate_daily_clean.csv      # Cleaned merged daily dataset, n = 23,740 (CSV)
│   ├── vietnam_climate_daily_clean.rds      # Cleaned merged daily dataset, n = 23,740 (RDS)
│   ├── vietnam_climate_thinned_10d.csv      # 10-day thinned subset (CSV)
│   └── vietnam_climate_thinned_10d.rds      # 10-day thinned subset (RDS)
├── DESCRIPTION                              # R package dependencies (standard name: DESCRIPTION)
└── README.md                                # Project documentation & reproduction guide
```

### How `Rcoding.R` and `ShinyR.R` Relate

Both scripts apply the **exact same cleaning, unit-conversion, and 3-season stratification rules** (`skip = 8`, filter invalid dates / `NA` / `-9999`, inner join on `time`, `K → °C`, `Pa → hPa`), producing identical sample sizes (`n = 23,740`) and estimates:

- **`Rcoding and csv/Rcoding.R`** runs **offline** (reads local CSVs first, with GitHub fallback) to perform quality audits, leap-year checks, and ACF/Ljung-Box diagnostics. All 13 generated CSV/RDS files have been collected in `Vietnam_Climate_Outputs/` for direct inspection.
- **`ShinyR/ShinyR.R`** is **self-contained for shinyapps.io deployment**: it fetches the 3 raw CSVs directly from GitHub (`Rcoding and csv/`, with local fallback) and cleans them in memory via `clean_gldas_df()`, avoiding broken paths from missing intermediate files.
- **Input:** 3 raw NASA GLDAS CSV files in `Rcoding and csv/` (`Air_Temp.csv`, `Wind_speed.csv`, `Air_Pres.csv`).
- **Purpose:** Remove header noise and invalid/`-9999` values, align daily dates, convert units (`K → °C`, `Pa → hPa`), stratify monsoon seasons, and check temporal dependence (ACF/Ljung-Box).
- **Output:** 13 cleaned datasets, audit logs, and summary tables stored in `Vietnam_Climate_Outputs/` (also bundled as `Member1_Vietnam_Climate_Outputs.zip` when run locally).

---

## 3. ShinyR Dashboard Features (`ShinyR/ShinyR.R`)

1. **Data Explorer:** Time series with LOWESS trend, empirical histogram, summary cards (`n`, mean, SD, skewness), and seasonal monsoon boxplots.
2. **MLE Engine:** **Weibull**, **Gamma**, and **Normal** fits across All Daily, 3 monsoon regimes, and Annual Maxima — reporting log-likelihood $\ell(\hat{\theta})$, AIC/BIC, convergence status, analytical formulas, and score root checks ($\partial \ell / \partial \theta = 0$).
3. **Likelihood Surfaces:** Interactive Plotly 2D contour plot with $(1-\alpha)$ Wilks joint confidence region and 3D log-likelihood surface.
4. **Inference & Diagnostics:** Observed Fisher Information $I(\hat{\theta})$, covariance matrix $I(\hat{\theta})^{-1}$, Wald vs. Profile Likelihood CIs (with asymmetry ratios), PDF overlay, ECDF vs. theoretical CDF, Q-Q plot, and quantile residuals.

---

## 4. How to Run Locally

### Prerequisites

```r
install.packages(c(
  "shiny", "bslib", "dplyr", "ggplot2", "plotly",   # Required for ShinyR/ShinyR.R
  "readr", "tibble"                                  # Additional for Rcoding and csv/Rcoding.R
))
```

*(Optional for `Rcoding.R`: `rstudioapi` and `zip` for automatic path detection and ZIP bundling.)*

### Option A: Run the ShinyR Dashboard

```bash
git clone https://github.com/Chang33456/STS3409_Group_H.git
cd STS3409_Group_H
```

```r
shiny::runApp("ShinyR/ShinyR.R")
```

*(When online, `ShinyR.R` fetches the raw CSVs automatically from GitHub. If running offline, copy `Air_Temp.csv`, `Wind_speed.csv`, and `Air_Pres.csv` into `ShinyR/`.)*

### Option B: Re-run the Offline Data Cleaning & Audit Pipeline

```r
source("Rcoding and csv/Rcoding.R")
```

Running this script recreates `data/processed/` and `docs/` locally inside `Rcoding and csv/` and bundles all 13 output files into `Member1_Vietnam_Climate_Outputs.zip` (matching the pre-uploaded files in `Vietnam_Climate_Outputs/`).
