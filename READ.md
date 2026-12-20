# STS3409: Interactive Maximum Likelihood Estimation for Vietnam Climate Indicators

[![R](https://img.shields.io/badge/R-%3E%3D%204.2.0-blue.svg)](https://www.r-project.org/) [![Shiny](https://img.shields.io/badge/Shiny-Interactive%20Dashboard-2E86C1.svg)](https://shiny.posit.co/) [![Course](https://img.shields.io/badge/Course-STS3409%20Computational%20Statistics-1B4F72.svg)](#)

An interactive **ShinyR** web application and reproducible data-wrangling pipeline applying **Maximum Likelihood Estimation (MLE)** methods (Chapter 5) to over 60 years of daily climatological records for **Vietnam (ASEAN)**.

* **Course:** STS3409 – Computational Statistics (Group Assignment 1, SCL)
* **Instructor:** Dr. Ahmad Hakiim Jamaluddin
* **Study Region:** Vietnam (ASEAN)
* **Repository:** [Chang33456/STS3409](https://github.com/Chang33456/STS3409)
* **Live Shiny App:** *(Replace with your shinyapps.io public URL before submission)*

---

## 1. Data Source & Compliance

All raw climate series are sourced from **NASA Earthdata (GLDAS format)**, satisfying all STS3409 data requirements:

| Requirement | Specification | Our Dataset |
| :--- | :--- | :--- |
| **Domain** | Climate data only | Near-Surface Wind Speed, Air Temperature, Surface Air Pressure |
| **Geography** | Single ASEAN country | Vietnam |
| **Volume** | Minimum 50 years daily ($n \ge 18,250$) | **65 calendar years (`1950-01-01` to `2014-12-30`, $n = 23,740$ daily obs/variable)** |
| **Variables** | Minimum 3 distinct variables | **3 variables**: `Wind_ms` ($\text{m/s}$), `Tair_C` ($^\circ\text{C}$), `Psurf_hPa` ($\text{hPa}$) |
| **Approved Source** | NASA Earthdata / World Bank | NASA Earthdata (GLDAS format) |

### Raw CSV Files (Located in `Rcoding and csv/`)

* `Air_Temp.csv` — Near-surface air temperature (raw unit: $\text{K}$, converted to $^\circ\text{C} = \text{K} - 273.15$)
* `Wind_speed.csv` — Near-surface wind speed (raw unit: $\text{m/s}$)
* `Air_Pres.csv` — Surface air pressure (raw unit: $\text{Pa}$, converted to $\text{hPa} = \text{Pa} / 100$)

> **Data Audit Note:** Although the GLDAS CSV metadata header lists an end date of `2023-01-31`, the actual verified daily observations span **`1950-01-01` to `2014-12-30`** ($23,740$ valid rows per variable, 0 missing values, 0 `-9999` sentinel codes, and 64 complete calendar years plus 364/365 days in 2014).

---

## 2. Repository Structure & Relationship Between Scripts

```text
STS3409/
├── Rcoding and csv/
│   ├── Air_Temp.csv          # Raw NASA GLDAS air temperature data
│   ├── Wind_speed.csv        # Raw NASA GLDAS wind speed data
│   └── Air_Pres.csv          # Raw NASA GLDAS surface air pressure data
├── Rcoding-v2.R              # Offline data cleaning, QA audit & diagnostic exports
├── app.R / New.R             # Interactive ShinyR MLE Dashboard (standalone deployment)
├── DESCRIPTION               # Package dependencies (or renv.lock)
└── README.md                 # Project documentation & reproduction guide
```

### How `Rcoding-v2.R`, the Shiny App, and the Data Source Work Together

To ensure both **scientific reproducibility** and **reliable cloud deployment** on `shinyapps.io`, this repository separates offline auditing from the interactive web application while enforcing the **exact same cleaning logic** (`clean_gldas_df()`):

1. **`Rcoding-v2.R` (Offline Data Cleaning & Audit Pipeline):**
   * **Read Order:** Checks local CSV files first, with automatic fallback to GitHub (`Rcoding and csv/` and repo root).
   * **Purpose:** Performs strict ingestion auditing (checking missing dates, duplicates, `NA`, and `-9999` codes), computes seasonal summaries, runs ACF temporal-dependency diagnostics (daily, 10-day thinned, and annual maxima), and generates the cleaned datasets (`vietnam_climate_daily_clean.csv`, `vietnam_climate_annual_maxima.csv`, etc.) along with data dictionaries for the scientific report.
2. **ShinyR Application (`app.R` / `New.R`):**
   * **Read Order:** Fetches the raw CSVs directly from GitHub (`Rcoding and csv/`) as the primary source, with automatic fallback to local files if offline.
   * **Purpose:** Applies the identical `clean_gldas_df()` function (`skip = 8`, trim date whitespace, coerce numeric, remove `NA` and `-9999`, `inner_join` by `time`, convert units, and classify the 3 monsoon regimes) so the app can run standalone in the cloud without requiring pre-generated intermediate files.
   * **Consistency Guarantee:** Both `Rcoding-v2.R` and the Shiny app produce the exact same sample size ($n = 23,740$), variable names (`time`, `Wind_ms`, `Tair_C`, `Psurf_hPa`), seasonal groupings, and statistical estimates.

---

## 3. Core Features of the ShinyR Dashboard

The application is structured into four interactive tabs aligned with the STS3409 rubric:

1. **Data Explorer:** Interactive sample summary value boxes ($n$, mean, SD, skewness), historical time series with LOWESS trend (`1950–2014`), empirical histogram, and monsoon-regime boxplots (`Northeast Monsoon: Nov–Mar`, `Southwest Monsoon: May–Sep`, `Inter-Monsoon: Apr & Oct`).
2. **MLE Engine:** Overflow-safe analytical log-likelihood, score vector ($\nabla \ell(\hat{\theta}) \approx 0$), `optim()` BFGS estimation with analytical-gradient polishing, AIC/BIC, mathematical formulations, and score root verification curves for **Weibull**, **Gamma**, and **Normal** distributions.
3. **Likelihood Surfaces:** Fast vectorized 2D log-likelihood contour plots with exact $(1-\alpha)$ Wilks joint confidence region boundary and interactive 3D Plotly surface plots.
4. **Inference & Diagnostics:** Observed Fisher Information matrix $I(\hat{\theta}) = -H(\hat{\theta})$, asymptotic covariance matrix $I(\hat{\theta})^{-1}$, comparison of symmetric **Wald CIs** vs. asymmetric **Profile Likelihood CIs**, profile log-likelihood curves, fitted PDF overlay, empirical vs. theoretical CDF, Q-Q plot, and PIT normal quantile residuals.

> **Handling Temporal Dependencies:** Users can switch the Temporal Regime control between all daily records, specific monsoon seasons, and **Annual Maxima (Block Maxima)** to evaluate how seasonality and autocorrelation affect MLE and parameter uncertainty.

---

## 4. Prerequisites & Package Installation

Requires **R ($\ge 4.2.0$)**. Install all required packages by running:

```r
install.packages(c(
  "shiny",
  "bslib",
  "dplyr",
  "ggplot2",
  "plotly"
))
```

---

## 5. How to Run Locally

### Option A: Clone the Repository

```bash
git clone https://github.com/Chang33456/STS3409.git
cd STS3409
```

### Option B: Run the Data Cleaning & Audit Script (`Rcoding-v2.R`)

Open R or RStudio in the repository folder and run:

```r
source("Rcoding-v2.R")
```

This will clean the three raw CSV files, run temporal dependency & data-quality audits, and export the cleaned datasets and summary tables.

### Option C: Launch the Interactive Shiny Dashboard

Open R or RStudio in the repository folder and run:

```r
shiny::runApp("New.R")
# Or, if your main entry file is named app.R:
# shiny::runApp("app.R")
```

If an internet connection is available, the app loads the raw CSVs directly from GitHub. If offline, ensure `Air_Temp.csv`, `Wind_speed.csv`, and `Air_Pres.csv` are placed in the project root or inside `Rcoding and csv/`.

---

## 6. Reproducibility Checklist

* \[x\] Real-world NASA Earthdata GLDAS climate data for Vietnam ($n = 23,740$ daily obs, 1950–2014)
* \[x\] Standalone data cleaning & auditing script (`Rcoding-v2.R`)
* \[x\] Modular ShinyR application with error handling and overflow-safe MLE engine
* \[x\] Interactive 2D/3D likelihood surfaces, Profile Likelihood CIs, and GOF diagnostics
* \[x\] Clear documentation for local and cloud reproduction
