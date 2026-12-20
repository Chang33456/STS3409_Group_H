# ==============================================================================
# STS3409: Computational Statistics - Group Assignment 1
# Member 1 (Aligned 100% with Shiny App: app.R / New.R):
#   Part 1: Data Ingestion, Validation & Cleaning (exact Shiny App schema)
#   Part 2: Data Dictionary Generation
#   Part 3: Temporal Dependence (ACF / 3-Season Stratification), i.i.d. Subsets
#           (Annual Maxima & 10-Day Thinned) & Distribution Justification
#   Part 4: Bundle All Outputs Into a Single Cross-Platform ZIP File
# Repository: https://github.com/Chang33456/STS3409
# Input Files: Air_Temp.csv, Wind_speed.csv, Air_Pres.csv
# ==============================================================================

library(dplyr)
library(readr)
library(tibble)

# ------------------------------------------------------------------------------
# 0. AUTO-DETECT PROJECT FOLDER & SHARED CONSTANTS (MATCHING SHINY APP)
# ------------------------------------------------------------------------------
get_project_dir <- function() {
  # 1. If running in RStudio, automatically locate the folder containing this script
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    ctx_path <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(ctx_path) && file.exists(ctx_path)) {
      return(dirname(ctx_path))
    }
  }
  # 2. If sourced via Rscript / source("--file=..."), locate the script's directory
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)))
  }
  # 3. Fallback to current working directory
  getwd()
}

project_dir <- get_project_dir()
setwd(project_dir)
cat("Working directory set to:", project_dir, "\n\n")

# Exact variable labels & season levels matching Shiny App (app.R / New.R)
VAR_LABELS <- c(
  Wind_ms   = "Near-Surface Wind Speed (m/s)",
  Tair_C    = "Near-Surface Air Temperature (°C)",
  Psurf_hPa = "Surface Air Pressure (hPa)"
)

SEASON_LEVELS <- c(
  "Northeast Monsoon (Nov-Mar)",
  "Southwest Monsoon (May-Sep)",
  "Inter-Monsoon (Apr & Oct)"
)

# Exact GitHub raw base URL matching Shiny App (plus repo root fallback)
GITHUB_BASE_URLS <- c(
  "https://raw.githubusercontent.com/Chang33456/STS3409/main/Rcoding%20and%20csv/",
  "https://raw.githubusercontent.com/Chang33456/STS3409/main/"
)

# Create clean output subfolders automatically
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("docs", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. DATA INGESTION, VALIDATION & CLEANING (MATCHING SHINY APP LOGIC)
# ------------------------------------------------------------------------------
audit_and_clean_gldas_df <- function(df, col_name, src_label, fill_sentinel = -9999) {
  if (is.null(df) || ncol(df) < 2) return(NULL)
  df <- df[, 1:2, drop = FALSE]
  colnames(df) <- c("time", col_name)
  
  raw_time_str <- trimws(as.character(df$time))
  parsed_time  <- as.Date(raw_time_str)
  parsed_val   <- suppressWarnings(as.numeric(df[[col_name]]))
  
  n_raw       <- nrow(df)
  n_bad_date  <- sum(is.na(parsed_time))
  n_raw_na    <- sum(is.na(parsed_val))
  n_sentinel  <- sum(!is.na(parsed_val) & parsed_val == fill_sentinel)
  n_dups_raw  <- sum(duplicated(parsed_time[!is.na(parsed_time)]))
  
  df$time        <- parsed_time
  df[[col_name]] <- parsed_val
  
  # Identical filtering rule to Shiny App's clean_gldas_df()
  clean_df <- df[!is.na(df$time) & !is.na(df[[col_name]]) & df[[col_name]] != fill_sentinel, , drop = FALSE]
  if (nrow(clean_df) == 0) return(NULL)
  
  audit <- tibble(
    variable       = col_name,
    source         = src_label,
    n_raw          = n_raw,
    n_bad_date     = n_bad_date,
    n_raw_na       = n_raw_na,
    n_fill_9999    = n_sentinel,
    n_dups_raw     = n_dups_raw,
    n_clean        = nrow(clean_df)
  )
  
  list(data = clean_df, audit = audit)
}

read_meta_header <- function(src) {
  meta <- tryCatch(readLines(src, n = 7, warn = FALSE), error = function(e) character(0))
  if (length(meta) >= 7) {
    cat("  Metadata:", meta[1], "\n")
    cat("  User End:", meta[3], "\n")
    cat("  Sentinel:", meta[7], "\n")
  }
  meta
}

load_one_variable <- function(candidate_names, local_pattern, col_name, label) {
  # 1. Local exact paths first
  dl_dirs <- c(
    if (nzchar(Sys.getenv("USERPROFILE"))) file.path(Sys.getenv("USERPROFILE"), "Downloads") else character(0),
    file.path(path.expand("~"), "Downloads")
  )
  exact_dirs <- unique(c(
    project_dir,
    file.path(project_dir, "Rcoding and csv"),
    file.path(project_dir, "data", "raw"),
    dl_dirs
  ))
  
  for (d in exact_dirs) {
    if (!dir.exists(d)) next
    for (fname in candidate_names) {
      fpath <- file.path(d, fname)
      if (file.exists(fpath)) {
        cat("Reading (local):", fpath, "\n")
        meta <- read_meta_header(fpath)
        raw_df <- tryCatch(
          read.csv(fpath, skip = 8, stringsAsFactors = FALSE),
          error = function(e) NULL
        )
        res <- audit_and_clean_gldas_df(raw_df, col_name, basename(fpath))
        if (!is.null(res)) {
          res$meta <- meta
          return(res)
        }
      }
    }
  }
  
  # 2. Local recursive regex fallback (mirrors Shiny App's read_gldas_local_fallback)
  search_dirs <- unique(c(".", "Rcoding and csv"))
  search_dirs <- search_dirs[dir.exists(search_dirs)]
  if (length(search_dirs) > 0) {
    all_csvs <- unlist(lapply(search_dirs, function(d) {
      list.files(path = d, pattern = "\\.csv$", recursive = TRUE, full.names = TRUE)
    }))
    matches <- grep(local_pattern, basename(all_csvs), ignore.case = TRUE)
    if (length(matches) > 0) {
      fpath <- all_csvs[matches[1]]
      cat("Reading (local match):", fpath, "\n")
      meta <- read_meta_header(fpath)
      raw_df <- tryCatch(
        read.csv(fpath, skip = 8, stringsAsFactors = FALSE),
        error = function(e) NULL
      )
      res <- audit_and_clean_gldas_df(raw_df, col_name, basename(fpath))
      if (!is.null(res)) {
        res$meta <- meta
        return(res)
      }
    }
  }
  
  # 3. GitHub cloud fallback (exact Shiny App URL first, repo root second)
  for (base_url in GITHUB_BASE_URLS) {
    for (fname in candidate_names) {
      file_url <- paste0(base_url, utils::URLencode(fname))
      raw_df <- tryCatch(
        read.csv(file_url, skip = 8, stringsAsFactors = FALSE),
        error = function(e) NULL
      )
      if (!is.null(raw_df)) {
        cat("Reading (GitHub):", file_url, "\n")
        meta <- read_meta_header(file_url)
        res <- audit_and_clean_gldas_df(raw_df, col_name, fname)
        if (!is.null(res)) {
          res$meta <- meta
          return(res)
        }
      }
    }
  }
  
  stop(paste0(
    "Could not load ", label, " CSV locally or from GitHub (Rcoding and csv / root). ",
    "Check internet connection or place ", candidate_names[1], " beside this script."
  ))
}

# Exact same file list, case variants, regex patterns & join order as Shiny App
obj_tair  <- load_one_variable(c("Air_Temp.csv", "Air_temp.csv"),     "(Air_Temp|Tair_f_tavg).*\\.csv$",   "Tair_K",   "Air Temperature")
obj_wind  <- load_one_variable(c("Wind_speed.csv", "Wind_Speed.csv"), "(Wind_speed|Wind_f_tavg).*\\.csv$", "Wind_ms",  "Wind Speed")
obj_psurf <- load_one_variable(c("Air_Pres.csv", "Air_pres.csv"),     "(Air_Pres|Psurf_f_tavg).*\\.csv$",  "Psurf_Pa", "Air Pressure")

raw_audit <- bind_rows(obj_tair$audit, obj_wind$audit, obj_psurf$audit)

# Exact same merge, conversion, Year/Month & 3-season classification as Shiny App
climate_clean <- obj_tair$data %>%
  inner_join(obj_wind$data,  by = "time") %>%
  inner_join(obj_psurf$data, by = "time") %>%
  mutate(
    Tair_C    = Tair_K - 273.15,   # Kelvin (K) -> Degrees Celsius (°C)
    Psurf_hPa = Psurf_Pa / 100,    # Pascals (Pa) -> Hectopascals (hPa)
    Year      = as.integer(format(time, "%Y")),
    Month     = as.integer(format(time, "%m")),
    Season    = factor(
      case_when(
        Month %in% c(11, 12, 1, 2, 3) ~ "Northeast Monsoon (Nov-Mar)",
        Month %in% c(5, 6, 7, 8, 9)   ~ "Southwest Monsoon (May-Sep)",
        TRUE                          ~ "Inter-Monsoon (Apr & Oct)"
      ),
      levels = SEASON_LEVELS
    ),
    Country   = "Vietnam",
    DOY       = as.integer(format(time, "%j"))
  ) %>%
  arrange(time) %>%
  select(
    time, Tair_K, Wind_ms, Psurf_Pa, Tair_C, Psurf_hPa,
    Year, Month, Season, Country, DOY
  )

# Date completeness & duplicate audit (preserves Date class)
n_dups         <- sum(duplicated(climate_clean$time))
expected_dates <- seq(min(climate_clean$time), max(climate_clean$time), by = "day")
missing_dates  <- expected_dates[!(expected_dates %in% climate_clean$time)]

# Leap-year-aware count of full vs partial calendar years
is_leap_year <- function(y) {
  (y %% 4L == 0L & y %% 100L != 0L) | (y %% 400L == 0L)
}

yr_coverage <- climate_clean %>%
  group_by(Year) %>%
  summarise(n_days = n(), .groups = "drop") %>%
  mutate(
    expected_days = if_else(is_leap_year(Year), 366L, 365L),
    is_full       = n_days >= expected_days
  )

n_total_years   <- nrow(yr_coverage)
full_yrs_tbl    <- yr_coverage[yr_coverage$is_full, , drop = FALSE]
partial_yrs_tbl <- yr_coverage[!yr_coverage$is_full, , drop = FALSE]

year_desc <- if (nrow(partial_yrs_tbl) == 0) {
  sprintf("Calendar year (%d full years: %d-%d)",
          nrow(full_yrs_tbl), min(full_yrs_tbl$Year), max(full_yrs_tbl$Year))
} else {
  partial_str <- paste(
    sprintf("%d (%d/%d days)", partial_yrs_tbl$Year, partial_yrs_tbl$n_days, partial_yrs_tbl$expected_days),
    collapse = ", "
  )
  sprintf("Calendar year (%d full years: %d-%d; partial: %s)",
          nrow(full_yrs_tbl), min(full_yrs_tbl$Year), max(full_yrs_tbl$Year), partial_str)
}

# Check CSV header end-date metadata vs actual latest observation date
hdr_end_line <- if (length(obj_psurf$meta) >= 3) obj_psurf$meta[3] else ""
actual_end   <- max(climate_clean$time)
actual_start <- min(climate_clean$time)

cat("\n================ PART 1: DATA CLEANING AUDIT ================\n")
print(raw_audit)
cat("\nCountry          : Vietnam (ASEAN)\n")
cat("Actual Date Range:", as.character(actual_start), "to", as.character(actual_end), "\n")
if (nzchar(hdr_end_line) && !grepl(as.character(actual_end), hdr_end_line, fixed = TRUE)) {
  cat("NOTE (Metadata)  : CSV header lists '", hdr_end_line,
      "', but actual observation rows end on ", as.character(actual_end), ".\n", sep = "")
}
cat("Total Years      :", n_total_years, "calendar years —", year_desc, "\n")
cat("Sample Size (n)  :", format(nrow(climate_clean), big.mark = ","),
    "daily records per variable (GA1 Min: 18,250)\n")
cat("Duplicate Dates  :", n_dups, " | Calendar Gaps:", length(missing_dates), "\n")
if (length(missing_dates) > 0) {
  cat("First missing    :", paste(as.character(head(missing_dates, 5)), collapse = ", "), "\n")
}
cat("Date Alignment   : Tair=", nrow(obj_tair$data),
    ", Wind=", nrow(obj_wind$data),
    ", Psurf=", nrow(obj_psurf$data),
    ", Inner-Join=", nrow(climate_clean), "\n", sep = "")

write_csv(raw_audit, "docs/raw_ingestion_audit.csv")
write_csv(climate_clean, "data/processed/vietnam_climate_daily_clean.csv")
saveRDS(climate_clean, "data/processed/vietnam_climate_daily_clean.rds")

# ==============================================================================
# PART 2: DATA DICTIONARY GENERATION (ALIGNED WITH SHINY APP SCHEMA)
# ==============================================================================
num_stats <- function(x) {
  c(
    missing_count = as.character(sum(is.na(x))),
    mean = sprintf("%.2f", mean(x, na.rm = TRUE)),
    sd   = sprintf("%.2f", sd(x, na.rm = TRUE)),
    min  = sprintf("%.2f", min(x, na.rm = TRUE)),
    max  = sprintf("%.2f", max(x, na.rm = TRUE))
  )
}

s_year  <- num_stats(climate_clean$Year)
s_month <- num_stats(climate_clean$Month)
s_doy   <- num_stats(climate_clean$DOY)
s_ppa   <- num_stats(climate_clean$Psurf_Pa)
s_phpa  <- num_stats(climate_clean$Psurf_hPa)
s_tk    <- num_stats(climate_clean$Tair_K)
s_tc    <- num_stats(climate_clean$Tair_C)
s_wind  <- num_stats(climate_clean$Wind_ms)

date_desc <- sprintf(
  "Calendar observation date (YYYY-MM-DD); actual span %s to %s",
  as.character(actual_start), as.character(actual_end)
)

data_dictionary <- tibble::tribble(
  ~variable_name, ~source_file, ~data_type, ~description, ~raw_unit, ~clean_unit, ~conversion_formula, ~missing_sentinel, ~missing_count, ~mean, ~sd, ~min, ~max,
  "time",      "Air_Temp.csv / Wind_speed.csv / Air_Pres.csv", "Date",             date_desc,                                                                            "ISO Date", "Date",     "as.Date(trimws(time))",               "None",  sum(is.na(climate_clean$time)),      "NA",                  "NA",                  as.character(actual_start), as.character(actual_end),
  "Tair_K",    "Air_Temp.csv",                                 "Numeric (double)", "Daily area-averaged near-surface air temperature (raw SI)",                            "K",        "K",        "None (Raw SI)",                       "-9999", as.integer(s_tk["missing_count"]),   unname(s_tk["mean"]),   unname(s_tk["sd"]),   unname(s_tk["min"]),   unname(s_tk["max"]),
  "Wind_ms",   "Wind_speed.csv",                               "Numeric (double)", "Near-Surface Wind Speed (m/s) — daily area-averaged",                                  "m/s",      "m/s",      "None (Raw SI)",                       "-9999", as.integer(s_wind["missing_count"]), unname(s_wind["mean"]), unname(s_wind["sd"]), unname(s_wind["min"]), unname(s_wind["max"]),
  "Psurf_Pa",  "Air_Pres.csv",                                 "Numeric (double)", "Daily area-averaged surface air pressure (raw SI)",                                    "Pa",       "Pa",       "None (Raw SI)",                       "-9999", as.integer(s_ppa["missing_count"]),  unname(s_ppa["mean"]),  unname(s_ppa["sd"]),  unname(s_ppa["min"]),  unname(s_ppa["max"]),
  "Tair_C",    "Air_Temp.csv",                                 "Numeric (double)", "Near-Surface Air Temperature (°C) — daily area-averaged",                              "K",        "°C",       "Tair_K - 273.15",                     "-9999", as.integer(s_tc["missing_count"]),   unname(s_tc["mean"]),   unname(s_tc["sd"]),   unname(s_tc["min"]),   unname(s_tc["max"]),
  "Psurf_hPa", "Air_Pres.csv",                                 "Numeric (double)", "Surface Air Pressure (hPa) — daily area-averaged",                                     "Pa",       "hPa",      "Psurf_Pa / 100",                      "-9999", as.integer(s_phpa["missing_count"]), unname(s_phpa["mean"]), unname(s_phpa["sd"]), unname(s_phpa["min"]), unname(s_phpa["max"]),
  "Year",      "Derived",                                      "Integer",          year_desc,                                                                            "None",     "Year",     "as.integer(format(time, '%Y'))",      "None",  as.integer(s_year["missing_count"]), unname(s_year["mean"]), unname(s_year["sd"]), unname(s_year["min"]), unname(s_year["max"]),
  "Month",     "Derived",                                      "Integer",          "Calendar month (1 = Jan to 12 = Dec)",                                                 "None",     "Month",    "as.integer(format(time, '%m'))",      "None",  as.integer(s_month["missing_count"]),unname(s_month["mean"]),unname(s_month["sd"]),unname(s_month["min"]),unname(s_month["max"]),
  "Season",    "Derived",                                      "Factor (3 levels)","Vietnam monsoon regime: Northeast Monsoon (Nov-Mar), Southwest Monsoon (May-Sep), Inter-Monsoon (Apr & Oct)", "None", "Category", "case_when on Month (exact Shiny App levels)", "None", sum(is.na(climate_clean$Season)), "NA", "NA", "NA", "NA",
  "Country",   "Derived (shp_239)",                            "Character",        "Selected ASEAN country name (Vietnam)",                                                "None",     "None",     "Constant ('Vietnam')",                "None",  sum(is.na(climate_clean$Country)),   "NA",                  "NA",                  "Vietnam",                  "Vietnam",
  "DOY",       "Derived",                                      "Integer",          "Day of calendar year (1 to 366)",                                                      "None",     "Day",      "as.integer(format(time, '%j'))",      "None",  as.integer(s_doy["missing_count"]),  unname(s_doy["mean"]),  unname(s_doy["sd"]),  unname(s_doy["min"]),  unname(s_doy["max"])
)

write_csv(data_dictionary, "docs/data_dictionary.csv")

# ==============================================================================
# PART 3: TEMPORAL DEPENDENCE (ACF / 3 SEASONS), i.i.d. SUBSETS & JUSTIFICATION
# ==============================================================================
vars_check <- c("Wind_ms", "Tair_C", "Psurf_hPa")

# 3A. Annual Maxima table (matches Shiny App's regime_select == "ann_max")
annual_maxima <- climate_clean %>%
  group_by(Year) %>%
  summarise(
    n_days              = n(),
    # Compute peak occurrence dates BEFORE overwriting Tair_C/Wind_ms/Psurf_hPa
    time_Tair_C_max     = time[which.max(Tair_C)],
    time_Wind_ms_max    = time[which.max(Wind_ms)],
    time_Psurf_hPa_max  = time[which.max(Psurf_hPa)],
    Tair_C              = max(Tair_C, na.rm = TRUE),
    Wind_ms             = max(Wind_ms, na.rm = TRUE),
    Psurf_hPa           = max(Psurf_hPa, na.rm = TRUE),
    Season              = factor("Annual Maxima"),
    .groups             = "drop"
  )

# Companion table retaining both annual maxima and annual minima for reporting
annual_extremes <- climate_clean %>%
  group_by(Year) %>%
  summarise(
    n_days        = n(),
    Psurf_hPa_max = max(Psurf_hPa, na.rm = TRUE),
    Psurf_hPa_min = min(Psurf_hPa, na.rm = TRUE),
    Tair_C_max    = max(Tair_C, na.rm = TRUE),
    Tair_C_min    = min(Tair_C, na.rm = TRUE),
    Wind_ms_max   = max(Wind_ms, na.rm = TRUE),
    .groups       = "drop"
  )

# 10-day thinned subset (demonstrates that thinning alone does NOT remove seasonality)
daily_thinned_10d <- climate_clean %>%
  arrange(time) %>%
  slice(seq(1, n(), by = 10))

# 3B. ACF & Ljung-Box diagnostics comparing Daily vs 10-day Thinned vs Annual Maxima
compute_acf_row <- function(x, var_name, series_label) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) stop("Insufficient finite observations for ACF on ", var_name, " (", series_label, ").")
  acf_vals <- stats::acf(x, lag.max = min(30L, length(x) - 1L), plot = FALSE)$acf
  lb_lag   <- min(10L, max(1L, floor(length(x) / 5)))
  lb_test  <- stats::Box.test(x, lag = lb_lag, type = "Ljung-Box")
  
  tibble(
    variable       = var_name,
    series         = series_label,
    n_obs          = length(x),
    lag1_acf       = round(as.numeric(acf_vals[2]), 4),
    lag7_acf       = if (length(acf_vals) >= 8)  round(as.numeric(acf_vals[8]), 4)  else NA_real_,
    lag30_acf      = if (length(acf_vals) >= 31) round(as.numeric(acf_vals[31]), 4) else NA_real_,
    ljung_box_lag  = lb_lag,
    ljung_box_Q    = round(as.numeric(lb_test$statistic), 2),
    ljung_box_pval = lb_test$p.value
  )
}

acf_diagnostics <- bind_rows(lapply(vars_check, function(v) {
  bind_rows(
    compute_acf_row(climate_clean[[v]],      v, "Daily (all)"),
    compute_acf_row(daily_thinned_10d[[v]],  v, "Thinned (10-day)"),
    compute_acf_row(annual_maxima[[v]],      v, "Annual Maxima (ann_max)")
  )
}))

cat("\n================ PART 3A: TEMPORAL DEPENDENCE (ACF) ================\n")
print(acf_diagnostics, n = nrow(acf_diagnostics))

# 3C. Monsoon Seasonality Summary (exact 3 Shiny App seasons)
seasonal_summary <- climate_clean %>%
  group_by(Season) %>%
  summarise(
    n_days         = n(),
    Wind_ms_mean   = round(mean(Wind_ms, na.rm = TRUE), 2),
    Wind_ms_sd     = round(sd(Wind_ms, na.rm = TRUE), 2),
    Tair_C_mean    = round(mean(Tair_C, na.rm = TRUE), 2),
    Tair_C_sd      = round(sd(Tair_C, na.rm = TRUE), 2),
    Psurf_hPa_mean = round(mean(Psurf_hPa, na.rm = TRUE), 2),
    Psurf_hPa_sd   = round(sd(Psurf_hPa, na.rm = TRUE), 2),
    .groups        = "drop"
  )

cat("\n================ PART 3B: MONSOON SEASONALITY SUMMARY (3 SEASONS) ================\n")
print(seasonal_summary)

# 3D. Distribution Justification (identical skewness formula & variables as Shiny App)
calc_skew <- function(x) {
  x <- x[is.finite(x)]
  round(mean((x - mean(x))^3) / (sd(x)^3), 4)
}

dist_justification <- tibble::tribble(
  ~variable, ~column_name, ~support, ~empirical_skewness, ~app_candidate_distributions, ~theoretical_extensions, ~climatological_literature_justification,
  VAR_LABELS[["Wind_ms"]],   "Wind_ms",   "(0, +Inf)",    calc_skew(climate_clean$Wind_ms),
  "Weibull, Gamma, Normal (implemented in Shiny App)",
  "Lognormal (wind speed); GEV (annual maxima)",
  "Near-surface wind speed is strictly positive and right-skewed. Weibull and Gamma capture tail wind gusts (Justus et al., 1978; Carta et al., 2009); Normal serves as a symmetric baseline.",
  VAR_LABELS[["Tair_C"]],    "Tair_C",    "(-Inf, +Inf)", calc_skew(climate_clean$Tair_C),
  "Normal, Weibull, Gamma (implemented in Shiny App)",
  "GEV (annual heat maxima)",
  "Near-surface air temperature (°C) varies across monsoon cycles with mild negative skewness overall; stratified daily values approximate Gaussian fluctuations (Wilks, 2011), while extremes follow GEV theory (Coles, 2001).",
  VAR_LABELS[["Psurf_hPa"]], "Psurf_hPa", "(0, +Inf)",    calc_skew(climate_clean$Psurf_hPa),
  "Normal, Gamma, Weibull (implemented in Shiny App)",
  "GEV (annual minima/maxima)",
  "Synoptic surface air pressure fluctuates nearly symmetrically around terrain-adjusted mean pressure, making Normal physically appropriate within monsoon regimes; extremes follow GEV theory."
)

# Save all processed datasets & documentation tables
saveRDS(annual_maxima,     "data/processed/vietnam_climate_annual_maxima.rds")
write_csv(annual_maxima,   "data/processed/vietnam_climate_annual_maxima.csv")
saveRDS(annual_extremes,   "data/processed/vietnam_climate_annual_extremes.rds")
write_csv(annual_extremes, "data/processed/vietnam_climate_annual_extremes.csv")
saveRDS(daily_thinned_10d, "data/processed/vietnam_climate_thinned_10d.rds")
write_csv(daily_thinned_10d, "data/processed/vietnam_climate_thinned_10d.csv")

write_csv(acf_diagnostics,    "docs/acf_temporal_diagnostics.csv")
write_csv(seasonal_summary,   "docs/seasonal_summary.csv")
write_csv(dist_justification, "docs/distribution_justification.csv")

cat("\nDone! All cleaned datasets and documentation saved inside:\n  ", project_dir, "\n")

# ==============================================================================
# PART 4: BUNDLE ALL OUTPUTS INTO A SINGLE ZIP FILE (FIXED & CROSS-PLATFORM)
# ==============================================================================
zip_filename <- "Member1_Vietnam_Climate_Outputs.zip"

output_files <- c(
  list.files("data/processed", full.names = TRUE),
  list.files("docs", full.names = TRUE)
)
output_files <- output_files[file.exists(output_files)]

if (file.exists(zip_filename)) file.remove(zip_filename)

if (length(output_files) > 0) {
  if (requireNamespace("zip", quietly = TRUE)) {
    zip::zipr(zipfile = zip_filename, files = output_files)
  } else if (.Platform$OS.type == "windows") {
    system2("powershell", args = c(
      "-Command",
      sprintf(
        "Compress-Archive -Path 'data/processed/*','docs/*' -DestinationPath '%s' -Force",
        zip_filename
      )
    ))
  } else {
    utils::zip(zipfile = zip_filename, files = output_files)
  }
  cat("All outputs compiled into single ZIP file:", file.path(project_dir, zip_filename), "\n")
} else {
  warning("No output files found to bundle into ZIP.")
}
