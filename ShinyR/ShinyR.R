# ==============================================================================
# STS3409: Computational Statistics - Group Assignment 1
# Interactive Maximum Likelihood Estimation for Vietnam Climate Indicators
# Data Source: NASA Earthdata (GLDAS format) via GitHub (Chang33456/STS3409)
# ==============================================================================

library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
library(plotly)

# ------------------------------------------------------------------------------
# 1. HELPERS & DATA LOADING MODULE (GitHub Primary + Local Fallback)
# ------------------------------------------------------------------------------
VAR_LABELS <- c(
  Wind_ms   = "Near-Surface Wind Speed (m/s)",
  Tair_C    = "Near-Surface Air Temperature (°C)",
  Psurf_hPa = "Surface Air Pressure (hPa)"
)

get_var_label <- function(var) {
  lbl <- VAR_LABELS[[var]]
  if (is.null(lbl)) var else lbl
}

clean_gldas_df <- function(df, col_name) {
  if (ncol(df) < 2) return(NULL)
  df <- df[, 1:2, drop = FALSE]
  colnames(df) <- c("time", col_name)
  df$time <- as.Date(trimws(as.character(df$time)))
  df[[col_name]] <- suppressWarnings(as.numeric(df[[col_name]]))
  df <- df[!is.na(df$time) & !is.na(df[[col_name]]) & df[[col_name]] != -9999, ]
  df
}

load_climate_data <- function() {
  base_url <- "https://raw.githubusercontent.com/Chang33456/STS3409/main/Rcoding%20and%20csv/"
  
  read_gldas_github <- function(candidate_names, col_name) {
    for (fname in candidate_names) {
      file_url <- paste0(base_url, utils::URLencode(fname))
      res <- tryCatch(
        read.csv(file_url, skip = 8, stringsAsFactors = FALSE),
        error = function(e) NULL
      )
      if (!is.null(res)) {
        cleaned <- clean_gldas_df(res, col_name)
        if (!is.null(cleaned) && nrow(cleaned) > 0) return(cleaned)
      }
    }
    NULL
  }
  
  read_gldas_local_fallback <- function(pattern, col_name) {
    search_dirs <- unique(c(".", "Rcoding and csv"))
    search_dirs <- search_dirs[dir.exists(search_dirs)]
    if (length(search_dirs) == 0) return(NULL)
    all_csvs <- unlist(lapply(search_dirs, function(d) {
      list.files(path = d, pattern = "\\.csv$", recursive = TRUE, full.names = TRUE)
    }))
    if (length(all_csvs) == 0) return(NULL)
    matches <- grep(pattern, basename(all_csvs), ignore.case = TRUE)
    if (length(matches) == 0) return(NULL)
    res <- tryCatch(
      read.csv(all_csvs[matches[1]], skip = 8, stringsAsFactors = FALSE),
      error = function(e) NULL
    )
    if (is.null(res)) return(NULL)
    cleaned <- clean_gldas_df(res, col_name)
    if (!is.null(cleaned) && nrow(cleaned) > 0) return(cleaned)
    NULL
  }
  
  load_one <- function(gh_names, local_pat, col_name, label) {
    df <- read_gldas_github(gh_names, col_name)
    if (is.null(df)) {
      df <- read_gldas_local_fallback(local_pat, col_name)
    }
    if (is.null(df)) {
      stop(paste0(
        "Could not load ", label, " CSV from GitHub (Rcoding and csv) or local fallback. ",
        "Check internet connection or place ", gh_names[1], " beside app.R."
      ))
    }
    df
  }
  
  df_tair  <- load_one(c("Air_Temp.csv", "Air_temp.csv"),     "(Air_Temp|Tair_f_tavg).*\\.csv$",   "Tair_K",   "Air Temperature")
  df_wind  <- load_one(c("Wind_speed.csv", "Wind_Speed.csv"), "(Wind_speed|Wind_f_tavg).*\\.csv$", "Wind_ms",  "Wind Speed")
  df_psurf <- load_one(c("Air_Pres.csv", "Air_pres.csv"),     "(Air_Pres|Psurf_f_tavg).*\\.csv$",  "Psurf_Pa", "Air Pressure")
  
  df_tair %>%
    inner_join(df_wind,  by = "time") %>%
    inner_join(df_psurf, by = "time") %>%
    mutate(
      Tair_C    = Tair_K - 273.15,
      Psurf_hPa = Psurf_Pa / 100,
      Year      = as.integer(format(time, "%Y")),
      Month     = as.integer(format(time, "%m")),
      Season    = factor(
        case_when(
          Month %in% c(11, 12, 1, 2, 3) ~ "Northeast Monsoon (Nov-Mar)",
          Month %in% c(5, 6, 7, 8, 9)   ~ "Southwest Monsoon (May-Sep)",
          TRUE                          ~ "Inter-Monsoon (Apr & Oct)"
        ),
        levels = c(
          "Northeast Monsoon (Nov-Mar)",
          "Southwest Monsoon (May-Sep)",
          "Inter-Monsoon (Apr & Oct)"
        )
      )
    ) %>%
    arrange(time)
}


# ------------------------------------------------------------------------------
# 2. MATHEMATICAL MLE ENGINE (Overflow-Safe & Cancellation-Safe)
# ------------------------------------------------------------------------------

loglik_fn <- function(theta, x, dist) {
  n <- length(x)
  if (n == 0L) return(-Inf)
  if (dist == "Weibull") {
    k <- theta[1]; lambda <- theta[2]
    if (!is.finite(k) || !is.finite(lambda) || k <= 0 || lambda <= 0 || any(x <= 0)) return(-Inf)
    log_lam <- log(lambda)
    log_z <- log(x) - log_lam
    u <- k * log_z
    if (any(!is.finite(u)) || any(u > 700)) return(-Inf)
    val <- n * (log(k) - log_lam) + (k - 1) * sum(log_z) - sum(exp(u))
    if (!is.finite(val)) return(-Inf)
    return(val)
  } else if (dist == "Gamma") {
    alpha <- theta[1]; beta <- theta[2]
    if (!is.finite(alpha) || !is.finite(beta) || alpha <= 0 || beta <= 0 || any(x <= 0)) return(-Inf)
    val <- sum(stats::dgamma(x, shape = alpha, rate = beta, log = TRUE))
    if (!is.finite(val)) return(-Inf)
    return(val)
  } else if (dist == "Normal") {
    mu <- theta[1]; sigma <- theta[2]
    if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0) return(-Inf)
    val <- -0.5 * n * log(2 * pi) - n * log(sigma) - sum((x - mu)^2) / (2 * sigma^2)
    if (!is.finite(val)) return(-Inf)
    return(val)
  }
  -Inf
}

compute_ll_grid <- function(p1_seq, p2_seq, x, dist) {
  n <- length(x)
  z_mat <- matrix(NA_real_, nrow = length(p1_seq), ncol = length(p2_seq))
  if (n == 0L || length(p1_seq) == 0L || length(p2_seq) == 0L) return(z_mat)
  
  if (dist == "Weibull") {
    if (any(x <= 0)) return(z_mat)
    lx <- log(x)
    mean_lx <- mean(lx)
    max_lx <- max(lx)
    lx_shifted <- lx - max_lx
    log_p2 <- log(p2_seq)
    for (i in seq_along(p1_seq)) {
      k <- p1_seq[i]
      if (!is.finite(k) || k <= 0) next
      log_k <- log(k)
      scaled <- k * lx_shifted
      if (any(!is.finite(scaled))) next
      log_c <- log(sum(exp(scaled)))
      log_sum_zk <- k * (max_lx - log_p2) + log_c
      vals <- n * (log_k - log_p2 + (k - 1) * (mean_lx - log_p2)) - exp(log_sum_zk)
      vals[!is.finite(p2_seq) | p2_seq <= 0 | !is.finite(log_sum_zk) | log_sum_zk > 700 | !is.finite(vals)] <- NA_real_
      z_mat[i, ] <- vals
    }
  } else if (dist == "Gamma") {
    if (any(x <= 0)) return(z_mat)
    x_bar <- mean(x)
    sum_log_ratio <- sum(log(x / x_bar))
    for (i in seq_along(p1_seq)) {
      a <- p1_seq[i]
      if (!is.finite(a) || a <= 0) next
      vals <- n * stats::dgamma(x_bar, shape = a, rate = p2_seq, log = TRUE) + (a - 1) * sum_log_ratio
      vals[!is.finite(p2_seq) | p2_seq <= 0 | !is.finite(vals)] <- NA_real_
      z_mat[i, ] <- vals
    }
  } else if (dist == "Normal") {
    x_bar <- mean(x)
    sse <- sum((x - x_bar)^2)
    log_2pi <- log(2 * pi)
    for (i in seq_along(p1_seq)) {
      mu <- p1_seq[i]
      if (!is.finite(mu)) next
      ss <- sse + n * (mu - x_bar)^2
      vals <- -0.5 * n * log_2pi - n * log(p2_seq) - ss / (2 * p2_seq^2)
      vals[!is.finite(p2_seq) | p2_seq <= 0 | !is.finite(vals)] <- NA_real_
      z_mat[i, ] <- vals
    }
  }
  z_mat
}

score_fn <- function(theta, x, dist) {
  n <- length(x)
  if (n == 0L) return(c(NA_real_, NA_real_))
  if (dist == "Weibull") {
    k <- theta[1]; lambda <- theta[2]
    if (!is.finite(k) || !is.finite(lambda) || k <= 0 || lambda <= 0 || any(x <= 0)) {
      return(c(NA_real_, NA_real_))
    }
    log_z <- log(x) - log(lambda)
    u <- k * log_z
    if (any(!is.finite(u)) || any(u > 700)) return(c(NA_real_, NA_real_))
    zk <- exp(u)
    d_k <- n / k + sum(log_z * (1 - zk))
    d_l <- (k / lambda) * (sum(zk) - n)
    return(c(d_k, d_l))
  } else if (dist == "Gamma") {
    alpha <- theta[1]; beta <- theta[2]
    if (!is.finite(alpha) || !is.finite(beta) || alpha <= 0 || beta <= 0 || any(x <= 0)) {
      return(c(NA_real_, NA_real_))
    }
    x_bar <- mean(x)
    d_a <- n * (log(beta * x_bar) - digamma(alpha)) + sum(log(x / x_bar))
    d_b <- n * alpha / beta - sum(x)
    return(c(d_a, d_b))
  } else if (dist == "Normal") {
    mu <- theta[1]; sigma <- theta[2]
    if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0) {
      return(c(NA_real_, NA_real_))
    }
    d_m <- sum(x - mu) / (sigma^2)
    d_s <- -n / sigma + sum((x - mu)^2) / (sigma^3)
    return(c(d_m, d_s))
  }
  c(NA_real_, NA_real_)
}

hessian_fn <- function(theta, x, dist) {
  n <- length(x)
  if (n == 0L) return(matrix(NA_real_, 2, 2))
  if (dist == "Weibull") {
    k <- theta[1]; lambda <- theta[2]
    if (!is.finite(k) || !is.finite(lambda) || k <= 0 || lambda <= 0 || any(x <= 0)) {
      return(matrix(NA_real_, 2, 2))
    }
    log_z <- log(x) - log(lambda)
    u <- k * log_z
    if (any(!is.finite(u)) || any(u > 700)) return(matrix(NA_real_, 2, 2))
    zk <- exp(u)
    h_kk <- -n / (k^2) - sum(zk * (log_z^2))
    h_ll <- (n * k) / (lambda^2) - (k * (k + 1) / (lambda^2)) * sum(zk)
    h_kl <- ((sum(zk) - n) + k * sum(zk * log_z)) / lambda
    return(matrix(c(h_kk, h_kl, h_kl, h_ll), nrow = 2, byrow = TRUE))
  } else if (dist == "Gamma") {
    alpha <- theta[1]; beta <- theta[2]
    if (!is.finite(alpha) || !is.finite(beta) || alpha <= 0 || beta <= 0 || any(x <= 0)) {
      return(matrix(NA_real_, 2, 2))
    }
    h_aa <- -n * trigamma(alpha)
    h_ab <- n / beta
    h_bb <- -n * alpha / (beta^2)
    return(matrix(c(h_aa, h_ab, h_ab, h_bb), nrow = 2, byrow = TRUE))
  } else if (dist == "Normal") {
    mu <- theta[1]; sigma <- theta[2]
    if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0) {
      return(matrix(NA_real_, 2, 2))
    }
    h_mm <- -n / (sigma^2)
    h_ms <- -2 * sum(x - mu) / (sigma^3)
    h_ss <- n / (sigma^2) - 3 * sum((x - mu)^2) / (sigma^4)
    return(matrix(c(h_mm, h_ms, h_ms, h_ss), nrow = 2, byrow = TRUE))
  }
  matrix(NA_real_, 2, 2)
}

init_params <- function(x, dist) {
  m <- mean(x)
  v <- var(x)
  s <- sd(x)
  if (dist == "Weibull") {
    cv <- max(s / max(m, 1e-8), 1e-6)
    k0 <- max(0.5, cv^(-1.086))
    l0 <- m / gamma(1 + 1 / k0)
    return(c(k0, l0))
  } else if (dist == "Gamma") {
    a0 <- max(0.5, (m^2) / max(v, 1e-12))
    b0 <- max(1e-4, m / max(v, 1e-12))
    return(c(a0, b0))
  } else {
    return(c(m, max(s, 1e-6)))
  }
}

compute_profile_ci <- function(x, dist, mle_hat, se_hat, param_idx, cutoff) {
  est <- mle_hat[param_idx]
  se  <- ifelse(!is.finite(se_hat[param_idx]) || se_hat[param_idx] <= 0, abs(est) * 0.05, se_hat[param_idx])
  is_pos_param <- (dist %in% c("Weibull", "Gamma")) || (dist == "Normal" && param_idx == 2)
  lx <- if (dist %in% c("Weibull", "Gamma")) log(x) else NULL
  x_bar <- mean(x)
  
  prof_ll_eval <- function(val) {
    if (!is.finite(val)) return(-Inf)
    if (is_pos_param && val <= 0) return(-Inf)
    
    if (dist == "Weibull" && param_idx == 1) {
      lw <- val * lx
      lw_max <- max(lw)
      if (!is.finite(lw_max)) return(-Inf)
      log_mean_xk <- lw_max + log(mean(exp(lw - lw_max)))
      lam_hat <- exp(log_mean_xk / val)
      return(loglik_fn(c(val, lam_hat), x, "Weibull"))
    }
    
    if (dist == "Weibull" && param_idx == 2) {
      obj <- function(log_k) {
        v <- -loglik_fn(c(exp(log_k), val), x, "Weibull")
        if (!is.finite(v)) return(1e30)
        v
      }
      lk0 <- log(mle_hat[1])
      opt_n <- tryCatch(
        optimize(obj, interval = c(lk0 - 2.0, lk0 + 2.0), tol = 1e-9),
        error = function(e) NULL
      )
      if (is.null(opt_n) || opt_n$objective >= 1e29) return(-Inf)
      return(-opt_n$objective)
    }
    
    if (dist == "Gamma" && param_idx == 1) {
      beta_hat <- val / x_bar
      return(loglik_fn(c(val, beta_hat), x, "Gamma"))
    }
    
    if (dist == "Gamma" && param_idx == 2) {
      obj <- function(log_a) {
        v <- -loglik_fn(c(exp(log_a), val), x, "Gamma")
        if (!is.finite(v)) return(1e30)
        v
      }
      la0 <- log(mle_hat[1])
      opt_n <- tryCatch(
        optimize(obj, interval = c(la0 - 2.5, la0 + 2.5), tol = 1e-9),
        error = function(e) NULL
      )
      if (is.null(opt_n) || opt_n$objective >= 1e29) return(-Inf)
      return(-opt_n$objective)
    }
    
    if (dist == "Normal" && param_idx == 1) {
      sig_hat <- sqrt(mean((x - val)^2))
      return(loglik_fn(c(val, sig_hat), x, "Normal"))
    }
    if (dist == "Normal" && param_idx == 2) {
      return(loglik_fn(c(x_bar, val), x, "Normal"))
    }
    
    -Inf
  }
  
  span <- 4.5 * se
  low_bound  <- est - span
  high_bound <- est + span
  if (is_pos_param) {
    low_bound <- max(low_bound, 1e-5)
  }
  
  root_target <- function(v) {
    val_p <- prof_ll_eval(v)
    if (!is.finite(val_p)) return(NA_real_)
    val_p - cutoff
  }
  
  find_profile_bound <- function(start_val, direction = c("low", "high")) {
    direction <- match.arg(direction)
    b_valid <- est
    b_curr <- start_val
    step <- 2 * se
    iter <- 0L
    
    while (iter < 30L) {
      if (is_pos_param && b_curr <= 1e-6) {
        b_curr <- 1e-6
        break
      }
      r_val <- root_target(b_curr)
      if (!is.finite(r_val)) {
        b_curr <- 0.5 * (b_curr + b_valid)
        iter <- iter + 1L
        next
      }
      if (r_val <= 0) break
      b_valid <- b_curr
      if (direction == "low") {
        b_curr <- if (is_pos_param) {
          max(if (b_curr > step) b_curr - step else b_curr * 0.6, 1e-6)
        } else {
          b_curr - step
        }
      } else {
        b_curr <- b_curr + step
      }
      step <- step * 1.5
      iter <- iter + 1L
    }
    
    r_end <- root_target(b_curr)
    if (!is.finite(r_end) || r_end > 0) return(NA_real_)
    interval <- if (direction == "low") c(b_curr, est) else c(est, b_curr)
    tryCatch(
      uniroot(root_target, interval = interval, tol = 1e-7)$root,
      error = function(e) NA_real_
    )
  }
  
  ci_low  <- find_profile_bound(low_bound,  "low")
  ci_high <- find_profile_bound(high_bound, "high")
  
  plot_low  <- if (is.finite(ci_low))  min(low_bound,  ci_low  - 0.5 * se) else low_bound
  plot_high <- if (is.finite(ci_high)) max(high_bound, ci_high + 0.5 * se) else high_bound
  if (is_pos_param) plot_low <- max(plot_low, 1e-5)
  
  grid_vals <- sort(unique(c(seq(plot_low, plot_high, length.out = 65), est)))
  prof_vals <- vapply(grid_vals, prof_ll_eval, numeric(1))
  
  curve_df <- data.frame(param = grid_vals, prof_ll = prof_vals)
  curve_df <- curve_df[is.finite(curve_df$prof_ll), , drop = FALSE]
  
  list(
    ci = c(Lower = ci_low, Upper = ci_high),
    curve = curve_df
  )
}

fit_mle_model <- function(x, dist, conf_level = 0.95) {
  theta0 <- init_params(x, dist)
  
  to_unconstrained <- function(th) {
    if (dist %in% c("Weibull", "Gamma")) return(log(th))
    c(th[1], log(th[2]))
  }
  to_constrained <- function(phi) {
    if (dist %in% c("Weibull", "Gamma")) return(exp(phi))
    c(phi[1], exp(phi[2]))
  }
  
  neg_ll_unc <- function(phi) {
    th <- to_constrained(phi)
    val <- -loglik_fn(th, x, dist)
    if (!is.finite(val)) return(1e30)
    val
  }
  
  neg_score_unc <- function(phi) {
    th <- to_constrained(phi)
    sc <- score_fn(th, x, dist)
    if (any(!is.finite(sc))) return(c(NA_real_, NA_real_))
    if (dist %in% c("Weibull", "Gamma")) return(-sc * th)
    c(-sc[1], -sc[2] * th[2])
  }
  
  opt <- optim(
    par = to_unconstrained(theta0),
    fn = neg_ll_unc,
    method = "BFGS",
    control = list(reltol = 1e-14, maxit = 1000)
  )
  
  mle_tmp <- to_constrained(opt$par)
  sc_tmp <- score_fn(mle_tmp, x, dist)
  norm_tmp <- if (all(is.finite(sc_tmp))) sqrt(sum(sc_tmp^2)) else Inf
  
  if (norm_tmp > 1e-4) {
    opt_polish <- tryCatch(
      optim(
        par = opt$par,
        fn = neg_ll_unc,
        gr = neg_score_unc,
        method = "BFGS",
        control = list(reltol = 1e-15, maxit = 500)
      ),
      error = function(e) NULL
    )
    if (!is.null(opt_polish) && is.finite(opt_polish$value) && opt_polish$value <= opt$value) {
      mle_p <- to_constrained(opt_polish$par)
      sc_p <- score_fn(mle_p, x, dist)
      norm_p <- if (all(is.finite(sc_p))) sqrt(sum(sc_p^2)) else Inf
      if (opt_polish$value < opt$value || norm_p < norm_tmp) {
        opt <- opt_polish
      }
    }
  }
  
  mle_hat <- to_constrained(opt$par)
  max_ll  <- -opt$value
  
  score_at_mle <- score_fn(mle_hat, x, dist)
  H_obs <- hessian_fn(mle_hat, x, dist)
  I_obs <- -H_obs
  
  cov_mat <- tryCatch(solve(I_obs), error = function(e) matrix(NA_real_, 2, 2))
  diag_cov <- diag(cov_mat)
  se_hat <- ifelse(is.finite(diag_cov) & diag_cov > 0, sqrt(diag_cov), NA_real_)
  
  z_crit <- qnorm(1 - (1 - conf_level) / 2)
  wald_lower <- mle_hat - z_crit * se_hat
  wald_upper <- mle_hat + z_crit * se_hat
  
  cutoff <- max_ll - 0.5 * qchisq(conf_level, df = 1)
  prof_ci_1 <- compute_profile_ci(x, dist, mle_hat, se_hat, param_idx = 1, cutoff = cutoff)
  prof_ci_2 <- compute_profile_ci(x, dist, mle_hat, se_hat, param_idx = 2, cutoff = cutoff)
  
  p_names <- switch(
    dist,
    "Weibull" = c("Shape (k)", "Scale (lambda)"),
    "Gamma"   = c("Shape (alpha)", "Rate (beta)"),
    "Normal"  = c("Mean (mu)", "SD (sigma)")
  )
  
  k_params <- 2
  n <- length(x)
  aic <- 2 * k_params - 2 * max_ll
  bic <- log(n) * k_params - 2 * max_ll
  
  list(
    dist = dist,
    param_names = p_names,
    mle = mle_hat,
    max_ll = max_ll,
    aic = aic,
    bic = bic,
    convergence = opt$convergence,
    score = score_at_mle,
    hessian = H_obs,
    fisher_info = I_obs,
    cov_mat = cov_mat,
    se = se_hat,
    wald_ci = cbind(Lower = wald_lower, Upper = wald_upper),
    prof_ci = rbind(prof_ci_1$ci, prof_ci_2$ci),
    prof_curve_1 = prof_ci_1$curve,
    prof_curve_2 = prof_ci_2$curve,
    cutoff = cutoff,
    n = n
  )
}


# ------------------------------------------------------------------------------
# 3. USER INTERFACE (UI) — Responsive Layout with Compact Value Boxes
# ------------------------------------------------------------------------------
ui <- page_navbar(
  title = "STS3409 | Vietnam Climate MLE Analytics",
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#1B4F72",
    secondary = "#2E86C1",
    base_font = font_google("Inter")
  ),
  header = tags$head(
    tags$style(HTML("
      #run_btn {
        display: inline-flex;
        align-items: center;
        justify-content: center;
        gap: 8px;
        background-color: #2471A3;
        border: 1px solid #1B4F72;
        color: #FFFFFF;
        font-weight: 600;
        border-radius: 6px;
        padding: 9px 12px;
        transition: background-color 0.15s ease, opacity 0.15s ease;
        box-shadow: none;
      }
      #run_btn:hover:not(:disabled) {
        background-color: #1F618D;
        color: #FFFFFF;
      }
      #run_btn:active:not(:disabled) {
        background-color: #1B4F72;
        color: #FFFFFF;
      }
      #run_btn:focus-visible {
        outline: 0;
        box-shadow: 0 0 0 0.22rem rgba(36, 113, 163, 0.35);
      }
      #run_btn:disabled {
        opacity: 0.72;
        cursor: wait;
      }
      html.shiny-busy #run_btn {
        pointer-events: none;
        opacity: 0.78;
        cursor: wait;
      }
      .vb-compact .value-box-value {
        font-size: clamp(1.1rem, 1.7vw, 1.55rem) !important;
        line-height: 1.2 !important;
        white-space: nowrap;
      }
      .vb-compact .value-box-area {
        overflow: hidden;
      }
    ")),
    tags$script(HTML("
      (function() {
        var origHtml = null;
        var busyTimer = null;
        document.addEventListener('shiny:busy', function() {
          var btn = document.getElementById('run_btn');
          if (!btn) return;
          if (origHtml === null) origHtml = btn.innerHTML;
          clearTimeout(busyTimer);
          busyTimer = setTimeout(function() {
            btn.disabled = true;
            btn.innerHTML = '<span class=\"spinner-border spinner-border-sm\" role=\"status\" aria-hidden=\"true\"></span> Computing...';
          }, 120);
        });
        document.addEventListener('shiny:idle', function() {
          clearTimeout(busyTimer);
          busyTimer = null;
          var btn = document.getElementById('run_btn');
          if (!btn) return;
          btn.disabled = false;
          if (origHtml !== null) btn.innerHTML = origHtml;
        });
      })();
    "))
  ),
  
  sidebar = sidebar(
    width = 300,
    title = "Climate & Model Controls",
    selectInput(
      "var_select", "1. Climate Variable:",
      choices = c(
        "Near-Surface Wind Speed (m/s)" = "Wind_ms",
        "Near-Surface Air Temperature (°C)" = "Tair_C",
        "Surface Air Pressure (hPa)" = "Psurf_hPa"
      ),
      selected = "Wind_ms"
    ),
    selectInput(
      "dist_select", "2. Candidate Distribution:",
      choices = c("Weibull", "Gamma", "Normal"),
      selected = "Weibull"
    ),
    selectInput(
      "regime_select", "3. Temporal Regime (i.i.d. Handling):",
      choices = c(
        "All Daily Records (1950–2014)" = "all",
        "Northeast Monsoon (Nov–Mar)" = "NE",
        "Southwest Monsoon (May–Sep)" = "SW",
        "Inter-Monsoon (Apr & Oct)" = "IM",
        "Annual Maxima (Block Maxima)" = "ann_max"
      ),
      selected = "all"
    ),
    sliderInput(
      "conf_level", "4. Confidence Level (1 - α):",
      min = 0.80, max = 0.99, value = 0.95, step = 0.01
    ),
    uiOutput("pending_run_note"),
    actionButton(
      "run_btn", "Run Analysis",
      icon  = icon("play"),
      class = "w-100 mb-2"
    ),
    hr(),
    uiOutput("climatological_note"),
    div(
      class = "text-muted small mt-2",
      strong("Study Region: "), "Vietnam (ASEAN)", br(),
      strong("Source: "), "NASA Earthdata (GLDAS format)", br(),
      strong("Repository: "),
      tags$a(
        href = "https://github.com/Chang33456/STS3409",
        target = "_blank",
        "Chang33456/STS3409"
      )
    )
  ),
  
  # TAB 1: Data Explorer
  nav_panel(
    title = "1. Data Explorer",
    icon = icon("chart-line"),
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      fill = FALSE,
      value_box(title = "Sample Size (n)", value = textOutput("vb_n", inline = TRUE), theme = "primary", class = "vb-compact"),
      value_box(title = "Sample Mean", value = textOutput("vb_mean", inline = TRUE), theme = "info", class = "vb-compact"),
      value_box(title = "Sample SD", value = textOutput("vb_sd", inline = TRUE), theme = "secondary", class = "vb-compact"),
      value_box(title = "Skewness", value = textOutput("vb_skew", inline = TRUE), theme = "warning", class = "vb-compact")
    ),
    layout_columns(
      col_widths = c(7, 5),
      fill = FALSE,
      card(
        fill = FALSE, full_screen = TRUE,
        card_header("Historical Time Series with LOWESS Trend (1950–2014)"),
        plotOutput("eda_ts_plot", height = "340px")
      ),
      card(
        fill = FALSE, full_screen = TRUE,
        card_header("Empirical Distribution Histogram"),
        plotOutput("eda_hist_plot", height = "340px")
      )
    ),
    card(
      fill = FALSE, full_screen = TRUE,
      card_header("Seasonal Distribution Boxplots Across Monsoon Regimes"),
      plotOutput("eda_season_plot", height = "310px")
    )
  ),
  
  # TAB 2: MLE Engine
  nav_panel(
    title = "2. MLE Engine",
    icon = icon("calculator"),
    layout_columns(
      col_widths = c(4, 4, 4),
      fill = FALSE,
      value_box(
        title = "Maximized Log-Likelihood ℓ(θ̂)",
        value = textOutput("vb_maxll", inline = TRUE),
        p(textOutput("vb_ll_sub", inline = TRUE), class = "mb-0 small opacity-75"),
        theme = "primary",
        class = "vb-compact"
      ),
      value_box(
        title = "AIC (Information Criterion)",
        value = textOutput("vb_aic", inline = TRUE),
        p(textOutput("vb_bic_sub", inline = TRUE), class = "mb-0 small opacity-75"),
        theme = "info",
        class = "vb-compact"
      ),
      value_box(
        title = "Convergence & Score Check",
        value = textOutput("vb_conv_status", inline = TRUE),
        p(textOutput("vb_conv_norm", inline = TRUE), class = "mb-0 small opacity-75"),
        theme = "success",
        class = "vb-compact"
      )
    ),
    layout_columns(
      col_widths = c(7, 5),
      fill = FALSE,
      card(
        fill = FALSE,
        card_header("MLE Parameter Estimates & Score Function Roots"),
        div(style = "overflow-x: auto;", tableOutput("mle_table")),
        p(class = "text-muted small mb-0", "Note: At the global maximum, the analytical score vector ∇ℓ(θ̂) vanishes toward zero (||∇ℓ|| ≈ 0).")
      ),
      card(
        fill = FALSE,
        card_header("Analytical Formulations for Selected Distribution"),
        uiOutput("math_formulas_ui")
      )
    ),
    card(
      fill = FALSE, full_screen = TRUE,
      card_header("Score Function Root Verification Curves (∂ℓ/∂θⱼ = 0 at MLE)"),
      plotOutput("score_root_plot", height = "330px")
    )
  ),
  
  # TAB 3: Likelihood Surfaces (Native Plotly 2D + 3D)
  nav_panel(
    title = "3. Likelihood Surfaces",
    icon = icon("mountain"),
    layout_columns(
      col_widths = c(6, 6),
      fill = FALSE,
      card(
        fill = FALSE, full_screen = TRUE,
        card_header("2D Log-Likelihood Contour Plot with Joint Confidence Region"),
        plotlyOutput("ll_contour_plot", height = "460px"),
        p(class = "text-muted small mb-0", "Dashed white boundary marks the (1 - α) Wilks joint confidence region: ℓ(θ) ≥ ℓ(θ̂) - ½ χ²₂,₁₋α.")
      ),
      card(
        fill = FALSE, full_screen = TRUE,
        card_header("Interactive 3D Log-Likelihood Surface"),
        plotlyOutput("ll_surface_3d", height = "460px")
      )
    )
  ),
  
  # TAB 4: Inference & Diagnostics (Pure ggplot2, Spacious 2x2 Diagnostics)
  nav_panel(
    title = "4. Inference & Diagnostics",
    icon = icon("stethoscope"),
    layout_columns(
      col_widths = c(5, 7),
      fill = FALSE,
      card(
        fill = FALSE,
        card_header("Observed Fisher Information I(θ̂) = -H(θ̂) & Covariance I(θ̂)⁻¹"),
        tags$h6(class = "fw-semibold text-muted mb-2", "Observed Fisher Information Matrix I(θ̂)"),
        div(style = "overflow-x: auto;", tableOutput("fisher_table")),
        hr(class = "my-2"),
        tags$h6(class = "fw-semibold text-muted mb-2", "Asymptotic Covariance Matrix I(θ̂)⁻¹"),
        div(style = "overflow-x: auto;", tableOutput("cov_table"))
      ),
      card(
        fill = FALSE,
        card_header("Standard Errors, Wald (Symmetric) & Profile Likelihood CIs"),
        div(style = "overflow-x: auto;", tableOutput("ci_comparison_table")),
        p(
          class = "text-muted small mb-0",
          "Asymmetry Ratio = (Upper - MLE) / (MLE - Lower). Ratio = 1.0 indicates symmetry; ",
          "switch to Annual Maxima (smaller n) to clearly observe asymmetric parameter uncertainty."
        )
      )
    ),
    card(
      fill = FALSE, full_screen = TRUE,
      card_header("Profile Log-Likelihood Curves & Wilks' Chi-Square Thresholds"),
      plotOutput("profile_ci_plot", height = "340px")
    ),
    layout_columns(
      col_widths = c(6, 6),
      fill = FALSE,
      card(
        fill = FALSE, full_screen = TRUE,
        card_header("Fitted Density vs. Empirical Histogram"),
        plotOutput("diag_density_plot", height = "320px")
      ),
      card(
        fill = FALSE, full_screen = TRUE,
        card_header("Empirical vs. Theoretical CDF"),
        plotOutput("diag_cdf_plot", height = "320px")
      )
    ),
    layout_columns(
      col_widths = c(6, 6),
      fill = FALSE,
      card(
        fill = FALSE, full_screen = TRUE,
        card_header("Theoretical Q-Q Plot"),
        plotOutput("diag_qq_plot", height = "320px")
      ),
      card(
        fill = FALSE, full_screen = TRUE,
        card_header("Quantile Residuals (PIT / Normal Q-Scores)"),
        plotOutput("diag_resid_plot", height = "320px")
      )
    )
  )
)


# ------------------------------------------------------------------------------
# 4. SERVER LOGIC (Event-Gated Reactivity + Fast Vectorized Surface Grid)
# ------------------------------------------------------------------------------
server <- function(input, output, session) {
  
  raw_data <- reactive({
    withProgress(message = "Loading Vietnam climate dataset...", value = 0.3, {
      df <- load_climate_data()
      incProgress(0.7)
      df
    })
  })
  
  params <- eventReactive(input$run_btn, {
    req(input$var_select, input$dist_select, input$regime_select, input$conf_level)
    list(
      var_select    = input$var_select,
      dist_select   = input$dist_select,
      regime_select = input$regime_select,
      conf_level    = input$conf_level
    )
  }, ignoreNULL = FALSE)
  
  output$pending_run_note <- renderUI({
    cur <- params()
    changed <- !identical(input$var_select, cur$var_select) ||
      !identical(input$dist_select, cur$dist_select) ||
      !identical(input$regime_select, cur$regime_select) ||
      !isTRUE(all.equal(input$conf_level, cur$conf_level))
    if (changed) {
      div(
        class = "alert alert-warning py-2 px-2 small mb-2",
        icon("exclamation-triangle"),
        " Settings changed — click ", strong("Run Analysis"), " to update."
      )
    } else {
      NULL
    }
  })
  
  active_data <- reactive({
    p <- params()
    df <- raw_data()
    var <- p$var_select
    
    if (p$regime_select == "NE") {
      df <- df %>% filter(Season == "Northeast Monsoon (Nov-Mar)")
    } else if (p$regime_select == "SW") {
      df <- df %>% filter(Season == "Southwest Monsoon (May-Sep)")
    } else if (p$regime_select == "IM") {
      df <- df %>% filter(Season == "Inter-Monsoon (Apr & Oct)")
    } else if (p$regime_select == "ann_max") {
      df <- df %>%
        group_by(Year) %>%
        summarise(
          time      = time[which.max(.data[[var]])],
          Tair_C    = max(Tair_C, na.rm = TRUE),
          Wind_ms   = max(Wind_ms, na.rm = TRUE),
          Psurf_hPa = max(Psurf_hPa, na.rm = TRUE),
          Season    = factor("Annual Maxima"),
          .groups   = "drop"
        )
    }
    df
  })
  
  x_vec <- reactive({
    df <- active_data()
    x <- df[[params()$var_select]]
    x[is.finite(x)]
  })
  
  output$climatological_note <- renderUI({
    msg <- switch(
      input$var_select,
      "Wind_ms"   = "Climatological Justification: Near-surface wind speed is strictly positive and right-skewed. Weibull and Gamma capture tail wind gusts; compare against Normal.",
      "Tair_C"    = "Climatological Justification: Near-surface air temperature (°C) varies across monsoon cycles with mild skewness; compare Normal vs. Weibull/Gamma fits.",
      "Psurf_hPa" = "Climatological Justification: Synoptic surface air pressure fluctuates symmetrically around terrain-adjusted mean pressure, making Normal physically appropriate."
    )
    div(class = "alert alert-info small mb-2", icon("info-circle"), " ", msg)
  })
  
  mle_res <- reactive({
    p <- params()
    x <- x_vec()
    validate(
      need(length(x) > 10, "Insufficient valid observations (need > 10) for MLE fitting."),
      need(sd(x) > 0, "Selected sample has zero variance; MLE cannot be computed.")
    )
    if (p$dist_select %in% c("Weibull", "Gamma")) {
      validate(
        need(
          all(x > 0),
          paste0(
            p$dist_select,
            " distribution requires strictly positive data (x > 0). ",
            "Switch to Normal or choose a temporal regime without non-positive values."
          )
        )
      )
    }
    withProgress(message = "Computing MLE & profile CIs...", value = 0.4, {
      res <- fit_mle_model(x, dist = p$dist_select, conf_level = p$conf_level)
      incProgress(0.6)
      res
    })
  })
  
  # --- TAB 1: DATA EXPLORER OUTPUTS ---
  output$vb_n <- renderText({ format(length(x_vec()), big.mark = ",") })
  output$vb_mean <- renderText({
    x <- x_vec()
    req(length(x) > 0)
    sprintf("%.4f", mean(x))
  })
  output$vb_sd <- renderText({
    x <- x_vec()
    req(length(x) > 1)
    sprintf("%.4f", sd(x))
  })
  output$vb_skew <- renderText({
    x <- x_vec()
    req(length(x) > 2, sd(x) > 0)
    sprintf("%.4f", mean((x - mean(x))^3) / (sd(x)^3))
  })
  
  output$eda_ts_plot <- renderPlot({
    df <- active_data()
    var <- params()$var_select
    lbl <- get_var_label(var)
    validate(need(nrow(df) > 2, "Not enough observations to plot time series."))
    
    plot_df <- if (nrow(df) > 2500) df[round(seq(1, nrow(df), length.out = 2500)), ] else df
    lw <- stats::lowess(as.numeric(plot_df$time), plot_df[[var]], f = 0.15)
    trend_df <- data.frame(time = plot_df$time, trend = lw$y)
    
    ggplot(plot_df, aes(x = time, y = .data[[var]])) +
      geom_line(color = "#1B4F72", alpha = 0.65, linewidth = 0.45) +
      geom_line(data = trend_df, aes(x = time, y = trend), color = "#E74C3C", linewidth = 1.1) +
      labs(x = "Date", y = lbl, subtitle = "Blue: Observed | Red: LOWESS Trend") +
      theme_minimal(base_size = 12) +
      theme(plot.margin = margin(8, 12, 8, 8))
  })
  
  output$eda_hist_plot <- renderPlot({
    x <- x_vec()
    lbl <- get_var_label(params()$var_select)
    validate(need(length(x) > 1, "Not enough observations to plot histogram."))
    
    ggplot(data.frame(x = x), aes(x = x)) +
      geom_histogram(bins = 35, fill = "#2E86C1", color = "white", alpha = 0.85) +
      geom_vline(xintercept = mean(x), color = "#E74C3C", linetype = "dashed", linewidth = 0.9) +
      geom_vline(xintercept = median(x), color = "#1B4F72", linetype = "dotted", linewidth = 0.9) +
      labs(x = lbl, y = "Count", subtitle = "Red Dashed: Mean | Navy Dotted: Median") +
      theme_minimal(base_size = 12) +
      theme(plot.margin = margin(8, 12, 8, 8))
  })
  
  output$eda_season_plot <- renderPlot({
    df <- raw_data()
    sel <- params()
    var <- sel$var_select
    lbl <- get_var_label(var)
    
    active_season <- switch(
      sel$regime_select,
      "NE" = "Northeast Monsoon (Nov-Mar)",
      "SW" = "Southwest Monsoon (May-Sep)",
      "IM" = "Inter-Monsoon (Apr & Oct)",
      NULL
    )
    
    df_plot <- df %>%
      mutate(
        Highlight = if (is.null(active_season)) "All" else if_else(as.character(Season) == active_season, "Selected", "Other")
      )
    
    subtitle_txt <- if (is.null(active_season)) {
      "Comparison across all daily monsoon records (1950–2014)"
    } else {
      paste0("Highlighted: ", active_season)
    }
    
    p <- ggplot(df_plot, aes(x = Season, y = .data[[var]]))
    if (is.null(active_season)) {
      p <- p +
        geom_boxplot(aes(fill = Season), alpha = 0.85, outlier.alpha = 0.18, width = 0.55) +
        scale_fill_manual(values = c("#1B4F72", "#2E86C1", "#5DADE2"))
    } else {
      p <- p +
        geom_boxplot(aes(fill = Highlight, alpha = Highlight), outlier.alpha = 0.15, width = 0.55) +
        scale_fill_manual(values = c("Selected" = "#E74C3C", "Other" = "#BDC3C7")) +
        scale_alpha_manual(values = c("Selected" = 0.88, "Other" = 0.45))
    }
    
    p +
      labs(x = NULL, y = lbl, subtitle = subtitle_txt) +
      theme_minimal(base_size = 12) +
      theme(legend.position = "none", plot.margin = margin(8, 12, 8, 8))
  })
  
  # --- TAB 2: MLE ENGINE OUTPUTS ---
  output$vb_maxll <- renderText({ sprintf("%.2f", mle_res()$max_ll) })
  output$vb_ll_sub <- renderText({ sprintf("n = %s obs", format(mle_res()$n, big.mark = ",")) })
  output$vb_aic <- renderText({ sprintf("%.1f", mle_res()$aic) })
  output$vb_bic_sub <- renderText({ sprintf("BIC: %.1f", mle_res()$bic) })
  output$vb_conv_status <- renderText({ ifelse(mle_res()$convergence == 0, "Converged", "Check") })
  output$vb_conv_norm <- renderText({
    sc <- mle_res()$score
    norm_grad <- if (all(is.finite(sc))) sqrt(sum(sc^2)) else NA_real_
    if (is.finite(norm_grad)) sprintf("||∇ℓ|| = %.2e", norm_grad) else "||∇ℓ|| = NA"
  })
  
  output$mle_table <- renderTable({
    res <- mle_res()
    data.frame(
      Parameter = res$param_names,
      MLE = sprintf("%.6f", res$mle),
      `Asym. SE` = ifelse(is.finite(res$se), sprintf("%.6f", res$se), "NA"),
      `Score ∂ℓ/∂θ` = ifelse(is.finite(res$score), sprintf("%.3e", res$score), "NA"),
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, bordered = TRUE)
  
  output$math_formulas_ui <- renderUI({
    dist <- params()$dist_select
    if (dist == "Weibull") {
      tagList(
        p(strong("PDF: "), "f(x | k, λ) = (k/λ)(x/λ)^(k-1) exp(-(x/λ)^k),  x > 0"),
        p(strong("Log-Likelihood: "), "ℓ(k, λ) = n ln(k) - nk ln(λ) + (k-1)∑ln(xᵢ) - ∑(xᵢ/λ)^k"),
        p(strong("Conditional Scale Root: "), "λ̂(k) = [ (1/n) ∑ xᵢ^k ]^(1/k)  (computed via log-sum-exp for stability)")
      )
    } else if (dist == "Gamma") {
      tagList(
        p(strong("PDF: "), "f(x | α, β) = [β^α / Γ(α)] x^(α-1) exp(-βx),  x > 0"),
        p(strong("Log-Likelihood: "), "ℓ(α, β) = nα ln(β) - n ln Γ(α) + (α-1)∑ln(xᵢ) - β∑xᵢ"),
        p(strong("Conditional Rate Root: "), "β̂(α) = α / x̄")
      )
    } else {
      tagList(
        p(strong("PDF: "), "f(x | μ, σ) = (2πσ²)^(-1/2) exp(-(x-μ)² / (2σ²)),  x ∈ ℝ"),
        p(strong("Log-Likelihood: "), "ℓ(μ, σ) = -(n/2)ln(2π) - n ln(σ) - ∑(xᵢ-μ)² / (2σ²)"),
        p(strong("Analytical Roots: "), "μ̂ = x̄,   σ̂ = √[ (1/n) ∑(xᵢ - x̄)² ]")
      )
    }
  })
  
  output$score_root_plot <- renderPlot({
    res <- mle_res()
    x <- x_vec()
    dist <- res$dist
    se1 <- ifelse(is.finite(res$se[1]) && res$se[1] > 0, res$se[1], abs(res$mle[1]) * 0.05)
    se2 <- ifelse(is.finite(res$se[2]) && res$se[2] > 0, res$se[2], abs(res$mle[2]) * 0.05)
    
    p1_grid <- seq(res$mle[1] - 3 * se1, res$mle[1] + 3 * se1, length.out = 60)
    if (dist %in% c("Weibull", "Gamma")) p1_grid <- p1_grid[p1_grid > 0]
    s1_vals <- vapply(p1_grid, function(v) score_fn(c(v, res$mle[2]), x, dist)[1], numeric(1))
    
    p2_grid <- seq(res$mle[2] - 3 * se2, res$mle[2] + 3 * se2, length.out = 60)
    p2_grid <- p2_grid[p2_grid > 0]
    s2_vals <- vapply(p2_grid, function(v) score_fn(c(res$mle[1], v), x, dist)[2], numeric(1))
    
    df_all <- rbind(
      data.frame(Param_Value = p1_grid, Score = s1_vals, Component = res$param_names[1], MLE = res$mle[1]),
      data.frame(Param_Value = p2_grid, Score = s2_vals, Component = res$param_names[2], MLE = res$mle[2])
    )
    df_all <- df_all[is.finite(df_all$Score), , drop = FALSE]
    
    ggplot(df_all, aes(x = Param_Value, y = Score)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray45", linewidth = 0.7) +
      geom_line(color = "#2E86C1", linewidth = 1.1) +
      geom_vline(aes(xintercept = MLE), linetype = "dotted", color = "#E74C3C", linewidth = 0.9) +
      facet_wrap(~ Component, scales = "free") +
      scale_x_continuous(n.breaks = 5) +
      labs(
        x = "Parameter Value",
        y = "Score Function ∂ℓ/∂θ",
        subtitle = "Red Dotted: MLE Root where ∂ℓ/∂θ crosses 0"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        strip.text = element_text(face = "bold", size = 11),
        panel.spacing = unit(1.4, "lines"),
        plot.margin = margin(8, 12, 8, 8)
      )
  })
  
  # --- TAB 3: LIKELIHOOD SURFACES OUTPUTS ---
  surface_grid <- reactive({
    res <- mle_res()
    x <- x_vec()
    dist <- res$dist
    
    withProgress(message = "Computing likelihood surface grid...", value = 0.3, {
      se1 <- ifelse(is.finite(res$se[1]) && res$se[1] > 0, res$se[1], abs(res$mle[1]) * 0.05)
      se2 <- ifelse(is.finite(res$se[2]) && res$se[2] > 0, res$se[2], abs(res$mle[2]) * 0.05)
      
      p1_seq <- seq(res$mle[1] - 3.5 * se1, res$mle[1] + 3.5 * se1, length.out = 45)
      p2_seq <- seq(res$mle[2] - 3.5 * se2, res$mle[2] + 3.5 * se2, length.out = 45)
      
      if (dist %in% c("Weibull", "Gamma")) {
        p1_seq <- p1_seq[p1_seq > 0]
        p2_seq <- p2_seq[p2_seq > 0]
      } else if (dist == "Normal") {
        p2_seq <- p2_seq[p2_seq > 0]
      }
      
      z_mat <- compute_ll_grid(p1_seq, p2_seq, x, dist)
      incProgress(0.7)
      list(p1 = p1_seq, p2 = p2_seq, z = z_mat)
    })
  })
  
  output$ll_contour_plot <- renderPlotly({
    res <- mle_res()
    sg <- surface_grid()
    conf <- params()$conf_level
    ll_ci_level <- res$max_ll - 0.5 * qchisq(conf, df = 2)
    
    p <- plot_ly(
      x = sg$p1, y = sg$p2, z = t(sg$z),
      type = "contour",
      colorscale = "Viridis",
      contours = list(showlabels = TRUE, labelfont = list(size = 10, color = "white")),
      colorbar = list(title = list(text = "ℓ(θ)"))
    )
    
    cl_list <- tryCatch(
      grDevices::contourLines(x = sg$p1, y = sg$p2, z = sg$z, levels = ll_ci_level),
      error = function(e) list()
    )
    if (length(cl_list) > 0) {
      for (i in seq_along(cl_list)) {
        p <- p %>% add_trace(
          type = "scatter",
          mode = "lines",
          x = cl_list[[i]]$x,
          y = cl_list[[i]]$y,
          inherit = FALSE,
          line = list(color = "#FFFFFF", width = 2.6, dash = "dash"),
          name = sprintf("%.0f%% Conf. Region", conf * 100),
          showlegend = (i == 1),
          hoverinfo = "text",
          text = sprintf("%.0f%% Joint CR Boundary (ℓ = %.2f)", conf * 100, ll_ci_level)
        )
      }
    }
    
    p %>%
      add_trace(
        type = "scatter",
        mode = "markers",
        x = res$mle[1], y = res$mle[2],
        inherit = FALSE,
        marker = list(color = "#FF4136", size = 10, symbol = "x", line = list(color = "white", width = 1)),
        name = "MLE"
      ) %>%
      layout(
        xaxis = list(title = res$param_names[1]),
        yaxis = list(title = res$param_names[2]),
        margin = list(t = 58),
        legend = list(
          orientation = "h",
          x = 0, y = 1.14,
          bgcolor = "#2C3E50",
          bordercolor = "#1B2631",
          borderwidth = 1,
          font = list(color = "#FFFFFF", size = 11)
        )
      )
  })
  
  output$ll_surface_3d <- renderPlotly({
    res <- mle_res()
    sg <- surface_grid()
    
    plot_ly(
      x = sg$p1, y = sg$p2, z = t(sg$z),
      type = "surface",
      colorscale = "Viridis",
      colorbar = list(title = list(text = "ℓ(θ)"))
    ) %>%
      add_trace(
        type = "scatter3d",
        mode = "markers",
        x = res$mle[1], y = res$mle[2], z = res$max_ll,
        inherit = FALSE,
        marker = list(color = "#FF4136", size = 6),
        name = "Maximum ℓ"
      ) %>%
      layout(
        scene = list(
          xaxis = list(title = res$param_names[1]),
          yaxis = list(title = res$param_names[2]),
          zaxis = list(title = "Log-Likelihood ℓ")
        )
      )
  })
  
  # --- TAB 4: INFERENCE & DIAGNOSTICS OUTPUTS ---
  output$fisher_table <- renderTable({
    res <- mle_res()
    mat <- res$fisher_info
    df <- as.data.frame(apply(mat, c(1, 2), function(v) ifelse(is.finite(v), sprintf("%.4f", v), "NA")))
    colnames(df) <- res$param_names
    rownames(df) <- res$param_names
    df
  }, rownames = TRUE, bordered = TRUE, striped = TRUE)
  
  output$cov_table <- renderTable({
    res <- mle_res()
    mat <- res$cov_mat
    df <- as.data.frame(apply(mat, c(1, 2), function(v) ifelse(is.finite(v), sprintf("%.6e", v), "NA")))
    colnames(df) <- res$param_names
    rownames(df) <- res$param_names
    df
  }, rownames = TRUE, bordered = TRUE, striped = TRUE)
  
  output$ci_comparison_table <- renderTable({
    res <- mle_res()
    w_asym <- (res$wald_ci[, 2] - res$mle) / (res$mle - res$wald_ci[, 1])
    p_asym <- (res$prof_ci[, 2] - res$mle) / (res$mle - res$prof_ci[, 1])
    
    fmt_ci <- function(lo, hi) {
      ifelse(is.finite(lo) & is.finite(hi), sprintf("[%.5f, %.5f]", lo, hi), "[NA, NA]")
    }
    
    data.frame(
      Parameter = res$param_names,
      MLE = sprintf("%.5f", res$mle),
      `Asym. SE` = ifelse(is.finite(res$se), sprintf("%.5f", res$se), "NA"),
      `Wald CI` = fmt_ci(res$wald_ci[, 1], res$wald_ci[, 2]),
      `Wald Asym.` = ifelse(is.finite(w_asym), sprintf("%.3f", w_asym), "NA"),
      `Profile CI` = fmt_ci(res$prof_ci[, 1], res$prof_ci[, 2]),
      `Profile Asym.` = ifelse(is.finite(p_asym), sprintf("%.3f", p_asym), "NA"),
      check.names = FALSE
    )
  }, striped = TRUE, bordered = TRUE, hover = TRUE)
  
  output$profile_ci_plot <- renderPlot({
    res <- mle_res()
    c1 <- res$prof_curve_1 %>% mutate(
      Parameter = res$param_names[1],
      MLE = res$mle[1],
      P_Low = res$prof_ci[1, 1], P_High = res$prof_ci[1, 2],
      W_Low = res$wald_ci[1, 1], W_High = res$wald_ci[1, 2]
    )
    c2 <- res$prof_curve_2 %>% mutate(
      Parameter = res$param_names[2],
      MLE = res$mle[2],
      P_Low = res$prof_ci[2, 1], P_High = res$prof_ci[2, 2],
      W_Low = res$wald_ci[2, 1], W_High = res$wald_ci[2, 2]
    )
    df_p <- rbind(c1, c2)
    validate(need(nrow(df_p) > 2, "Profile log-likelihood curve could not be evaluated reliably."))
    
    ggplot(df_p, aes(x = param, y = prof_ll)) +
      geom_line(color = "#1B4F72", linewidth = 1.1) +
      geom_hline(yintercept = res$cutoff, linetype = "dashed", color = "#E74C3C", linewidth = 0.85) +
      geom_vline(aes(xintercept = P_Low),  color = "#27AE60", linetype = "solid",  linewidth = 0.9, na.rm = TRUE) +
      geom_vline(aes(xintercept = P_High), color = "#27AE60", linetype = "solid",  linewidth = 0.9, na.rm = TRUE) +
      geom_vline(aes(xintercept = W_Low),  color = "#F39C12", linetype = "dotted", linewidth = 0.95, na.rm = TRUE) +
      geom_vline(aes(xintercept = W_High), color = "#F39C12", linetype = "dotted", linewidth = 0.95, na.rm = TRUE) +
      facet_wrap(~ Parameter, scales = "free") +
      scale_x_continuous(n.breaks = 5) +
      labs(
        x = "Parameter Value",
        y = "Profile Log-Likelihood ℓₚ(θ)",
        subtitle = "Red Dashed: Wilks Cutoff | Green Solid: Profile CI | Orange Dotted: Wald CI"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        strip.text = element_text(face = "bold", size = 11),
        panel.spacing = unit(1.4, "lines"),
        plot.margin = margin(8, 12, 8, 8)
      )
  })
  
  dist_funs <- reactive({
    res <- mle_res()
    p1 <- res$mle[1]; p2 <- res$mle[2]
    if (res$dist == "Weibull") {
      list(
        pdf = function(z) dweibull(z, shape = p1, scale = p2),
        cdf = function(z) pweibull(z, shape = p1, scale = p2),
        qtf = function(p) qweibull(p, shape = p1, scale = p2)
      )
    } else if (res$dist == "Gamma") {
      list(
        pdf = function(z) dgamma(z, shape = p1, rate = p2),
        cdf = function(z) pgamma(z, shape = p1, rate = p2),
        qtf = function(p) qgamma(p, shape = p1, rate = p2)
      )
    } else {
      list(
        pdf = function(z) dnorm(z, mean = p1, sd = p2),
        cdf = function(z) pnorm(z, mean = p1, sd = p2),
        qtf = function(p) qnorm(p, mean = p1, sd = p2)
      )
    }
  })
  
  output$diag_density_plot <- renderPlot({
    x <- x_vec()
    dfuns <- dist_funs()
    lbl <- get_var_label(params()$var_select)
    grid_x <- seq(min(x), max(x), length.out = 250)
    df_dens <- data.frame(x = grid_x, y = dfuns$pdf(grid_x))
    
    ggplot(data.frame(x = x), aes(x = x)) +
      geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "#AED6F1", color = "white") +
      geom_line(data = df_dens, aes(x = x, y = y), color = "#C0392B", linewidth = 1.2) +
      labs(x = lbl, y = "Density", subtitle = paste("Red Curve: Fitted", params()$dist_select, "PDF")) +
      theme_minimal(base_size = 11.5) +
      theme(plot.margin = margin(8, 12, 8, 8))
  })
  
  output$diag_cdf_plot <- renderPlot({
    x <- sort(x_vec())
    dfuns <- dist_funs()
    lbl <- get_var_label(params()$var_select)
    idx <- if (length(x) > 2000) round(seq(1, length(x), length.out = 2000)) else seq_along(x)
    x_sub <- x[idx]
    ecdf_vals <- idx / length(x)
    tcdf_vals <- dfuns$cdf(x_sub)
    
    df_cdf <- rbind(
      data.frame(x = x_sub, CDF = ecdf_vals, Type = "Empirical CDF"),
      data.frame(x = x_sub, CDF = tcdf_vals, Type = "Fitted MLE CDF")
    )
    
    ggplot(df_cdf, aes(x = x, y = CDF, color = Type, linetype = Type)) +
      geom_line(linewidth = 1.05) +
      scale_color_manual(values = c("Empirical CDF" = "#1B4F72", "Fitted MLE CDF" = "#E74C3C")) +
      labs(x = lbl, y = "Cumulative Probability") +
      theme_minimal(base_size = 11.5) +
      theme(
        legend.position = "bottom",
        legend.title = element_blank(),
        plot.margin = margin(8, 12, 8, 8)
      )
  })
  
  output$diag_qq_plot <- renderPlot({
    x <- sort(x_vec())
    dfuns <- dist_funs()
    n <- length(x)
    idx <- if (n > 2000) round(seq(1, n, length.out = 2000)) else seq_len(n)
    probs <- (idx - 0.5) / n
    theo_q <- dfuns$qtf(probs)
    emp_q  <- x[idx]
    
    df_qq <- data.frame(Theoretical = theo_q, Empirical = emp_q)
    ggplot(df_qq, aes(x = Theoretical, y = Empirical)) +
      geom_point(color = "#2E86C1", alpha = 0.5, size = 1.5) +
      geom_abline(slope = 1, intercept = 0, color = "#E74C3C", linetype = "dashed", linewidth = 1) +
      labs(
        x = "Theoretical Quantiles",
        y = "Empirical Quantiles",
        subtitle = "Points along the 45° dashed line indicate good fit"
      ) +
      theme_minimal(base_size = 11.5) +
      theme(plot.margin = margin(8, 12, 8, 8))
  })
  
  output$diag_resid_plot <- renderPlot({
    x <- x_vec()
    dfuns <- dist_funs()
    u <- pmin(pmax(dfuns$cdf(x), 1e-12), 1 - 1e-12)
    q_resid <- qnorm(u)
    
    idx <- if (length(q_resid) > 3000) round(seq(1, length(q_resid), length.out = 3000)) else seq_along(q_resid)
    df_res <- data.frame(Index = idx, Residual = q_resid[idx])
    
    ggplot(df_res, aes(x = Index, y = Residual)) +
      geom_point(alpha = 0.35, color = "#1B4F72", size = 1.2) +
      geom_hline(yintercept = 0, linetype = "solid", color = "gray25", linewidth = 0.65) +
      geom_hline(yintercept = c(-1.96, 1.96), linetype = "dashed", color = "#E74C3C", linewidth = 0.75) +
      labs(
        x = "Observation Index",
        y = "Normal Quantile Residual",
        subtitle = "Well-specified models lie mostly within ±1.96 (≈95%)"
      ) +
      theme_minimal(base_size = 11.5) +
      theme(plot.margin = margin(8, 12, 8, 8))
  })
}

# Run Application
shinyApp(ui = ui, server = server)