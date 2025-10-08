
# revised/helpers.R
suppressPackageStartupMessages({
  library(tidyverse)
  library(zoo)
})

# ---- I/O ----
read_hmd_period_1x1 <- function(path, country, year0 = 1900){
  raw <- readLines(path, warn = FALSE)
  hdr_idx <- which(grepl("^\\s*Year\\s+Age\\s+mx\\s+qx", raw))[1]
  if(is.na(hdr_idx)) stop("Header line not found in ", path)
  txt <- raw[(hdr_idx):length(raw)]
  con <- textConnection(txt); on.exit(close(con), add = TRUE)
  df <- read.table(con, header = TRUE, stringsAsFactors = FALSE) %>% filter(Year>=year0)
  df$Age <- as.numeric(gsub("\\+", "", df$Age))  # Convert to numeric after cleaning
  df <- as_tibble(df) |>
    mutate(Country = country, Sex = "Female") |>
    # FIX: Explicitly call the select function from the dplyr package
    dplyr::select(Country, Sex, Year, Age, mx, qx, ax, lx, dx, Lx, Tx, ex)
  
  # Validate numeric columns
  if (anyNA(df$Age)) {
    warning("NA values found in Age for ", path)
  }
  if (!all(is.numeric(df$Age))) {
    warning("Non-numeric values in Age for ", path)
  }
  if (anyNA(df$lx)) {
    warning("NA values found in lx for ", path)
  }
  df
}

# ---- characteristic ages ----
median_age_from_lt <- function(df_year){
  df_year <- arrange(df_year, Age)
  l0 <- df_year$lx[df_year$Age == 0][1]
  
  # Check if l0 is valid
  if (is.na(l0) || !is.numeric(l0)) {
    warning("Invalid or missing lx at Age 0 in year ", df_year$Year[1])
    return(NA_real_)
  }
  
  target <- 0.5 * l0
  idx <- which(df_year$lx <= target)[1]
  
  # Check if idx is valid
  if (is.na(idx) || idx == 1) {
    warning("No valid lx values found below target in year ", df_year$Year[1])
    return(NA_real_)
  }
  
  x0 <- df_year$Age[idx-1]
  x1 <- df_year$Age[idx]
  l0v <- df_year$lx[idx-1]
  l1v <- df_year$lx[idx]
  
  # Check if all values are numeric and valid
  if (!all(is.numeric(c(x0, x1, l0v, l1v))) || any(is.na(c(x0, x1, l0v, l1v)))) {
    warning("Non-numeric or NA values in Age or lx for year ", df_year$Year[1])
    return(NA_real_)
  }
  
  # Check for zero denominator
  if (l0v - l1v == 0) {
    warning("Zero denominator in interpolation for year ", df_year$Year[1])
    return(as.numeric(x1))
  }
  
  x <- x0 + (l0v - target) / (l0v - l1v)
  as.numeric(x)
}

# ---- characteristic ages ----
modal_age_from_lt <- function(df_year, country = "unknown", adult_min = 50, window = 7){
  d <- df_year |> filter(Age >= adult_min) |> arrange(Age)
  if(nrow(d) < window) {
    warning("Insufficient data (fewer than ", window, " ages) for year ", d$Year[1], 
            " in country ", country)
    return(NA_real_)
  }
  
  if (!all(is.numeric(d$Age)) || any(is.na(d$Age))) {
    warning("Non-numeric or NA values in Age for year ", d$Year[1], 
            " in country ", country)
    return(NA_real_)
  }
  if (!all(is.numeric(d$dx)) || any(is.na(d$dx))) {
    warning("Non-numeric or NA values in dx for year ", d$Year[1], 
            " in country ", country)
    return(NA_real_)
  }
  
  d$dx_smoothed <- zoo::rollmean(d$dx, k = 3, fill = NA, align = "center")
  d$dx_smoothed[is.na(d$dx_smoothed)] <- d$dx[is.na(d$dx_smoothed)]
  
  k <- which.max(d$dx_smoothed)
  if(is.na(k) || k <= floor(window/2) || k > (nrow(d) - floor(window/2))) {
    warning("Invalid mode index for year ", d$Year[1], " in country ", country)
    return(d$Age[k])
  }
  
  half_window <- floor(window/2)
  idx <- seq(max(1, k - half_window), min(nrow(d), k + half_window))
  x <- d$Age[idx]
  y <- d$dx_smoothed[idx]
  
  # --- FIX: Center ages to improve numerical stability ---
  x_mean <- mean(x)
  x_centered <- x - x_mean
  X <- cbind(x_centered^2, x_centered, 1) # Use centered values
  
  XtX <- t(X) %*% X
  cond_number <- kappa(XtX, exact = TRUE)
  if(is.infinite(cond_number) || cond_number > 1e14) {
    weights <- d$dx_smoothed[idx] / sum(d$dx_smoothed[idx])
    xm <- sum(d$Age[idx] * weights)
    warning("Singular matrix (condition number: ", format(cond_number, digits = 3), 
            ") in quadratic fit for year ", d$Year[1], 
            " in country ", country, 
            "; using weighted average: ", round(xm, 2))
    return(as.numeric(xm))
  }
  
  coef <- try(as.numeric(solve(XtX, t(X)%*%y)), silent = TRUE)
  if(inherits(coef, "try-error")) {
    weights <- d$dx_smoothed[idx] / sum(d$dx_smoothed[idx])
    xm <- sum(d$Age[idx] * weights)
    warning("Failed to solve quadratic system for year ", d$Year[1], 
            " in country ", country, 
            "; using weighted average: ", round(xm, 2))
    return(as.numeric(xm))
  }
  
  a <- coef[1]; b <- coef[2]
  if(a >= 0) {
    warning("Non-negative quadratic coefficient for year ", d$Year[1], 
            " in country ", country, 
            "; returning raw mode")
    return(d$Age[k])
  }
  
  # --- FIX: Calculate vertex on centered scale and convert back ---
  xm_centered <- -b/(2*a)
  xm <- xm_centered + x_mean # Convert back to original age scale
  
  if(xm < min(x) || xm > max(x)) {
    warning("Modal age ", round(xm, 2), " outside age range for year ", d$Year[1], 
            " in country ", country, 
            "; returning raw mode")
    return(d$Age[k])
  }
  
  as.numeric(xm)
}


# ---- interpolation utility ----
interp_at_age <- function(x_vec, y_vec, age){
  # If vector of ages, recurse per element
  if (length(age) > 1L) {
    return(vapply(age, function(a) interp_at_age(x_vec, y_vec, a), numeric(1)))
  }
  if (is.na(age)) return(NA_real_)
  x_vec <- suppressWarnings(as.numeric(x_vec))
  y_vec <- suppressWarnings(as.numeric(y_vec))
  if (any(!is.finite(x_vec)) || any(!is.finite(y_vec))) return(NA_real_)
  x0 <- floor(age); x1 <- ceiling(age)
  if (x0 == x1) {
    idx <- which(x_vec == x0)
    return(if (length(idx)) y_vec[idx[1]] else NA_real_)
  } else {
    i0 <- which(x_vec == x0); i1 <- which(x_vec == x1)
    if (length(i0) && length(i1)) {
      y0 <- y_vec[i0[1]]; y1 <- y_vec[i1[1]]; w <- age - x0
      return((1 - w) * y0 + w * y1)
    } else return(NA_real_)
  }
}

# ---- e(A,t), derivatives, decomposition ----
compute_A_series <- function(df, country = "unknown"){
  years <- sort(unique(df$Year))
  map_dfr(years, function(yr){
    # The select call that caused the error is removed from this line
    d <- df |> filter(Year == yr) |> arrange(Age)
    e0 <- d$ex[d$Age == 0][1]
    Med <- median_age_from_lt(d)
    # Pass the country name down for better warnings
    M <- modal_age_from_lt(d, country = country)
    tibble(Year = yr, e0 = as.numeric(e0), Med = Med, M = M)
  })
}

compute_eA_series <- function(df, A_tbl){
  df <- arrange(df, Year, Age)
  A_long <- A_tbl |>
    pivot_longer(cols = c(e0, Med, M), names_to = "A_type", values_to = "A_value")
  A_long |>
    rowwise() |>
    mutate(
      eA = { d <- df[df$Year == Year, ]; interp_at_age(d$Age, d$ex, A_value) },
      muA = { d <- df[df$Year == Year, ]; interp_at_age(d$Age, d$mx, A_value) }
    ) |>
    ungroup()
}

local_linear_derivative <- function(y, x, window = 11){
  n <- length(y); res <- rep(NA_real_, n); half <- floor(window/2)
  for(i in 1:n){
    lo <- max(1, i - half); hi <- min(n, i + half)
    if(hi - lo + 1 >= 5){
      xs <- x[lo:hi]; ys <- y[lo:hi]
      fit <- try(lm(ys ~ xs), silent = TRUE)
      if(!inherits(fit, "try-error")) res[i] <- coef(fit)[2]
    }
  }
  res
}

# In helpers.R, replace the old function with this one.

compute_derivatives_and_decomp <- function(eA_df){
  # The incoming data 'eA_df' is already a single group, sorted by Year.
  # We can directly calculate the new columns without re-grouping or re-arranging.
  eA_df |>
    mutate(
      deA_dt = local_linear_derivative(eA, Year, window = 11),
      dA_dt  = local_linear_derivative(A_value, Year, window = 11),
      compression = (muA * eA - 1) * dA_dt,
      direct      = deA_dt - compression
    )
}

pool_cross_country <- function(df){
  df |> group_by(A_type, Year) |>
    summarise(
      median_eA = median(eA, na.rm=TRUE),
      q25_eA = quantile(eA, 0.25, na.rm=TRUE),
      q75_eA = quantile(eA, 0.75, na.rm=TRUE),
      median_direct = median(direct, na.rm=TRUE),
      q25_direct = quantile(direct, 0.25, na.rm=TRUE),
      q75_direct = quantile(direct, 0.75, na.rm=TRUE),
      median_compression = median(compression, na.rm=TRUE),
      q25_compression = quantile(compression, 0.25, na.rm=TRUE),
      q75_compression = quantile(compression, 0.75, na.rm=TRUE),
      .groups="drop"
    )
}

# ---- moving-block bootstrap over years within country ----
moving_block_indices <- function(n, block_len){
  if(n <= block_len) return(seq_len(n))
  starts <- sample(1:(n - block_len + 1), size = ceiling(n / block_len), replace = TRUE)
  idx <- unlist(lapply(starts, function(s) seq.int(s, s + block_len - 1)))
  idx[1:n]
}

compute_boot_ci <- function(pool, value_col, n_rep = 300, block_len = 5, seed = 123){
  set.seed(seed)
  # Ensure per-country series are complete by A_type
  pool <- pool |> arrange(Country, A_type, Year)
  years <- sort(unique(pool$Year))
  reps <- vector("list", n_rep)
  for(r in seq_len(n_rep)){
    boot_country <- pool |>
      group_by(Country, A_type) |>
      group_modify(~{
        d <- arrange(.x, Year)
        n <- nrow(d); if(n < 8) return(d)
        idx <- moving_block_indices(n, block_len)
        d[[value_col]] <- d[[value_col]][idx]
        d
      }) |>
      ungroup()
    agg_r <- boot_country |>
      group_by(A_type, Year) |>
      summarise(med = median(.data[[value_col]], na.rm=TRUE), .groups="drop")
    agg_r$rep <- r
    reps[[r]] <- agg_r
  }
  res_all <- bind_rows(reps)
  ci <- res_all |>
    group_by(A_type, Year) |>
    summarise(ci_low = quantile(med, 0.025, na.rm=TRUE),
              ci_high = quantile(med, 0.975, na.rm=TRUE),
              .groups="drop")
  ci
}

# ---- life-table rebuild utilities for sensitivity ----
# ---- life-table rebuild from mx (no reliance on lx in input) ----
qx_from_mx <- function(mx, ax){
  mx / (1 + (1 - ax) * mx)
}

rebuild_lt_from_mx <- function(df_year, mx_mod = NULL){
  # df_year must have at least columns: Age, mx, ax
  d <- dplyr::arrange(df_year, Age)
  ages <- as.numeric(d$Age)
  mx   <- as.numeric(d$mx)
  ax   <- d$ax
  if (is.null(ax) || any(is.na(ax))) {
    ax <- ifelse(ages == 0, 0.1, 0.5)
  }
  if (!is.null(mx_mod)) {
    mx <- mx_mod(ages, mx)
  }
  
  qx <- qx_from_mx(mx, ax)
  
  # initial l0: use df_year$lx at age 0 if present; otherwise default to 100000
  l0 <- NA_real_
  if ("lx" %in% names(d)) {
    l0 <- d$lx[d$Age == 0][1]
  }
  if (length(l0) == 0L || is.na(l0) || !is.finite(l0) || l0 <= 0) l0 <- 100000
  
  n <- length(ages)
  lx <- dx <- Lx <- Tx <- ex <- rep(NA_real_, n)
  lx[1] <- l0
  
  # closed intervals
  for (i in 1:(n-1)) {
    dx[i] <- lx[i] * qx[i]
    lx[i+1] <- lx[i] - dx[i]
    Lx[i] <- lx[i] - (1 - ax[i]) * dx[i]
  }
  
  # open interval at last age
  dx[n] <- lx[n]
  Lx[n] <- ifelse(mx[n] > 0, lx[n] / mx[n], lx[n])
  
  # Tx and ex
  Tx[n] <- Lx[n]
  for (i in (n-1):1) {
    Tx[i] <- Tx[i+1] + Lx[i]
  }
  ex <- ifelse(lx > 0, Tx / lx, 0)
  
  tibble::tibble(Age = ages, mx = mx, qx = qx, ax = ax, lx = lx, dx = dx, Lx = Lx, Tx = Tx, ex = ex)
}

# ---- high-age extrapolation (Kannisto with Gompertz fallback) ----
fit_high_age_model <- function(df_year, start_age = 80){
  d <- df_year %>% dplyr::filter(Age >= start_age, mx > 0)
  if (nrow(d) < 5) {
    fit <- lm(log(mx) ~ Age, data = df_year %>% dplyr::filter(Age >= start_age, mx > 0))
    return(list(type = "gompertz", coef = coef(fit)))
  }
  p <- pmin(d$mx, 0.999); p <- pmax(p, 1e-6)
  y <- qlogis(p)
  fit <- try(lm(y ~ Age, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) {
    fit <- lm(log(mx) ~ Age, data = df_year %>% dplyr::filter(Age >= start_age, mx > 0))
    return(list(type = "gompertz", coef = coef(fit)))
  } else {
    return(list(type = "kannisto", coef = coef(fit)))
  }
}

predict_mx_high <- function(x, model){
  if (model$type == "kannisto") {
    eta <- model$coef[1] + model$coef[2] * x
    plogis(eta)
  } else {
    exp(model$coef[1] + model$coef[2] * x)
  }
}

extend_to_omega <- function(df_year, omega = 130, start_age = 80){
  d <- dplyr::arrange(df_year, Age)
  ages <- seq(min(d$Age), omega, by = 1)
  model <- fit_high_age_model(d, start_age = start_age)
  
  mx_ext <- vapply(ages, function(x){
    if (x <= max(d$Age)) d$mx[d$Age == x][1] else predict_mx_high(x, model)
  }, numeric(1))
  
  ax <- ifelse(ages == 0, 0.1, 0.5)
  
  df_new <- tibble::tibble(Age = ages, mx = mx_ext, ax = ax)
  rebuild_lt_from_mx(df_new, mx_mod = NULL)
}

