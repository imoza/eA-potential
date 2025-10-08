
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(readr)
})

# 2. Source the helper functions
# This file contains the custom functions we've corrected.
source("helpers.R")

# ---- Configuration ----

# 3. Define the base data directory and country code mappings
# This structure makes it easy to add or remove countries.
data_dir <- "./HMD"
country_codes <- c(
  Italy = "ITA",
  Japan = "JPN",
  Norway = "NOR",
  Sweden = "SWE",
  France = "FRACNP",
  Denmark = "DNK",
  Spain = "ESP",
  Switzerland = "CHE",
  Netherlands = "NLD",
  "England & Wales" = "GBRCENW" 
)

# 4. Programmatically construct the full file paths and country names
countries <- names(country_codes)
input_files <- file.path(data_dir, country_codes, "STATS", "fltper_1x1.txt")

# ---- Read and Assemble Data ----

# 5. Read all data files into a list of data frames
# 'purrr::map2' iterates over file paths and country names together,
# calling our read function for each pair.
lt_list <- purrr::map2(input_files, countries, ~ read_hmd_period_1x1(.x, .y))

# 6. Combine the list of data frames into a single master data frame
lt_all <- dplyr::bind_rows(lt_list)

# helper: choose regime years by e0 bands
pick_regime_years <- function(df_country){
  e0_series <- df_country %>%
    dplyr::filter(Age == 0) %>%
    dplyr::select(Year, e0 = ex) %>%
    dplyr::arrange(Year)
  
  hist_rows <- dplyr::filter(e0_series, dplyr::between(e0, 65, 75))
  cont_rows <- dplyr::filter(e0_series, dplyr::between(e0, 80, 87))
  
  yr_hist <- if (nrow(hist_rows) > 0) min(hist_rows$Year) else min(e0_series$Year, na.rm = TRUE)
  yr_cont <- if (nrow(cont_rows) > 0) max(cont_rows$Year) else max(e0_series$Year, na.rm = TRUE)
  
  tibble::tibble(hist = yr_hist, cont = yr_cont)
}


compute_A_values <- function(df_year){
  e0 <- df_year$ex[df_year$Age == 0][1]
  Med <- median_age_from_lt(df_year)
  M <- modal_age_from_lt(df_year)
  tibble(A_type = c("e0","Med","M"), A_value = c(e0, Med, M))
}

eA_at_A <- function(df_year, A_tbl){
  A_tbl %>% rowwise() %>% mutate(eA = interp_at_age(df_year$Age, df_year$ex, A_value)) %>% ungroup()
}

# ---- Appendix B: mu(x>100) perturbations ----
compute_perturb_changes <- function(df_year, cutoff = 105){
  # Defensive checks
  req <- c("Age","mx","ax","lx","dx","Lx","Tx","ex")
  if (is.null(df_year) || !is.data.frame(df_year) || nrow(df_year) == 0L ||
      !all(req %in% names(df_year))) {
    return(tibble::tibble(A_type = character(), pct = double(), scenario = character()))
  }
  
  df_year <- dplyr::arrange(df_year, Age)
  
  # Compute A values and baseline e(A)
  A_tbl   <- compute_A_values(df_year)
  if (nrow(A_tbl) == 0L || any(!is.finite(A_tbl$A_value))) {
    return(tibble::tibble(A_type = character(), pct = double(), scenario = character()))
  }
  base_eA <- eA_at_A(df_year, A_tbl)
  
  # (1) Halve μ above cutoff
  df_half <- rebuild_lt_from_mx(
    df_year,
    mx_mod = function(age, mx){ ifelse(age > cutoff, 0.5 * mx, mx) }
  )
  eA_half <- eA_at_A(df_half, A_tbl) %>%
    dplyr::mutate(pct = 100 * (eA - base_eA$eA) / base_eA$eA,
                  scenario = "halve μ(x>100)")
  
  # (2) Plateau: freeze μ at μ(cutoff) for all ages > cutoff
  mx_cut <- df_year$mx[df_year$Age == cutoff][1]
  if (!is.finite(mx_cut)) {
    # fallback to the first available age ≥ cutoff
    idx <- which(df_year$Age >= cutoff)[1]
    mx_cut <- df_year$mx[idx]
  }
  df_plat <- rebuild_lt_from_mx(
    df_year,
    mx_mod = function(age, mx){ ifelse(age > cutoff, mx_cut, mx) }
  )
  eA_plat <- eA_at_A(df_plat, A_tbl) %>%
    dplyr::mutate(pct = 100 * (eA - base_eA$eA) / base_eA$eA,
                  scenario = paste0("plateau μ(x>100) = μ(", cutoff, ")"))
  
  dplyr::bind_rows(eA_half, eA_plat) %>%
    dplyr::select(A_type, pct, scenario)
}


# In run_appendix_sensitivity.R
sens_B_data <- lt_all %>%
  dplyr::group_by(Country) %>%
  dplyr::group_map(function(.x, .y) {  # Use an explicit function to access .y
    dfc <- .x
    yrs <- pick_regime_years(dfc)
    
    # build 2-row tibble with list-column df (each a filtered tibble)
    regimes <- dplyr::bind_rows(
      tibble::tibble(
        Regime = "Historical",
        Year   = yrs$hist,
        df     = list(dplyr::filter(dfc, Year == yrs$hist))
      ),
      tibble::tibble(
        Regime = "Contemporary",
        Year   = yrs$cont,
        df     = list(dplyr::filter(dfc, Year == yrs$cont))
      )
    )
    
    # compute sensitivity for each df (list-column) safely
    regimes %>%
      dplyr::mutate(res = purrr::map(df, compute_perturb_changes)) %>%
      dplyr::select(-df) %>%
      tidyr::unnest(res) %>%
      dplyr::mutate(Country = .y$Country) # FIX: Get the country name from .y
  }) %>%
  dplyr::bind_rows()



# Plot B1/B2 combined
figB <- ggplot(sens_B_data, aes(A_type, pct, fill = scenario)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_col(position = position_dodge(width = 0.7)) +
  facet_grid(Regime ~ Country) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  labs(x = "A", y = "Percent change in e(A)")+
       # title = "Sensitivity of e(A) to tail perturbations above age 105",
  theme_minimal(base_size = 11)

ggsave("Appendix_Figure_B1_B2_mu105_sensitivity.png", figB, width = 9, height = 6, dpi = 300)

# ---- Appendix B3: analytical sensitivity kernel (one country-year, contemporary) ----
# Pick the country with latest year overall
latest <- lt_all %>% group_by(Country) %>% summarise(Year = max(Year)) %>% slice_max(Year, n = 1)
df_y <- lt_all %>% filter(Country == latest$Country[1], Year == latest$Year[1]) %>% arrange(Age)
A_tbl <- compute_A_values(df_y)


interp_at_age_vec <- function(x_vec, y_vec, ages){
  vapply(ages, function(a) interp_at_age(x_vec, y_vec, a), numeric(1))
}

# --- Replace kernel_df construction with ---
kernel_df <- dplyr::bind_rows(lapply(1:nrow(A_tbl), function(i){
  Atype <- A_tbl$A_type[i]; A <- A_tbl$A_value[i]
  
  lA <- interp_at_age(df_y$Age, df_y$lx, A)
  if (!is.finite(lA) || lA <= 0) {
    return(tibble::tibble(A_type = character(), y = numeric(), sens = numeric()))
  }
  
  ages_y <- df_y$Age[df_y$Age >= floor(A)]
  lx_y   <- interp_at_age_vec(df_y$Age, df_y$lx, ages_y)
  idx    <- match(ages_y, df_y$Age)
  e_y    <- df_y$ex[idx]
  
  tibble::tibble(
    A_type = Atype,
    y      = ages_y,
    sens   = (lx_y / lA) * e_y
  )
}))

figB3 <- ggplot(kernel_df, aes(y, sens)) +
  geom_line() +
  facet_wrap(~A_type, ncol = 1, scales = "free_y") +
  labs(x = "Age y ≥ A", y = expression(paste("Sensitivity  ", delta,"e(A)/", delta,"μ(y) ≈ - s(y-A) e(y)")))+
       # title = paste0("Analytical sensitivity kernel: ", latest$Country[1], " (Year ", latest$Year[1], ")"),
  theme_minimal(base_size = 12)

ggsave("Appendix_Figure_B3_kernel.png", figB3, width = 7, height = 6, dpi = 300)

# ---- Appendix C1: omega sweep with Kannisto/Gompertz tail ----
omega_values <- seq(110, 160, by = 5)

omega_data <- lt_all %>%
  dplyr::group_by(Country) %>%
  dplyr::group_map(~{
    dfc <- .x
    # Capture the country key as a scalar (do not depend on dfc$Country inside mutate)
    ctry <- dplyr::first(.y$Country)
    
    # Select a contemporary year (Age==0 row must exist)
    if (!any(dfc$Age == 0 & is.finite(dfc$Year))) {
      return(tibble::tibble())  # nothing for this country
    }
    yr <- dfc %>%
      dplyr::filter(Age == 0, is.finite(Year)) %>%
      dplyr::summarise(Year = max(Year, na.rm = TRUE)) %>%
      dplyr::pull(Year)
    
    # Build the life table for that year
    d0 <- dfc %>% dplyr::filter(Year == yr) %>% dplyr::arrange(Age)
    if (nrow(d0) == 0L) {
      return(tibble::tibble())
    }
    
    # Characteristic ages and baseline (omega = max age)
    A_tbl <- compute_A_values(d0)
    if (nrow(A_tbl) == 0L) {
      return(tibble::tibble())
    }
    
    baseline <- extend_to_omega(d0, omega = max(d0$Age, na.rm = TRUE))
    base_eA  <- eA_at_A(baseline, A_tbl)
    
    # Sweep omega and compute e(A)
    out <- purrr::map_dfr(omega_values, function(om){
      lt_om <- extend_to_omega(d0, omega = om)
      eA_om <- eA_at_A(lt_om, A_tbl)
      tibble::tibble(omega = om, A_type = A_tbl$A_type, eA = eA_om$eA)
    }) %>%
      dplyr::group_by(A_type) %>%
      dplyr::mutate(pct = 100 * (eA - dplyr::first(eA)) / dplyr::first(eA)) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(Country = ctry)
    
    out
  }) %>%
  dplyr::bind_rows()


figC1 <- ggplot(omega_data, aes(omega, pct, colour = Country)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_line() +
  facet_wrap(~A_type, ncol = 1, scales = "free_y") +
  labs(x = expression(omega), y = "Percent change in e(A) vs baseline")+
       # title = "Sensitivity of e(A) to the open-age bound ω (with Kannisto/Gompertz tail)",
  theme_minimal(base_size = 12)

ggsave("Appendix_Figure_C1_omega_sweep.png", figC1, width = 7, height = 6, dpi = 300)

# ---- Appendix C2: raw vs smoothed high-age hazards ----
raw_vs_smooth <- lt_all %>%
  dplyr::group_by(Country) %>%
  dplyr::group_map(~{
    dfc <- .x
    ctry <- dplyr::first(.y$Country)   # <-- grab the group key (scalar)
    
    # Contemporary year (ensure Age==0 exists & Year is finite)
    if (!any(dfc$Age == 0 & is.finite(dfc$Year))) {
      return(tibble::tibble())  # skip this country if no valid year
    }
    yr <- dfc %>%
      dplyr::filter(Age == 0, is.finite(Year)) %>%
      dplyr::summarise(Year = max(Year, na.rm = TRUE)) %>%
      dplyr::pull(Year)
    
    # Assemble life table for that year
    d0 <- dfc %>% dplyr::filter(Year == yr) %>% dplyr::arrange(Age)
    if (nrow(d0) == 0L) {
      return(tibble::tibble())
    }
    
    # Characteristic ages (A) for that year (e0, Med, M)
    A_tbl <- compute_A_values(d0)
    if (nrow(A_tbl) == 0L) {
      return(tibble::tibble())
    }
    
    # RAW: rebuild from d0 (Age, mx, ax); rebuild_lt_from_mx constructs lx, Lx, Tx, ex
    lt_raw <- rebuild_lt_from_mx(d0, mx_mod = NULL)
    eA_raw <- eA_at_A(lt_raw, A_tbl)
    
    # SMOOTHED: fit high-age model ≥ 80 and replace mx there
    model <- fit_high_age_model(d0, start_age = 80)
    d_smooth <- d0
    d_smooth$mx[d_smooth$Age >= 80] <- predict_mx_high(d_smooth$Age[d_smooth$Age >= 80], model)
    lt_smooth <- rebuild_lt_from_mx(d_smooth, mx_mod = NULL)
    eA_sm <- eA_at_A(lt_smooth, A_tbl)
    
    tibble::tibble(
      A_type  = A_tbl$A_type,
      pct     = 100 * (eA_sm$eA - eA_raw$eA) / eA_raw$eA,
      Country = ctry                           # <-- use the scalar key here
    )
  }) %>%
  dplyr::bind_rows()


figC2 <- ggplot(raw_vs_smooth, aes(A_type, pct, fill = Country)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_col(position = position_dodge(width = 0.7)) +
  scale_y_continuous(labels = scales::percent_format(scale = 1)) +
  labs(x = "A", y = "Percent difference (smoothed vs raw) in e(A)")+
       # title = "Effect of high-age smoothing on e(A)",
  theme_minimal(base_size = 12)

ggsave("Appendix_Figure_C2_raw_vs_smooth.png", figC2, width = 7, height = 5, dpi = 300)

cat("Saved Appendix figures:\n",
    "- Appendix_Figure_B1_B2_mu100_sensitivity.png\n",
    "- Appendix_Figure_B3_kernel.png\n",
    "- Appendix_Figure_C1_omega_sweep.png\n",
    "- Appendix_Figure_C2_raw_vs_smooth.png\n", sep="")
