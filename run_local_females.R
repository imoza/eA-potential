# 1. Load necessary libraries
suppressPackageStartupMessages({
  library(tidyverse)
  library(strucchange)
  library(segmented)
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

# 7. Verify the result
message("Data loading complete. Structure of the combined data:")
glimpse(lt_all)

# ---- compute A and e(A) for each country ----
Ae_list <- lt_all %>%
  group_by(Country, Sex) %>%
  group_map(~{
    df <- .x   # The data for the group
    key <- .y  # A tibble with the group's key (e.g., Country="Japan", Sex="Female")
    
    # Pass the country name from the key into the function
    A_tbl <- compute_A_series(df, country = key$Country)
    eA_tbl <- compute_eA_series(df, A_tbl)
    
    # Add the grouping columns back for the final result
    eA_tbl$Country <- key$Country
    eA_tbl$Sex <- key$Sex
    
    eA_tbl
  })
Ae <- bind_rows(Ae_list)

# ---- derivatives and decomposition per country ----
Ae_decomp <- Ae %>% group_by(Country, Sex, A_type) %>%
  group_modify(~ compute_derivatives_and_decomp(.x %>% arrange(Year))) %>%
  ungroup()

# ---- pooled summaries for plotting ----
pool <- Ae_decomp %>% 
  dplyr::select(Country, Sex, A_type, Year, eA, direct, compression)

agg <- pool_cross_country(pool)

# ---- Bai–Perron breakpoints ----
find_country_breaks <- function(df_country) {
  # Get the unique series types (e.g., "e0", "Med", "M")
  types <- unique(df_country$A_type)
  
  # Loop through each type, find its breakpoint, and combine the results
  purrr::map_dfr(types, function(type) {
    d_type <- df_country %>% filter(A_type == type)
    
    # Segmented regression needs a reasonable number of data points
    if (nrow(d_type) < 10) {
      return(tibble(A_type = type, year_break = NA_integer_))
    }
    
    # Create a simple linear model: eA as a function of Year
    fit_lm <- lm(eA ~ Year, data = d_type)
    
    # Use a try-catch block in case the segmented fit fails to find a break
    break_point <- tryCatch({
      # Find one breakpoint in the linear model
      fit_seg <- segmented::segmented(fit_lm, seg.Z = ~Year, npsi = 1)
      
      # Extract the estimated break year and round it
      round(fit_seg$psi[1, "Est."])
    }, error = function(e) {
      # If it fails, return NA
      NA_integer_
    })
    
    # Return a one-row tibble for this A_type
    tibble(A_type = type, year_break = as.integer(break_point))
  })
}

pooled_break_summary <- function(breaks_df){
  breaks_df |>
    filter(!is.na(year_break)) |>
    group_by(A_type) |>
    summarise(
      pooled_median = median(year_break),
      pooled_q25 = quantile(year_break, 0.25),
      pooled_q75 = quantile(year_break, 0.75),
      .groups="drop"
    )
}

br_by_country <- pool %>%
  group_by(Country) %>%
  group_map(~{
    bind_cols(.y, find_country_breaks(.x %>% dplyr::select(Year, A_type, eA)))
  }) %>%
  bind_rows()

# View the result
print(br_by_country)

br_pooled <- pooled_break_summary(br_by_country)

# Save Table S1
write.csv(br_by_country %>% arrange(A_type, Country), "Table_S1_breaks_female.csv", row.names = FALSE)

# ---- Bootstrap CIs (moving-block within-country) ----
ci_eA <- compute_boot_ci(pool, value_col = "eA", n_rep = 300, block_len = 5, seed = 2025)
ci_direct <- compute_boot_ci(pool, value_col = "direct", n_rep = 300, block_len = 5, seed = 2025)
ci_compr  <- compute_boot_ci(pool, value_col = "compression", n_rep = 300, block_len = 5, seed = 2025)

# ---- Figure 2 ----
fig2 <- ggplot() +
  geom_line(data = pool, aes(Year, eA, group = Country), colour = "grey70", alpha = 0.4) +
  geom_ribbon(data = ci_eA, aes(Year, ymin = ci_low, ymax = ci_high), alpha = 0.15) +
  geom_ribbon(data = agg, aes(Year, ymin = q25_eA, ymax = q75_eA), alpha = 0.2) +
  geom_line(data = agg, aes(Year, median_eA), linewidth = 1.1) +
  facet_wrap(~A_type, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = "e(A,t) (years)")+
       # caption = "Grey = countries; bold = pooled median; outer band = IQR; inner band = 95% block-bootstrap CI; dashed = pooled break (Bai–Perron)") +
  theme_minimal(base_size = 12)

if(nrow(br_pooled)){
  for(i in 1:nrow(br_pooled)){
    fig2 <- fig2 + geom_vline(xintercept = br_pooled$pooled_median[i], linetype = "dashed", alpha = 0.8)
  }
}


ggsave("Figure2_eA_levels_breaks_female.png", fig2, width = 7, height = 7, dpi = 300)

# ---- Figure 3 ----
comp_long <- pool %>%
  pivot_longer(cols = c(direct, compression), names_to = "component", values_to = "value")

agg_comp <- comp_long %>%
  group_by(A_type, Year, component) %>%
  summarise(median = median(value, na.rm=TRUE),
            q25 = quantile(value, 0.25, na.rm=TRUE),
            q75 = quantile(value, 0.75, na.rm=TRUE),
            .groups="drop")

ci_comp <- bind_rows(
  ci_direct %>% mutate(component = "direct"),
  ci_compr  %>% mutate(component = "compression")
)

fig3 <- ggplot() +
  geom_hline(yintercept=0, colour="grey70") +
  geom_line(data = comp_long, aes(Year, value, group = Country), colour = "grey75", alpha = 0.3) +
  geom_ribbon(data = ci_comp, aes(Year, ymin = ci_low, ymax = ci_high), alpha = 0.15) +
  geom_ribbon(data = agg_comp, aes(Year, ymin = q25, ymax = q75, fill = component), alpha = 0.2) +
  geom_line(data = agg_comp, aes(Year, median, colour = component), linewidth = 1.0) +
  facet_grid(component ~ A_type, scales = "free_y") +
  labs(x = NULL, y = "Change in e(A,t) (years/year)")+
       # caption = "Positive = direct hazard improvements; Negative = compression. Inner band = 95% block-bootstrap CI; outer band = cross-country IQR.") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none")

ggsave("Figure3_eA_decomposition_female.png", fig3, width = 7, height = 5, dpi = 300)

# ---- Figure 4 ----
Ae_only <- Ae %>% 
  dplyr::select(Year, A_type, A_value, eA, Country)

fig4 <- ggplot(Ae_only, aes(A_value, eA)) +
  geom_point(alpha = 0.3, colour = "grey40") +
  geom_smooth(method = "lm", formula = y ~ poly(x, 2), se = TRUE) +
  facet_wrap(~A_type, ncol = 1, scales = "free") +
  labs(x = "A(t) (years)", y = "e(A,t) (years)") +
  theme_minimal(base_size = 12)

ggsave("Figure4_A_vs_eA_female.png", fig4, width = 7, height = 7, dpi = 300)

cat("Saved:\n",
    "- Figure2_eA_levels_breaks_female.png\n",
    "- Figure3_eA_decomposition_female.png\n",
    "- Figure4_A_vs_eA_female.png\n",
    "- Table_S1_breaks_female.csv\n", sep="")

