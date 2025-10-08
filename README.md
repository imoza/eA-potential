[README_revised.md](https://github.com/user-attachments/files/22760464/README_revised.md)

# Revised scripts with Bootstrap CIs and Appendix B/C figures

This folder adds bootstrap CI bands to **Figures 2–3** and generates **Appendix B/C** sensitivity figures directly from the four local female period life tables.

## Files

- `helpers.R`
  - Core functions (A(t), e(A,t), derivatives, decomposition)
  - **Moving-block bootstrap** over years within country (`compute_boot_ci`)
  - Life-table rebuild utilities (for μ(x>100) tests) and high-age extrapolation (Kannisto with Gompertz fallback).

- `run_local_females.R`
  - Reproduces **Fig. 2** (levels + pooled break + **IQR** + **95% block-bootstrap CI**), **Fig. 3** (decomposition + **IQR** + **95% CI**), and **Fig. 4** (A vs e(A)).
  - Saves `Table_S1_breaks_female.csv` with Bai–Perron break years.

- `run_appendix_sensitivity.R`
  - Produces **Appendix B** (μ(x>100) **halve** and **zero** scenarios and the **analytical kernel**) and **Appendix C** (ω-sweep and **raw vs smoothed** high-age hazards).
  - Each figure includes the one-line **“So what?”** caption drafted for the manuscript.

## How to run

Open R in the project folder (same directory as the `.fltper_1x1.txt` files), then:

```r
source("run_local_females.R")
source("run_appendix_sensitivity.R")
```

Outputs written to the working directory:

- `Figure1_eA_levels_breaks_female.png`
- `Figure2_eA_decomposition_female.png`
- `Figure3_A_vs_eA_female.png`
- `Table_S1_breaks_female.csv`
- `Appendix_Figure_B1_B2_mu100_sensitivity.png`
- `Appendix_Figure_B3_kernel.png`
- `Appendix_Figure_C1_omega_sweep.png`
- `Appendix_Figure_C2_raw_vs_smooth.png`

## Notes

- Bootstrap uses **moving blocks** of length 5 years (configurable) and 300 replicates.
- ω‑sweep uses high-age extrapolation via **Kannisto** (logit mx) with a **Gompertz fallback** when necessary.
- μ(x>100) tests **hold A fixed at baseline** and recompute `e(A)` from a rebuilt life table, matching the analytic sensitivity identity.
