# Uncertainty Quantification for Kernel Spectral Functionals

This repository contains the `KPCA` R package and reproducibility scripts for the paper:

> **Uncertainty Quantification for Kernel Spectral Functionals**  
> Xiaonan Liu, Tongyu Li, and Fang Yao

The repository implements the mass-corrected weighted bootstrap procedure (Algorithm 1) for constructing confidence intervals for kernel eigenvalues and smooth spectral functionals evaluated at a data-selected bandwidth, and reproduces all simulation studies (Section 4.1 and Supplementary Material Section S4) and the SDSS galaxy spectra analysis (Section 4.2).

---

## Repository Structure

```text
.
├── DESCRIPTION, NAMESPACE              # R package metadata and exports
├── R/                                  # Core KPCA package implementation
│   ├── kernel_builders.R               # Pairwise distances, Gaussian kernel, quantile bandwidth
│   ├── eigen_utils.R                   # Leading symmetric eigenvalue solver (RSpectra)
│   ├── bootstrap.R                     # Mass-corrected weighted bootstrap (Algorithm 1)
│   ├── confidence_intervals.R          # Bootstrap confidence intervals (Eq. 4)
│   ├── data_generation.R               # Ellipse, Torus, and Swiss Roll generators
│   ├── truth_estimator.R               # Population eigenvalue targets via Nystrom quadrature
│   ├── run_one_setting.R               # Single-replication and parallel Monte Carlo runners
│   └── summary.R                       # Monte Carlo coverage and U-value aggregation
├── scripts/
│   ├── simulation/
│   │   ├── define_settings.R           # All 36 simulation configurations and seeds
│   │   ├── exp_main.R                  # Run Monte Carlo simulations and write CSV outputs
│   │   └── data_summary.R              # Build coverage tables, Figure 1, and Figure 2
│   └── real_data/
│       └── sdss_blue/
│           └── real_data_sdss_blue.R   # SDSS spectral CIs, Table 1, and Figures 3-4
├── data/
│   └── sdss_blue/                      # Raw SDSS spectra, preprocessing script, and inputs
│       ├── raw/spec4000.npz
│       ├── preprocess.py
│       ├── sources.json
│       ├── sdss_blue_input.csv.gz
│       ├── sdss_blue_retained_rows.txt
│       └── README.md
└── output/                             # Created automatically when running scripts
    ├── simulation/
    └── real_data/sdss_blue/
```

---

## 1. Prerequisites and Installation

### Software Requirements
- **R** (>= 4.0 recommended) with base packages `stats` and `parallel`, plus `RSpectra`:
  ```r
  install.packages("RSpectra")
  ```
- **Python 3** with `numpy` (only required if regenerating the preprocessed SDSS matrix from `data/sdss_blue/raw/spec4000.npz`; the preprocessed matrix is already included).

### Installing the `KPCA` R Package

From the repository root directory, install the local R package:

```sh
R CMD INSTALL .
```

Alternatively, from an R session started in the repository root:

```r
install.packages(".", repos = NULL, type = "source")
```

### Quick Usage Example

Once installed, you can apply Algorithm 1 to any numeric data matrix `Y`:

```r
library(KPCA)

# 1. Build a Gaussian kernel matrix with median pairwise Euclidean distance bandwidth
K_builder <- make_K_builder(kernel = "gaussian", alpha = 0.5)
K <- K_builder(Y)
h_hat <- attr(K, "h")

# 2. Run B = 1000 Uniform(0, 2) mass-corrected bootstrap replications for the top 5 eigenvalues
set.seed(123)
boot_out <- bootstrap_eigen_serial(K, r_max = 5, B = 1000, w_sampler = "unif")

# 3. Marginal 95% confidence intervals for the top 5 normalized eigenvalues
eig_ci <- construct_ci_from_bootstrap(boot_out, level = 0.95)
eig_ci$ci

# 4. 95% confidence interval for a smooth spectral functional, e.g., gamma_1 / gamma_2
ratio_ci <- construct_ci_from_bootstrap(boot_out, level = 0.95, f = function(x) x[1] / x[2])
ratio_ci$ci
```

**Exported functions in `KPCA`:**
- **Inference:** `make_K_builder`, `bootstrap_eigen_serial`, `bootstrap_apply_f`, `construct_ci_from_bootstrap`
- **Simulation & Truth:** `generate_x`, `generate_y`, `estimate_eigenvalue_truth`, `estimate_functional_truth`
- **Monte Carlo Runners:** `run_one_rep`, `run_mc_parallel`, `summarize_mc_results`

> **Sign convention note:** Internally, `r_boot` stores the negative of $r_b$ in Eq. (3) of the paper (and `bootstrap_apply_f()` already divides functional fluctuations by $\sigma_w$). Accordingly, `construct_ci_from_bootstrap()` subtracts the upper/lower quantiles of `r_boot` and `run_one_rep()` computes $\hat{U}$ with the reversed inequality, yielding results mathematically identical to Eqs. (3)–(4) and Section 4.1.

---

## 2. Reproducing the Simulation Studies (Section 4.1 & Supplementary Material S4)

### Design Overview
`scripts/simulation/define_settings.R` defines all **36 simulation settings**:
- **Models:** Ellipse (settings 1–12), Torus (settings 13–24), and Swiss Roll (settings 25–36)
- **Noise levels:** $\sigma \in \{0, 0.25, 0.5\}$
- **Sample size and ambient dimension:** $(n, p) \in \{(500, 30), (1000, 60), (1500, 90), (2000, 120)\}$ with signal scale $n^{2/3}$
- **Bootstrap & Monte Carlo:** Gaussian kernel with median pairwise distance bandwidth ($\alpha_h = 0.5$), $B = 1000$ $\mathcal{U}(0, 2)$ multiplier draws, $R = 1000$ Monte Carlo replications, 90% and 95% confidence intervals
- **Targets (9 functionals):** $\gamma_1, \dots, \gamma_5$, $\sum_{j=1}^3 \gamma_j$, $\gamma_1/\gamma_2$, $\gamma_2/\gamma_3$, and $(\gamma_1 - \gamma_2)/(\gamma_2 - \gamma_3)$, evaluated at each replication's selected bandwidth $\hat{h}$ via Nystrom quadrature (`estimate_eigenvalue_truth()`)

### Step 1: Run the Monte Carlo Simulations

Make sure the `KPCA` package is installed (`R CMD INSTALL .`). Then run `scripts/simulation/exp_main.R`:

```sh
# Single machine or server (e.g., 8 CPU cores)
KPCA_N_CORES=8 Rscript --vanilla scripts/simulation/exp_main.R
```

**Parallel execution notes (local / Slurm server / RStudio):**
- `exp_main.R` runs parallel workers on a single node via `parallel::makeCluster()`.
- On **Slurm**, it automatically reads `SLURM_CPUS_PER_TASK`. You can request fewer workers with `KPCA_N_CORES`; workers are always capped by the Slurm allocation and by `R`. If neither variable is set, it defaults to `1` worker.
- You can invoke `exp_main.R` by absolute path from any directory; outputs are always written to `<repo_root>/output/simulation/<model>/sigma_<sigma>/n_<n>/`.
- To run a quick test or a subset of settings inside R:
  ```r
  source("scripts/simulation/exp_main.R")
  main_simulation(setting_ids = 23, R = 20, n_cores = 4)
  ```
- In **RStudio**, you can run `scripts/simulation/exp_main.R` via *Run Script as Local Job* (to use multiple workers in a Local Job, either set `KPCA_N_CORES` in `.Renviron` or launch a 2-line script calling `source("scripts/simulation/exp_main.R"); main_simulation(n_cores = ...)`).

> **Runtime note:** Running all 36 settings with $R = 1000$ and $B = 1000$ is computationally intensive and is intended for a multi-core server.

### Step 2: Summarize Tables and Generate Figures 1–2

After all 36 settings finish, run from the repository root:

```sh
Rscript scripts/simulation/data_summary.R
```

To load the helper functions without immediately running the full summary:

```r
options(kpca.summary.autorun = FALSE)
source("scripts/simulation/data_summary.R")
```

### Mapping Simulation Outputs to the Paper

| Paper Item | Generated File(s) |
| :--- | :--- |
| **Figure 1** (Torus, $n=1000, \sigma=0.5$, setting 23) | `output/simulation/Torus/sigma_0.5/n_1000/plots/setting23_Torus_n1000_sigma0.5_density_qq_u_panel.pdf` (and the six unlabeled `*_latex.pdf` sub-panels) |
| **Figure 2** (95% coverage curves across all 36 settings) | `output/simulation/summary_plots/coverage_curves_level0.95.pdf` (individual and unlabeled `*_latex.pdf` panels, plus `coverage_curves_level0.95_data.csv`) |
| **Supplementary Tables S1–S9** (90% & 95% coverage rates and `Avg Val`) | `output/simulation/<model>/sigma_<sigma>/coverage_table_merged.csv` (9 files, one per model and noise level) |
| **Per-setting diagnostic plots** (all 36 settings, all 9 targets) | `output/simulation/<model>/sigma_<sigma>/n_<n>/plots/` |

---

## 3. Reproducing the Real Data Analysis (Section 4.2, SDSS Galaxy Spectra)

The real-data application analyzes rest-frame galaxy spectra from the Sloan Digital Sky Survey (SDSS) in the 3800–4200 Å window ($n = 3767$ spectra, $p = 109$ wavelength points), sourced from astroML (`spec4000.npz`). See `data/sdss_blue/README.md` for detailed preprocessing documentation.

### Step 0 (Optional): Regenerate Preprocessed Inputs from Raw Data

The preprocessed matrix (`data/sdss_blue/sdss_blue_input.csv.gz`) and retained row indices (`data/sdss_blue/sdss_blue_retained_rows.txt`) are already included. To regenerate them from `data/sdss_blue/raw/spec4000.npz`:

```sh
python3 data/sdss_blue/preprocess.py
```

### Step 1: Run the Full SDSS Analysis

From the repository root:

```sh
Rscript scripts/real_data/sdss_blue/real_data_sdss_blue.R
```

Or inside R:

```r
source("scripts/real_data/sdss_blue/real_data_sdss_blue.R")
main()
```

This constructs the uncentered Gaussian kernel matrix at the median pairwise Euclidean distance ($\hat{h} = 0.1698444$), runs $B = 1000$ $\mathcal{U}(0, 2)$ multiplier bootstrap draws (`seed = 20260927`) for the top 7 eigenvalues and 6 adjacent eigenvalue ratios, computes the 7 kernel spectral coordinates $c_{ij} = \sqrt{\lambda_j(\mathbf{K})} u_{ij}$, evaluates their associations with the narrow 4000 Å break index $D_n(4000)$, and computes the first-coordinate mean-similarity diagnostics. All results are written to `output/real_data/sdss_blue/`.

### Step 2 (Optional): Refresh Plots or Diagnostics from Saved Results

Once `inference.rds` and `kpca_dn4000.rds` exist in `output/real_data/sdss_blue/`, you can regenerate the figures/correlations or first-component diagnostics without re-running the bootstrap:

```sh
Rscript scripts/real_data/sdss_blue/real_data_sdss_blue.R plots
Rscript scripts/real_data/sdss_blue/real_data_sdss_blue.R diagnostics
```

### Mapping Real-Data Outputs to the Paper

| Paper Item | Generated File(s) in `output/real_data/sdss_blue/` |
| :--- | :--- |
| **Table 1** (first five kernel eigenvalues and 95% CIs) | `eigenvalue_ci.csv` (and combined `spectral_ci.csv`) |
| **Figure 3** (adjacent eigenvalue ratios $T_1,\dots,T_6$ and 95% CIs) | `ratio_ci.csv`, `eigenvalue_ratio_ci_j1_3.pdf`, `eigenvalue_ratio_ci_j4_6.pdf` |
| **Figure 4** (kernel coordinates 1–6 vs. $D_n(4000)$) | `kpca123456_dn4000.pdf`, `kpca_dn4000_correlations.csv`, `kpca_coordinates.csv` |
| **First-coordinate average similarity check** ($r = 0.9956$ between $c_{i1}$ and $s_i$) | `kpca1_kernel_similarity_summary.csv`, `kpca1_kernel_similarity.pdf` |
| **Saved objects & bootstrap draws** | `inference.rds`, `kpca_dn4000.rds`, `bootstrap_draws.csv`, `bootstrap_ratio_draws.csv` |
