# SDSS Blue-Window Galaxy Spectra (3800–4200 Å)

This directory contains the raw SDSS spectrum archive, preprocessing script, and processed inputs used in Section 4.2 of the paper.

## Files

```text
data/sdss_blue/
├── raw/spec4000.npz               # Original 4000 rest-frame SDSS spectra (astroML)
├── preprocess.py                  # Filtering, wavelength selection, and L2 normalization
├── sources.json                   # Data source URL and SHA-256 checksums
├── sdss_blue_input.csv.gz         # Processed 3767 x 109 spectrum matrix used by R
├── sdss_blue_retained_rows.txt    # 1-based row indices in spec4000.npz
└── README.md
```

## Preprocessing

The raw archive `raw/spec4000.npz` (from [astroML](https://www.astroml.org/user_guide/datasets.html); see `sources.json`) contains 4,000 rest-frame SDSS spectra resampled onto 1,000 wavelength points.

The preprocessed files `sdss_blue_input.csv.gz` and `sdss_blue_retained_rows.txt` are already included. To regenerate them from the raw archive (requires Python 3 and `numpy`), run from the repository root:

```sh
python3 data/sdss_blue/preprocess.py
```

`preprocess.py` performs the following steps:
1. Verifies the SHA-256 checksum of `raw/spec4000.npz` against `sources.json`.
2. Reconstructs the wavelength grid $\lambda_j = 10^{\text{coeff}_0 + \text{coeff}_1 \cdot j}$ and selects the 3800–4200 Å window ($p = 109$ wavelength points).
3. Retains objects classified as galaxies (`spec_cln == 2`) with no masked flux values in the selected window (3,767 of 3,950 galaxies).
4. Normalizes each retained spectrum to unit Euclidean ($L_2$) norm over the 3800–4200 Å window.
5. Writes `sdss_blue_input.csv.gz`, `sdss_blue_retained_rows.txt`, and processing logs (`wavelength_grid.csv`, `normalization.csv`, `preprocessing.json`).

## Running the R Analysis

From the repository root (requires R and `RSpectra`):

```sh
# Full analysis (kernel construction, B = 1000 bootstrap, coordinates, Dn(4000), and plots)
Rscript scripts/real_data/sdss_blue/real_data_sdss_blue.R

# Refresh plots and correlations from saved RDS files
Rscript scripts/real_data/sdss_blue/real_data_sdss_blue.R plots

# Refresh first-coordinate mean-similarity diagnostics from saved RDS files
Rscript scripts/real_data/sdss_blue/real_data_sdss_blue.R diagnostics
```

All outputs are saved to `output/real_data/sdss_blue/`. See the top-level `README.md` for the mapping between output files and the tables/figures in Section 4.2.
