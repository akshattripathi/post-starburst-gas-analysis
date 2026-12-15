# Spatial Distribution & Excitation Analysis of Warm Molecular Gas in Post-Starburst Galaxies

An end-to-end Python signal-processing, spectral-fitting, and statistical analysis pipeline investigating how warm molecular hydrogen ($\text{H}_2$) is distributed and excited in post-starburst galaxies (E+As, PCAs and SPOGs) using near-infrared and optical spectroscopy.

> **Data Availability Note:** To respect proprietary telescope and collaboration data-sharing policies, raw `.fits` spectral frames and unpublished emission-line flux `.csv` tables have been omitted from this public repository. All reduction notes, analysis scripts, and final publication-grade visualizations are included for reproducibility.

---

## Visual Highlights

### 1. Spatial Gas Distribution & Radial Profiles
![Warm Gas Spatial Profile](results/warm_gas_profile.gif)
*Custom 2D spectrograph spatial profile extraction tracking warm molecular gas extent across galaxy radii.*

### 2. Ionization & Excitation Diagnostics
| Optical Emission-Line Classification (BPT) | Near-IR $\text{H}_2$ Excitation Diagnostics |
| :---: | :---: |
| ![BPT Diagram](results/BPT.png) | ![H2 Diagnostic](results/H2_diag.png) |
| *Separating star-forming, composite, and AGN/shock-dominated ionization regimes.* | *Distinguishing thermal shock excitation from UV fluorescence using ro-vibrational H2 line ratios.* |

### 3. Statistical Distribution Testing (KS Analysis)
![Kennicutt-Schmidt Plot](results/KS_Plot.png)
*Two-sample Kennicutt-Schmidt (KS) plot testing the star-formation efficiency across post-starburst sub-populations.*

---

## Analytical Pipeline & Key Methods

* **2D Spectrograph Spatial Extraction (`2D_data/`):** Custom row-by-row spatial profile extraction and continuum subtraction from 2D near-infrared spectra (Magellan/FIRE), isolating faint emission features from spectral backgrounds.
* **Automated Spectral Line Fitting (`code/gaussian_fit_tests/`, `code/calc_H2.py`):** Multi-component Gaussian profile fitting, signal-to-noise thresholding (`count_detections.py`), and dust extinction corrections (`code/dust_atten/`).
* **Physical Regime Classification (`code/make_bpt.py`, `code/test_shocks.py`, `code/vib_rot.py`):**
  * Optical BPT emission-line ratio diagnostics (`line_check_BPT.py`).
  * Ro-vibrational $\text{H}_2$ temperature and excitation modeling (`h2_diagnostics/`, `shock_models/`).
  * Aperture-effect corrections and warm-vs.-cold gas timescale comparisons (`aperture_effects/`, `warm_h2_CO_time.py`).
* **KS Diagram (`code/KS_analysis/`):** Star-formation efficiency comparison across galaxy evolutionary stages.
* **Pipeline Automation (`reduction/run_pypeit_pipeline.py`):** Automated 7-stage Magellan FIRE spectroscopic ETL pipeline (`PypeIt`) handling observation logging, 2D reduction, sensitivity function fitting, flux calibration, 1D coaddition, and telluric correction.
---

## Repository Structure

```text
post-starburst-gas-analysis/
├── 2D_data/                # 2D spatial extraction workflows and data reduction notes
├── code/                   # Core Python analysis, fitting, modeling, and plotting scripts
│   ├── BPT_classes/        # Optical diagnostic classifications
│   ├── KS_analysis/        # Kolmogorov-Smirnov statistical tests
│   ├── dust_atten/         # Extinction and reddening corrections
│   ├── gaussian_fit_tests/ # Spectral line profile fitting & validation
│   ├── h2_diagnostics/     # Molecular hydrogen excitation & thermal modeling
│   ├── shock_models/       # Shock vs. photoionization model comparisons
│   └── ...
└── results/                # Publication figures, diagnostic plots, and spatial profile animations

