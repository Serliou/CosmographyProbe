# Cosmography MCMC with Cobaya

This project uses **Cobaya** with cosmological data including **SNIa**, **OHD**, and **DESI BAO** to constrain cosmography parameters via MCMC. It supports the paper **“Cosmography for Undergraduates: MCMC, Model Dependence and the Hubble Tension”**.

## Repository Structure

    .
    ├── code/      # Program code
    ├── data/      # Data files
    ├── chains/    # MCMC chains
    └── results/   # Result figures

- `code/`: Program code and notebooks.
- `data/`: Input and processed data files.
- `chains/`: Output MCMC chains.
- `results/`: Result figures and plots.

## Description of `code/`

### Data Processing & Likelihoods

| File | Description |
| --- | --- |
| `Pantheon+.py` | Processes the Pantheon+ SNIa sample: removes SH0ES-calibrated supernova data and keeps data with `z > 0.01`. Both new and old Pantheon+ data are stored in `data/`. |
| `likelihood.py` | Defines the likelihood for constraining cosmography parameters using 1580 Pantheon+ SNIa samples, 32 cosmic chronometer (OHD) measurements, and DESI DR2 BAO data. |
| `likelihood_cut.py`, `likelihood_cut_p5.py` | Define the likelihood functions after applying redshift cuts to the datasets above. |
| `lcdmlike.py` | Defines the likelihood function for the flat ΛCDM model using the three datasets. |

### MCMC Main Programs

| File | Description |
| --- | --- |
| `real.ipynb`, `real_cut.ipynb`, `real_cut_0.5.ipynb` | Real-data MCMC main programs corresponding to `likelihood.py`, `likelihood_cut.py`, and `likelihood_cut_p5.py`, respectively. |
| `lcdmtest.ipynb` | MCMC main program for the flat ΛCDM model using `lcdmlike.py`. |
| `fixrd.ipynb` | Real-data MCMC main program with the sound horizon `r_d` fixed. |
| `mock_test.ipynb`, `mock_test_cut.ipynb`, `mock_test_cut_0.5.ipynb` | ΛCDM-based mock MCMC programs corresponding to the three likelihood configurations. |
| `mock_fixrd.ipynb` | Mock MCMC main program with the sound horizon `r_d` fixed. |
| `versus.ipynb` | Comparative MCMC main program for different `j0` or `s0` priors. |
| `main.ipynb` | General MCMC main notebook / execution template. |

### Diagnostics & Plotting

| File | Description |
| --- | --- |
| `diagnostic.ipynb`, `diagnostic1.ipynb` | Diagnostic programs for the OHD+BAO combination. |
| `figures.ipynb`, `figures2.ipynb` | Plotting programs; outputs are saved in `results/`. |

## Installation

Cobaya must be installed before running the main programs. Please refer to the official installation documentation:

https://cobaya.readthedocs.io/en/latest/installation.html

## Suggested Running Workflow

1. Install Cobaya according to the official installation documentation.
2. Ensure the required data are prepared in `data/`; if necessary, first run `code/Pantheon+.py` to process the Pantheon+ data.
3. Choose one of the `*.ipynb` notebooks to run MCMC sampling.
4. MCMC chains are stored in `chains/`.
5. Run `code/figures.ipynb` (or `code/figures2.ipynb`) to plot contour figures; results are saved in `results/`.
