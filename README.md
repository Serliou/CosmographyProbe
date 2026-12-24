# Cosmography MCMC with Cobaya

This project uses **Cobaya** with cosmological data including **SNIa**, **OHD**, and **DESI BAO** to constrain cosmography parameters via MCMC. It supports the paper **“Cosmography for Undergraduates: MCMC and the Hubble Tension”**.

## Repository Structure

```text
.
├── code/      # Program code
├── data/      # Data files
├── chains/    # MCMC chains
└── results/   # Results figures
```

- `code/`: Stores program code.
- `data/`: Stores data files.
- `chains/`: Stores MCMC chains.
- `results/`: Stores the result figures.

## Description of the `code/` Folder

### `Pantheon+.py`

`code/Pantheon+.py` processes the SNIa Pantheon+ sample data files. This script will:

- Remove the SH0ES-calibrated supernova data;
- Apply a redshift cutoff, keeping data with `z > 0.01`.

Both the new and old Pantheon+ data are stored in the `data/` folder.

### `likelihood.py`

`code/likelihood.py` defines the likelihood function for constraining cosmography parameters using:

- 1580 Pantheon+ SNIa samples;
- 32 cosmic chronometer measurements (observational Hubble data, OHD);
- DESI DR2 baryon acoustic oscillation (BAO) data.

`likelihood_cup.py` and `likelihood_cup_p5.py` define the likelihood functions after applying redshift cuts to the above data. Their corresponding main programs are `real.ipynb`, `real_cut.ipynb`, and `real_cut_0.5.ipynb`, respectively.

`mock_test.ipynb`, `mock_test_cut.ipynb`, and `mock_test_cut_0.5.ipynb` are the corresponding mock programs based on the ΛCDM model. `diagnostic1.ipynb` and `diagnostic.ipynb` are diagnostic programs for the OHD+BAO combination. `figures.ipynb` and `figures1.ipynb` are plotting programs, and their results are saved in the `results/` folder.

## Installation

Cobaya must be installed before running the main programs. Please refer to the official installation documentation:

https://cobaya.readthedocs.io/en/latest/installation.html

## Suggested Running Workflow

1. Install Cobaya according to the official installation documentation.
2. Ensure the required data are prepared in `data/`; if necessary, first run `code/Pantheon+.py` to process the Pantheon+ data.
3. Choose one of the `*.ipynb` notebooks to run MCMC sampling.
4. The MCMC chains are stored in `chains/`.
5. Run `code/figures.ipynb` to plot the contour plots. The results are saved in `results/`.
