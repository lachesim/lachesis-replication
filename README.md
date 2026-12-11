# lachesis-replication

Scripts that reproduce the numbers and figures of the paper
*Individual-First Simulation of Survival Data: The Conditional Mechanism
Distribution as a Design Object* with the R package
[lachesim](https://github.com/lachesim/lachesim).

## Layout

- `R/worlds.R` defines the worlds of the paper (instances A and B); every script sources it.
- `scripts/NN_*.R` each reproduce one group of results; run them from the project root.
- `output/` holds the results: comparison tables, LaTeX macros and figures.
- `R/plot_style.R` sets the common figure style (base R graphics, PDF).
- `R/macros.R` formats numbers as LaTeX macros and compares them with `proto/values_demo_v018.tex`, the prototype values of paper draft v0.18 (kept during the comparison with the prototype).
- `run_all.R` runs all scripts in order.

## Scripts

| Script | Paper | Output |
|---|---|---|
| `00_cards.R` | Appendix B instance cards, Section 4 | `output/cards_compare.csv` |
| `01_induced.R` | Section 6.1, induced PH/AFT (`\vin...`) | `output/values_induced.tex`, curves for Figure 4 |
| `02_mech.R` | Section 6.4, Harrell's C and remaining shares (`\vmc...`) | `output/values_mech.tex` |
| `03_dial.R` | Section 6.2, information dial in B (`\vdl...`) | `output/values_dial.tex`, `output/dial_B.csv` for Figure 5 |
| `04_peak.R` | Section 6.3, oracle peak vs individual peak in B (`\vpk...`) | `output/values_peak.tex`, `output/peak_B_individual.csv` for Figure 6a-b |
| `06_equiv.R` | Section 6 / Figure 1, A-G and its equivalent twin A-G0 (`\veq...`) | `output/values_equiv.tex`, `output/demo64_frailty_fits.csv` |
| `07_fig4_induced.R` | Figure 4 (needs 01) | `output/fig_induced.pdf` |
| `08_fig5_dial.R` | Figure 5 (needs 03) | `output/fig_dial_B.pdf` |
| `09_fig6_mech.R` | Figure 6 (needs 02, 04) | `output/fig_mech_B.pdf` |
| `05_is_check.R` | Section 5.2, importance sampling vs grid in A (`\vis...`); about 30 min | `output/values_is.tex` |

## Requirements

The installed version of lachesim (see `sessionInfo()` in each script's output).
