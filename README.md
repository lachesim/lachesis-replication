# lachesis-replication

Scripts that reproduce the numbers and figures of the paper
*Individual-First Simulation of Survival Data: The Conditional Mechanism
Distribution as a Design Object* with the R package
[lachesim](https://github.com/lachesim/lachesim).

## Layout

- `R/worlds.R` defines the worlds of the paper (instances A and B); every script sources it.
- `scripts/NN_*.R` each reproduce one group of results; run them from the project root.
- `output/` holds the results: comparison tables, LaTeX macros and figures.
- `run_all.R` runs all scripts in order.

## Scripts

| Script | Paper | Output |
|---|---|---|
| `00_cards.R` | Appendix B instance cards, Section 4 | `output/cards_compare.csv` |

## Requirements

The installed version of lachesim (see `sessionInfo()` in each script's output).
