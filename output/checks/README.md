# Checks

These results are not used in the paper. All were run on 2026-12-21 with the Docker image, on computer 2 of the main README.

| File | Created by | Content |
|---|---|---|
| `genmodel_se_normal.csv`, `.log` | `program/check_genmodel_se_normal.R` | GenModel with `se.normal=FALSE` and `TRUE`, on 20 simulated data sets |
| `simulations_n1000/` | `program/simulations.R` with `nobs=1000` instead of 100 (line 50), then `program/simulation_table_and_figures.R` | Simulation tables, and settings and runtimes (`time_out_02022026.txt`) |
| `liberia_rerun/` | `run_all.sh`, unchanged | BJS comparison tables and `liberia_utility.csv` from the complete run. Compare with `output/liberia_utility.csv` and the paper |
| `../mvhist_feasibility/` | `program/mvhist_feasibility.R` | How often the stability-based histogram finds a proportion above its threshold on the BJS data |

In `../mvhist_feasibility/`:

- `mvhist_feasibility.csv`: one row per configuration (1,080), with simulated and exact shares
- `mvhist_feasibility_runs.Rds`: log of every repetition (10,000 per configuration): number of proportions above the threshold and largest noisy proportion. Repetition `r` uses seed `seed.offset + r`. The 78 configurations without a stability step are not included.
- `mvhist_feasibility_cellcounts.Rds`: distribution of the cell counts of each histogram
- `mvhist_feasibility_*.png`: figures
- `mvhist_feasibility.log`: console output
