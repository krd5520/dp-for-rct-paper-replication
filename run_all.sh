#!/bin/bash
# Run the full replication, from package installation to the final figures.
# SIM_CORES: number of simulation repetitions run in parallel (default 1)
set -e
cd "$(dirname "$0")"

# DPrct calls parallel::mclapply() internally. Forked workers ignore set.seed(), so results
# are reproducible only with one worker. One BLAS thread avoids overloading the cores.
export MC_CORES=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

# Install packages that are missing
Rscript global-libraries.R

# Simulations
bash run_simulations.sh

# BJS data: preparation, replication of Table 2b, variable tables
bash liberia_preprocess_run.sh

# BJS data: comparison of the mechanisms, tables and figures
cd program
R CMD BATCH --no-save liberia_compare_methods_covariate_sets.R
R CMD BATCH --no-save liberia_tables.R
cd ..

# Utility figures
Rscript code/000pre_format_data.R
R3_DATADIR=output Rscript code/main.R
