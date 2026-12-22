#!/bin/bash
# Simulations: Tables 1-4 and Figures 3-6
set -e
cd "$(dirname "$0")/program"

R CMD BATCH --no-save simulations.R
R CMD BATCH --no-save simulation_table_and_figures.R
