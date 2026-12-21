#!/bin/bash
# Prepare the BJS data, replicate BJS Table 2b, and write the variable tables
set -e
cd "$(dirname "$0")/program"

R CMD BATCH --no-save liberia_subset_process_data.R
R CMD BATCH --no-save liberia_replicate_original_table2b.R
R CMD BATCH --no-save liberia_variable_tables.R
