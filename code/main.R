# main.R
# Regenerate all figures revised in response to Reviewer 3.
# Run from the repository root:
#   Rscript code/main.R          real results in output/ -> code/output/
#   Rscript code/main.R --mock   made-up data, to check the design -> code/output-mock/
# Set R3_DATADIR to read the real results from another folder.

CODEDIR <- "code"
MOCK <- "--mock" %in% commandArgs(trailingOnly = TRUE)
source(file.path(CODEDIR, "00_setup.R"))

if (MOCK) {
  message("Using MOCK data. Do not put these figures in the paper.")
  source(file.path(CODEDIR, "01_make_mock_data.R"))
}

for (f in c("fig03_privbudget.R", "fig04_cioverlap.R",
            "fig05_06_treff_models.R", "fig07_08_heatmaps.R")) {
  message("== ", f)
  source(file.path(CODEDIR, f), local = new.env())
}
