# R 4.5.2 was current on the package snapshot date set in global-libraries.R
FROM rocker/r-ver:4.5.2

COPY global-libraries.R /tmp/global-libraries.R
RUN Rscript /tmp/global-libraries.R && rm -rf /tmp/downloaded_packages

# DPrct calls parallel::mclapply() internally. Forked workers ignore set.seed(), so results
# are reproducible only with one worker. One BLAS thread avoids overloading the cores.
ENV MC_CORES=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

WORKDIR /project
