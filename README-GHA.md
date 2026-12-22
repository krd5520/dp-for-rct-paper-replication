# Automated tests on GitHub (GitHub Actions)

This file describes the parts of the GitHub repository that are **not** in the replication package deposited on the Harvard Dataverse. The deposit, and how to run it, are described in `README.md`.

## Files that are only on GitHub

| File | Purpose |
|---|---|
| `.github/workflows/simulations.yml` | runs the simulations |
| `.github/workflows/bjs.yml` | runs the BJS part, and a short check of `program/mvhist_feasibility.R` |
| `.github/actions/build-image/action.yml` | builds the Docker image from `Dockerfile`, shared by both workflows |
| `tests/compare_outputs.R` | compares regenerated results with the committed ones |
| `.gitattributes` | stores `STYL_Final.dta` in Git LFS |
| `README-GHA.md` | this file |

Everything else is in the deposit. To build the deposit from a clone, with `STYL_Final.dta` fetched by Git LFS:

```bash
git lfs pull
git ls-files | grep -v -E '^(\.github/|tests/|\.gitattributes$|README-GHA\.md$)' \
  | zip -@ dp-for-rct-paper-replication.zip
```

Check that the zip file holds the 161 MB data file, not the 134-byte LFS pointer: `unzip -l dp-for-rct-paper-replication.zip | grep STYL_Final`.

## What the workflows do

Both workflows build the image from the same `Dockerfile` as in `README.md`, and run the same scripts inside it. They run in parallel on a standard GitHub-hosted runner (4 cores, 16 GB, 6 hours at most per job).

| Workflow | Steps | Check |
|---|---|---|
| Simulations | `run_simulations.sh`, with `SIM_CORES=4` | Every regenerated row of `output/sim1_privbudget.csv` and `output/sim2_models.csv` must match the committed version. A mismatch fails the job. |
| BJS comparison | `liberia_preprocess_run.sh`; `program/mvhist_feasibility.R` with `FEAS_REPS=100`; `program/liberia_compare_methods_covariate_sets.R`; `program/liberia_tables.R`; `code/000pre_format_data.R` | `output/liberia_utility.csv` is compared with the committed version; differences are reported, not an error. |

- **The feasibility check is a functionality test.** With 100 repetitions it tests that `mvhist_feasibility.R` runs, but 100 repetitions are too few for its results. Its output stays in the artifact (see below).
- **The figures in `code/` are not drawn.** They use the outputs of both workflows. Only `code/000pre_format_data.R` runs, to write `output/liberia_utility.csv`.
- **How the comparison works.** `tests/compare_outputs.R` compares on the columns that the current code writes. Committed files written by older versions are handled: committed rows without an estimate (`treff` is NA) are left out and counted, and other committed NA values match any value. The committed files are moved aside before the run, so a file that the run does not write shows as "not produced"; that is an error in both workflows. The job summary shows the result for each file.

## When they run, and where the results go

| Event | Runs | Results |
|---|---|---|
| Pull request that changes code, `Dockerfile`, `global-libraries.R`, the scripts or the workflow | yes | artifact only |
| Push to `main` with such changes | yes | artifact, and a results pull request |
| Started by hand: Actions → workflow → Run workflow | yes | artifact, and a results pull request |

- **Artifact:** `simulations-results` or `bjs-results`, on the run's page, kept 30 days. It holds all of `output/` and the R logs (`program/*.Rout`).
- **Results pull request:** on the branch `ci-results/simulations` or `ci-results/bjs`, against the branch that was run. It holds the CSV, tex and png files in `output/`, without `.Rda`/`.Rds` files, checkpoints, or the 100-repetition feasibility output. Its description links to the run and includes the comparison. **A new run replaces that branch and updates the same pull request**, so there is at most one open results pull request per workflow. Merge it to update the committed results; the comparison of later runs then uses them.
- **A results pull request does not start the workflows again:** it changes only `output/`, and GitHub does not start workflows for pull requests opened with the built-in token.

## Settings the repository needs

To open the results pull requests, either:

- an admin turns on Settings → Actions → General → "Allow GitHub Actions to create and approve pull requests", or
- a token with write access to contents and pull requests is stored as the repository secret `RESULTS_PR_TOKEN`. The results pull requests are then opened in the name of the token's owner.

Without either, the runs and the artifacts still work, and only the step that opens the pull request fails.

## Caching

- **Docker image layers** are cached between runs (GitHub Actions cache, scope `dp-rct-image`). The packages are installed again only when `Dockerfile` or `global-libraries.R` change.
- **`STYL_Final.dta`** is cached by its LFS pointer, so it is downloaded from Git LFS only when the file changes. This saves the repository's LFS bandwidth.

## Running a check locally

With the image built as in `README.md`, and after a run, from the repository folder:

```bash
mkdir -p /tmp/baseline/output
git show HEAD:output/sim1_privbudget.csv > /tmp/baseline/output/sim1_privbudget.csv
git show HEAD:output/sim2_models.csv     > /tmp/baseline/output/sim2_models.csv
docker run --rm -v "$PWD":/project -v /tmp/baseline:/baseline -w /project dp-rct-replication \
  Rscript tests/compare_outputs.R strict /baseline /project/compare.md \
  output/sim1_privbudget.csv output/sim2_models.csv
```

## Runtimes

First runs on a standard GitHub-hosted runner, on 2026-12-22:

| Step | Runtime |
|---|---|
| Build the image (layers from the cache) | 2 minutes |
| Simulations (`SIM_CORES=4`) | 32 minutes |
| BJS: data preparation, Table 2b, variable tables | under 1 minute |
| BJS: `mvhist_feasibility.R`, 100 repetitions | 3 minutes |
| BJS: comparison of the mechanisms and tables | 59 minutes |
| Total, per workflow | simulations 34 minutes, BJS 64 minutes |

Without cached layers, the first build of the image takes longer. On computer 2 of `README.md`, the simulations took 21 minutes with 8 at a time, and the BJS comparison 64 minutes.
