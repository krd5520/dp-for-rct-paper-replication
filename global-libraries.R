####################################
# global libraries used everywhere #
####################################
mran.date <- "2026-12-23"

get_os <- function(){
  sysinf <- Sys.info()
  if (!is.null(sysinf)){
    os <- sysinf['sysname']
    if (os == 'Darwin')
      os <- "osx"
  } else { ## mystery machine
    os <- .Platform$OS.type
    if (grepl("^darwin", R.version$os))
      os <- "osx"
    if (grepl("linux-gnu", R.version$os))
      os <- "linux"
  }
  tolower(os)
}

if (get_os()=="linux") {
  ## Posit Package Manager serves pre-built packages per Ubuntu release (e.g. "noble")
  osrel <- readLines("/etc/os-release")
  codename <- sub("^VERSION_CODENAME=", "", grep("^VERSION_CODENAME=", osrel, value = TRUE))
  options(repos = c(CRAN = paste0("https://packagemanager.posit.co/cran/__linux__/", codename, "/", mran.date)))
} else {
  options(repos = c(CRAN = paste0("https://packagemanager.posit.co/cran/", mran.date)))
}

getOption("repos")["CRAN"]

# Install a package only if it is missing, so the script can be re-run safely.
pkgTest <- function(x)
{
	if (!requireNamespace(x, quietly = TRUE))
	{
		install.packages(x)
		if(!requireNamespace(x, quietly = TRUE)) stop("Package not found: ", x)
	}
	return(as.character(packageVersion(x)))
}

global.libraries <- c("remotes",
                      "dplyr",
                      "tidyr",
                      "rprojroot",
                      "ggplot2",
                      "scales",
                      "RColorBrewer",
                      "randomizr",
                      "cowplot",
                      "grafify",
                      "stringr",
                      "knitr",
                      "kableExtra",
                      "sandwich",
                      "haven",
                      "labelled"
)

results <- sapply(as.list(global.libraries), pkgTest)
cbind(global.libraries,results)

# DPrct implements the mechanisms. The paper uses this commit, not the current master.
dprct.sha <- "v12232026"#"f5dc482f0acb7e609c4667f82b505124db627ffd"
installed.sha <- if (requireNamespace("DPrct", quietly = TRUE)) packageDescription("DPrct")$RemoteSha else NULL
if (!identical(installed.sha, dprct.sha)) {
  remotes::install_github(paste0("krd5520/DPrct@", dprct.sha), upgrade = "never")
}
