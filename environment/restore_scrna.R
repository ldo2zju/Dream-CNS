# Install the R source packages that supplement the single-cell conda lock.
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
script <- normalizePath(script)
sources <- read.delim(file.path(dirname(script), "scrna-R-sources.tsv"), stringsAsFactors = FALSE)
if (!length(args)) {
  for (name in sources$package) {
    # A separate R session avoids reusing a loaded namespace after a dependency upgrade.
    status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script), shQuote(name)))
    if (status != 0L) stop("Failed to restore ", name)
  }
} else {
  if (length(args) != 1L || !args[[1L]] %in% sources$package) stop("Unknown source package")
  row <- sources[sources$package == args[[1L]], ]
  name <- row$package
  matches <- function() {
    loc <- find.package(name, quiet = TRUE)
    if (!length(loc)) return(FALSE)
    desc <- read.dcf(file.path(loc, "DESCRIPTION"))
    if (package_version(desc[1L, "Version"]) != package_version(row$version)) return(FALSE)
    if (row$source != "GitHub") return(TRUE)
    "RemoteSha" %in% colnames(desc) && unname(desc[1L, "RemoteSha"]) == sub(".*@", "", row$location)
  }
  if (!matches()) {
    options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 600L)
    message("Installing ", name, " ", row$version)
    if (row$source == "GitHub") {
      remotes::install_github(row$location, dependencies = FALSE, upgrade = "never", build_vignettes = FALSE)
    } else if (row$source == "CRAN") {
      remotes::install_version(name, version = row$version, repos = row$location,
                               dependencies = FALSE, upgrade = "never")
    } else {
      utils::install.packages(row$location, repos = NULL, type = "source")
    }
    if (!matches()) stop("Could not install the recorded version of ", name)
  }
}
