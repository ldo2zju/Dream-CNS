# Validate a supplied R installation against the package records for this release.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[[1L]] %in% c("bulk", "scrna")) {
  stop("Usage: Rscript --vanilla environment/check.R bulk|scrna")
}
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
records <- read.delim(file.path(dirname(normalizePath(script)), paste0(args[[1L]], "-R-versions.tsv")),
                      stringsAsFactors = FALSE, na.strings = "", check.names = FALSE)
issues <- character()
if (getRversion() != "4.4.3") {
  issues <- c(issues, paste("Expected R 4.4.3; found", getRversion()))
}
for (i in seq_len(nrow(records))) {
  row <- records[i, ]
  loc <- find.package(row$package, quiet = TRUE)
  if (!length(loc)) {
    issues <- c(issues, paste(row$package, "is missing"))
    next
  }
  info <- read.dcf(file.path(loc, "DESCRIPTION"))
  if (package_version(info[1L, "Version"]) != package_version(row$version)) {
    issues <- c(issues, paste(row$package, "expected", row$version, "found", info[1L, "Version"]))
  }
  if (!is.na(row$github_commit)) {
    commit <- if ("RemoteSha" %in% colnames(info)) info[1L, "RemoteSha"] else ""
    if (!identical(unname(commit), row$github_commit)) {
      issues <- c(issues, paste(row$package, "expected commit", row$github_commit, "found", commit))
    }
  }
  if (row$usage == "direct" && !requireNamespace(row$package, quietly = TRUE)) {
    issues <- c(issues, paste(row$package, "namespace could not be loaded"))
  }
}
if (length(issues)) stop(paste(issues, collapse = "\n"))
cat(sprintf("PASS: R %s, %s environment; %d versions checked and %d directly used namespaces loaded.\n",
            getRversion(), args[[1L]], nrow(records), sum(records$usage == "direct")))
