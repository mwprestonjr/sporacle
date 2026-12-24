# Install the CRAN packages in cran-packages.txt that the conda environment does
# not provide, or check that every package the project needs will load.
# Run from the project root:
#   Rscript install.R           install missing packages from cran-packages.txt
#   Rscript install.R --check   load every package in environment.yml and cran-packages.txt
args <- commandArgs(trailingOnly = TRUE)
repos <- "https://cloud.r-project.org"

strip <- function(lines) { lines <- trimws(sub("#.*$", "", lines)); lines[nzchar(lines)] }
cran_pkgs <- strip(readLines("cran-packages.txt"))

if ("--check" %in% args) {
  # Conda names are lower-case r-<name>; match them to installed R names ignoring case
  conda <- grep("^-\\s*r-", strip(readLines("environment.yml")), value = TRUE)
  conda <- sub("[=<>!].*$", "", sub("^-\\s*r-", "", conda))  # "- r-base=4.6" -> "base"
  conda <- setdiff(conda, "base")
  installed <- rownames(installed.packages())
  pkgs <- c(installed[match(tolower(conda), tolower(installed))], cran_pkgs)
  missing <- c(conda[is.na(pkgs[seq_along(conda)])], setdiff(cran_pkgs, installed))
  if (length(missing)) stop("Not installed: ", paste(missing, collapse = ", "))
  for (p in pkgs) suppressPackageStartupMessages(library(p, character.only = TRUE))
  cat("OK:", length(pkgs), "packages load\n")
  quit(save = "no")
}

# Without conda, non-interactive R won't create the personal library itself;
# do it when the first library is read-only. (A conda environment's library is writable.)
if (file.access(.libPaths()[1], 2) != 0) {
  user_lib <- Sys.getenv("R_LIBS_USER")
  dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(user_lib, .libPaths()))
}

missing <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = repos)

# conda-forge's Windows R ships the time-zone database in <env>/share/zoneinfo but
# doesn't point R at it, so date code warns "unknown timezone". Set TZDIR for this R.
zoneinfo <- normalizePath(file.path(R.home(), "..", "..", "share", "zoneinfo"), "/", mustWork = FALSE)
site <- file.path(R.home("etc"), "Renviron.site")
if (.Platform$OS.type == "windows" && dir.exists(zoneinfo) &&
    !dir.exists(file.path(R.home("share"), "zoneinfo")) && file.access(R.home("etc"), 2) == 0) {
  line <- paste0("TZDIR=", zoneinfo)
  if (!line %in% (if (file.exists(site)) readLines(site) else character())) {
    cat(line, "\n", sep = "", file = site, append = TRUE)
    message("Set ", line, " in ", site)
  }
}

# install.packages() only warns on failure, so check explicitly
failed <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(failed)) stop("Failed to install: ", paste(failed, collapse = ", "))
message("Installed into ", .libPaths()[1], ": ", paste(cran_pkgs, collapse = ", "))
