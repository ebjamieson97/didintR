# Rebuilds the help pages, README.md and the examples vignette (vignettes/didint.Rmd, from
# didint.Rmd.orig). The examples vignette is computed here and not when the package is checked,
# because its data are read from the internet. From the package folder:
#   Rscript dev/build_docs.R [path of a local copy of merit.csv, to use instead of the download]
local_copy <- commandArgs(TRUE)[1]
roxygen2::roxygenise(".", load_code = "source")

lib <- tempfile("lib")
dir.create(lib)
install.packages(".", lib = lib, repos = NULL, type = "source", quiet = TRUE)
.libPaths(c(lib, .libPaths()))
if (!is.na(local_copy)) {
  local_copy <- normalizePath(local_copy)
  read.csv <- function(file, ...) utils::read.csv(if (grepl("^https.*/merit[.]csv$", file)) local_copy else file, ...)
}

# The figures are kept next to the vignette: pkgdown breaks the links to figures in a subfolder.
unlink(Sys.glob("vignettes/didint-*.png"))
owd <- setwd("vignettes")
knitr::knit("didint.Rmd.orig", "didint.Rmd", quiet = TRUE, envir = globalenv())
setwd(owd)
rmarkdown::render("README.Rmd", output_options = list(html_preview = FALSE), quiet = TRUE, envir = globalenv())
