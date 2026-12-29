# Rebuilds the help pages, README.md and the examples vignette (vignettes/didintR.Rmd, from
# didintR.Rmd.orig). The examples vignette is computed here and not when the package is checked,
# because its data are read from the internet. The packages roxygen2, ragg and magick are needed.
# From the package folder:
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
unlink(Sys.glob("vignettes/didintR-*.png"))
owd <- setwd("vignettes")
knitr::knit("didintR.Rmd.orig", "didintR.Rmd", quiet = TRUE, envir = globalenv())
setwd(owd)
rmarkdown::render("README.Rmd", output_options = list(html_preview = FALSE), quiet = TRUE, envir = globalenv())

# The figures are stored with 256 colours (in sRGB, or they come out darker), which more than halves their size: with full colours
# R CMD check gives a note that the installed package is larger than 5 MB
if (requireNamespace("magick", quietly = TRUE)) {
  for (file in Sys.glob(c("vignettes/didintR-*.png", "man/figures/README-*.png"))) {
    image <- magick::image_quantize(magick::image_read(file), max = 256, colorspace = "sRGB", dither = FALSE)
    magick::image_write(image, file, format = "png8")
  }
} else {
  warning("Install the package magick and run this again: without it R CMD check gives a note on the size of the package.")
}
