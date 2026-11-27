# Runs the vignette on the full data and saves its output as interferon.Rmd.
# From the package folder, with the files of GSE96583 (batch 2) in KANG_DIR:
#   KANG_DIR=/path/to/GSE96583 Rscript vignettes/precompile.R
old <- setwd("vignettes")
knitr::knit("interferon.Rmd.orig", "interferon.Rmd")
setwd(old)
