# Usage: Rscript vsn-reference.R <matrix.csv> <out.json> — vsn::justvsn of 2^(s1..sN), the raw
# intensities behind a log2 matrix from hye-matrix.R; missing stays missing.
suppressMessages({library(vsn); library(jsonlite)})
a <- commandArgs(TRUE)
d <- read.csv(a[1], check.names=FALSE)
x <- 2^as.matrix(d[, grep("^s[0-9]+$", names(d))])
h <- justvsn(x)
write_json(list(nSamples=ncol(x), x=as.vector(t(x)), h=as.vector(t(h))), a[2], digits=NA, na="null")
