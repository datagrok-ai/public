# Usage: Rscript loess-reference.R <out.json> — R loess fits on smooth, tied and near-singular inputs.
suppressMessages(library(jsonlite)); set.seed(5); cases <- list()
mk <- function(x, y, span = 0.75, degree = 2)
  list(x = x, y = y, span = span, degree = degree,
       fit = as.numeric(suppressWarnings(fitted(loess(y ~ x, span = span, degree = degree)))))
x <- runif(300); cases[[1]] <- mk(x, sin(6 * x) + rnorm(300, 0, .3))
cnt <- pmax(1, round(rexp(3000, 1 / 6))); cases[[2]] <- mk(log2(cnt), log(0.02 + 0.2 / cnt) + rnorm(3000))
cnt <- pmax(1, round(rexp(20000, 1 / 4))); cases[[3]] <- mk(log2(cnt), -3 - 0.5 * log2(cnt) + rnorm(20000))
x <- rnorm(150); cases[[4]] <- mk(x, x^2 + rnorm(150), span = 0.4, degree = 1)
x <- rep(c(0, 1, 2, 3), each = 10); cases[[5]] <- mk(x, x + rnorm(40))   # pseudo-inverse
cnt <- c(rep(1, 500), rep(2, 300), rep(3, 50), 8); cases[[6]] <- mk(log2(cnt), rnorm(851))
write_json(cases, commandArgs(TRUE)[1], digits = NA, auto_unbox = TRUE)
