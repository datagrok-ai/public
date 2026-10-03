# Usage: Rscript reference.R <matrix.csv> <nGroup1> <out.json>
suppressMessages({library(limma); library(jsonlite)})
a <- commandArgs(TRUE)
d <- read.csv(a[1], check.names=FALSE)
m <- as.matrix(d[, grep("^s[0-9]+$", names(d))])
n1 <- as.integer(a[2])
group <- factor(c(rep("g1", n1), rep("g2", ncol(m) - n1)), levels=c("g1","g2"))
fit <- eBayes(lmFit(m, model.matrix(~group)))
tt <- topTable(fit, coef=2, number=Inf, sort.by="none")
na <- function(x) { x <- as.numeric(x); x[!is.finite(x)] <- NA; x }
write_json(list(
  dfPrior=fit$df.prior, s2Prior=fit$s2.prior,
  coef=na(fit$coefficients[,2]), intercept=na(fit$coefficients[,1]),
  stdevUnscaled=na(fit$stdev.unscaled[,2]), sigma=na(fit$sigma), dfResidual=na(fit$df.residual),
  s2Post=na(fit$s2.post), dfTotal=na(fit$df.total), t=na(tt$t), pValue=na(tt$P.Value), adjPValue=na(tt$adj.P.Val)
), a[3], digits=NA, na="null", auto_unbox=TRUE)
