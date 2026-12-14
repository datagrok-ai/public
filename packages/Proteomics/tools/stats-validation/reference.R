# Usage: Rscript reference.R <matrix.csv> <nGroup1> <out.json>
# R limma (lmFit + eBayes + topTable) and DEqMS (spectraCounteBayes + outputResult) on the
# s1..sN columns, DEqMS using the `count` column as the peptide count.
suppressMessages({library(limma); library(DEqMS); library(jsonlite)})
a <- commandArgs(TRUE)
d <- read.csv(a[1], check.names=FALSE)
m <- as.matrix(d[, grep("^s[0-9]+$", names(d))])
rownames(m) <- seq_len(nrow(m))
n1 <- as.integer(a[2])
group <- factor(c(rep("g1", n1), rep("g2", ncol(m) - n1)), levels=c("g1","g2"))
design <- model.matrix(~group)
fit <- eBayes(lmFit(m, design))
tt <- topTable(fit, coef=2, number=Inf, sort.by="none")
na <- function(x) { x <- as.numeric(x); x[!is.finite(x)] <- NA; x }

# DEqMS pairs fitted(loess) with genes by position, but loess drops genes without residual
# df, which shifts every later gene onto another gene's trend. The reference is therefore
# DEqMS run on the genes that have residual df, mapped back; the others stay NA.
keep <- fit$df.residual > 0
dq <- eBayes(lmFit(m[keep, , drop=FALSE], design))
dq$count <- d$count[keep]
dq <- spectraCounteBayes(dq)
out <- outputResult(dq, coef_col=2)
idx <- as.integer(out$gene)
sca <- function(v) { r <- rep(NA_real_, nrow(m)); r[idx] <- v; na(r) }
s2PriorFull <- rep(NA_real_, nrow(m)); s2PriorFull[keep] <- dq$sca.priorvar

write_json(list(
  dfPrior=fit$df.prior, s2Prior=fit$s2.prior,
  coef=na(fit$coefficients[,2]), intercept=na(fit$coefficients[,1]),
  stdevUnscaled=na(fit$stdev.unscaled[,2]), sigma=na(fit$sigma), dfResidual=na(fit$df.residual),
  s2Post=na(fit$s2.post), dfTotal=na(fit$df.total), t=na(tt$t), pValue=na(tt$P.Value), adjPValue=na(tt$adj.P.Val),
  deqms=list(dfPrior=dq$sca.dfprior, s2Prior=na(s2PriorFull), t=sca(out$sca.t),
    pValue=sca(out$sca.P.Value), adjPValue=sca(out$sca.adj.pval))
), a[3], digits=NA, na="null", auto_unbox=TRUE)
