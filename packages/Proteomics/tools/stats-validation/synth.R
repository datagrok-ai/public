# Usage: Rscript synth.R <out.csv> <nGenes> <n1> <n2> <naFrac> <seed>
a <- commandArgs(TRUE); set.seed(as.integer(a[6]))
G <- as.integer(a[2]); n1 <- as.integer(a[3]); n2 <- as.integer(a[4]); n <- n1 + n2
base <- rnorm(G, 22, 2); count <- pmax(1, round(rexp(G, 1 / 6)))
# Inverse-gamma variances whose scale falls with the peptide count, as DEqMS assumes.
sd <- sqrt((0.01 + 0.1 / count) / rgamma(G, 3, 3))
fc <- ifelse(runif(G) < 0.1, rnorm(G, 0, 1.5), 0)
m <- base + matrix(rnorm(G * n), G) * sd + outer(fc, c(rep(0, n1), rep(1, n2)))
naf <- as.numeric(a[5])
if (naf > 0) {
  m[matrix(runif(G * n) < naf, G)] <- NA
  m[1:5, 1:n1] <- NA                      # whole group 1 missing
  m[6:10, -1] <- NA                       # one observation only
  m[11:15, c(2:n1, (n1 + 2):n)] <- NA     # one per group: df = 0
}
colnames(m) <- paste0("s", 1:n)
write.csv(data.frame(protein=paste0("P", 1:G), count=count, m), a[1], row.names=FALSE)
