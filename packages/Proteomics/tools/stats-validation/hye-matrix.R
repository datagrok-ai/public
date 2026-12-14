# Usage: Rscript hye-matrix.R <spectronaut-hye-mix.tsv> <out.csv> — protein x run log2(PG.IBAQ), mix A runs first,
# plus each protein's count of distinct peptides (the DEqMS covariate).
d <- read.delim(commandArgs(TRUE)[1], check.names=FALSE)
u <- unique(d[, c("R.FileName","R.Condition","PG.ProteinGroups","PG.Organisms","PG.IBAQ")])
runs <- unique(u[, c("R.FileName","R.Condition")]); runs <- runs[order(runs$R.Condition, runs$R.FileName),]
prots <- unique(u[, c("PG.ProteinGroups","PG.Organisms")])
m <- matrix(NA_real_, nrow(prots), nrow(runs))
for (j in seq_len(nrow(runs))) { s <- u[u$R.FileName==runs$R.FileName[j],]; m[match(s$PG.ProteinGroups, prots$PG.ProteinGroups), j] <- log2(s$PG.IBAQ) }
m[!is.finite(m)] <- NA
colnames(m) <- paste0("s", seq_len(ncol(m)))
peptides <- tapply(d$PEP.StrippedSequence, d$PG.ProteinGroups, function(p) length(unique(p)))
out <- data.frame(protein=prots$PG.ProteinGroups, organism=prots$PG.Organisms,
  count=as.integer(peptides[prots$PG.ProteinGroups]), m)
write.csv(out, commandArgs(TRUE)[2], row.names=FALSE)
cat("rows", nrow(m), "NA cells", sum(is.na(m)), "rows with NA", sum(rowSums(is.na(m))>0), "group sizes", table(runs$R.Condition), "\n")
