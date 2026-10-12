# Statistics ports (limma, DEqMS, loess)

TypeScript ports of Bioconductor **limma 3.68**, **DEqMS 1.30** and the 1-D path of R's
**loess**, staged here for a later move into `@datagrok-libraries/sci-comp` (`src/stats/`).
They follow that library's rules so they can be moved as-is: no `datagrok-api` imports,
`Float64Array` vectors, NaN for a missing value.

| TS | R |
|---|---|
| `lmFit(expr, nSamples, design)` | `limma::lmFit(M, design)`: the unweighted `lm.series` path, fitting each gene on its observed samples |
| `squeezeVar(s2, df)` | `limma::squeezeVar(var, df)` with `legacy = NULL`: `fitFDist` when all df are equal, `fitFDistUnequalDF1` when missing values make them differ |
| `eBayes(fit, pValueCoefs?)` | `limma::eBayes(fit)` with `trend = FALSE, robust = FALSE`; no B-statistic (`lods`); p-values only for `pValueCoefs` when given |
| `topTable(fit, coef)` | `limma::topTable(fit, coef, number = Inf, sort.by = 'none')`: logFC, t, P.Value, adj.P.Val |
| `spectraCountEBayes(fit, counts, pValueCoefs?)` | `DEqMS::spectraCounteBayes(fit)` with `fit.method = 'loess'`; p-values only for `pValueCoefs` when given |
| `spectraCountTable(fit, coef)` | the `sca.t`, `sca.P.Value` and `sca.adj.pval` columns of `DEqMS::outputResult` |
| `loessFitted(x, y, {span, degree, cell})` | `fitted(loess(y ~ x))`: interpolating k-d tree surface, gaussian family |
| `adjustBH(p)` | `p.adjust(p, 'BH')` |
| `optimize(f, lo, hi)` | `optimize()` (Brent `fmin`), step for step |
| `logmdigamma`, `trigammaInverse` | `statmod::logmdigamma`, `limma::trigammaInverse` |

## Differences from R

- **DEqMS with zero-df proteins.** `spectraCounteBayes` pairs `fitted(loess)` with the
  proteins by position. loess drops proteins without residual df, so in R, when one exists,
  every later protein gets another protein's trend value. On the 20,000-protein synthetic set
  this changed 84% of the p-values by more than 1%. The port gives each protein its own trend
  value, and proteins with no residual df stay untested.
- **DEqMS with a zero variance.** R stops inside `loess` on `log(0)`. The port throws an error
  that says so. A constant protein rarely reaches this: rounding leaves it a variance near
  1e-15, and R and the port compute slightly different rounding values. Such a protein is a
  far outlier in the log-variance trend, so on data that contains one, R and the port agree
  less closely than the table below shows.

## Validation against R

`tools/stats-validation/validate.sh` builds the inputs, runs R and the ports on each, and
fails if any output differs from R by more than 1e-9 relative. The DE inputs are the HYE
spike-in (`files/demo/spectronaut-hye-mix.tsv`, log2 PG.IBAQ, 4 vs 4, distinct peptides per
protein as the DEqMS count) with and without its missing values. They also include synthetic
300- and 20,000-protein matrices with proteins missing a whole group, proteins with one
observation, and proteins with no residual df. The DEqMS reference is R DEqMS on the proteins
that have residual df (see above). The loess inputs include heavily tied x and
neighbourhoods where R falls back to its pseudo-inverse.

| Input | limma worst error | DEqMS worst error |
|---|---|---|
| HYE, 93 proteins, 7 with missing values | 2.2e-13 | 2.2e-13 |
| HYE, 86 complete proteins | 2.2e-13 | 2.2e-13 |
| Synthetic, 300 × 6, 20% missing | 2.4e-12 | 3.8e-13 |
| Synthetic, 20,000 × 12, 15% missing | 5.6e-10 | 1.3e-10 |
| Synthetic, 20,000 × 6, complete | 1.0e-10 | 1.0e-10 |
| loess, six cases (n = 40 to 20,000) | 9.3e-13 | |

## Moving to sci-comp

- `studentTTwoSided` should replace sci-comp's `distributions.studentTTwoTail`.
  That function computes `2 * (1 - cdf)`, so it returns exactly 0 for p below about 1e-16
  (5 of 20,000 genes in the synthetic set) and has a relative error of about 1e-8 elsewhere,
  which comes from jstat's `ibeta` tolerance.
- `lgamma` can become `distributions.gammaln`, because jstat's value matches R to 1e-16.
  The other special functions (digamma, trigamma, tetragamma) are not in sci-comp yet.
- `adjustBH` belongs next to `multiple-comparison/bonferroni.ts`.
- `loess.ts` carries the AT&T dloess notice it is derived from.
  limma is GPL (≥ 2) and DEqMS LGPL. The ports were written from their R sources, so they are
  GPL-3.0 (`SPDX` headers, `CREDITS.md`) and cannot move into the MIT-licensed sci-comp as
  they are. Moving them needs a GPL sub-library, or a reimplementation from the papers.
- The R scripts in `tools/stats-validation/` become the fixture generator for
  `__tests__/fixtures/*.json`.
