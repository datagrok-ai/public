# limma (TypeScript port)

Moderated t-test from Bioconductor **limma 3.68**, staged here for a later move into
`@datagrok-libraries/sci-comp` (`src/stats/`). It follows that library's rules so it can
be moved as-is: no `datagrok-api` imports, `Float64Array` vectors, NaN for a missing value.

| TS | R |
|---|---|
| `lmFit(expr, nSamples, design)` | `lmFit(M, design)` — the unweighted `lm.series` path, with a per-gene fit on observed samples |
| `squeezeVar(s2, df)` | `squeezeVar(var, df)` with `legacy = NULL`: `fitFDist` when all df are equal, `fitFDistUnequalDF1` when missing values make them differ |
| `eBayes(fit)` | `eBayes(fit)` with `trend = FALSE, robust = FALSE`; no B-statistic (`lods`) |
| `topTable(fit, coef)` | `topTable(fit, coef, number = Inf, sort.by = 'none')`: logFC, t, P.Value, adj.P.Val |
| `adjustBH(p)` | `p.adjust(p, 'BH')` |
| `optimize(f, lo, hi)` | `optimize()` (Brent `fmin`), step for step |
| `logmdigamma`, `trigammaInverse` | `statmod::logmdigamma`, `limma::trigammaInverse` |

## Validation against R

`tools/limma-validation/validate.sh` builds the inputs, runs R limma and this port on each,
and fails if any output differs from R by more than 1e-9 relative. The inputs are the HYE
spike-in (`files/demo/spectronaut-hye-mix.tsv`, log2 PG.IBAQ, 4 vs 4) with and without its
missing values, plus synthetic 300- and 20,000-gene matrices that include genes missing a
whole group, genes with one observation, and genes with zero residual df.

| Input | Path through `squeezeVar` | Worst relative error |
|---|---|---|
| HYE, 93 proteins, 7 with missing values | `fitFDistUnequalDF1` | 2.2e-13 |
| HYE, 86 complete proteins | `fitFDist` | 2.2e-13 |
| Synthetic, 300 × 6, 20% missing | `fitFDistUnequalDF1` | 6.1e-11 |
| Synthetic, 20,000 × 12, 15% missing | `fitFDistUnequalDF1` | 1.8e-10 (p ≈ 6e-18) |
| Synthetic, 20,000 × 6, complete | `fitFDist` | 6.8e-12 |

## Moving to sci-comp

- `studentTTwoSided` should replace `distributions.studentTTwoTail` there.
  That function computes `2 * (1 - cdf)`, so it returns exactly 0 for p below about 1e-16
  (5 of 20,000 genes in the synthetic set) and has a relative error of about 1e-8 elsewhere,
  which comes from jstat's `ibeta` tolerance.
- `lgamma` can become `distributions.gammaln`, because jstat's value matches R to 1e-16.
  The other special functions (digamma, trigamma, tetragamma) are not in sci-comp yet.
- `adjustBH` belongs next to `multiple-comparison/bonferroni.ts`.
- The R scripts in `tools/limma-validation/` become the fixture generator for
  `__tests__/fixtures/limma-*.json`.
