# Statistics (limma, DEqMS, vsn, Spectronaut t-test)

limma, DEqMS and vsn come from Crux's clean-room MIT crates `moderated`, `deqms` and `vsn`,
compiled to wasm from `../../wasm-src/` (see `../../CREDITS.md`). The wasm exports three
functions; matrices are proteins × samples, row-major, NaN for a missing value:

| wasm | R |
|---|---|
| `twoGroupDE(expr, nSamples, nGroup1, counts)` | `lmFit` + `eBayes` + `topTable(coef = 2, sort.by = 'none')` on `~group`, or with `counts` `DEqMS::spectraCounteBayes` + `outputResult`: logFC, p-value and BH-adjusted p-value, concatenated |
| `vsn(x, nSamples)` | `vsn::justvsn(x)`: glog2 of raw intensities |
| `studentTTwoSided(t, df)` | `2 * pt(-abs(t), df)` |

`de-solve.ts` is the two-group entry point, `welch-linear.ts` Spectronaut's Candidates test
(its p-values from `studentTTwoSided`), `wasm.ts` the loader.

## Differences from R

- **DEqMS with zero-df proteins.** `spectraCounteBayes` pairs `fitted(loess)` with the
  proteins by position. loess drops proteins without residual df, so in R, when one exists,
  every later protein gets another protein's trend value. On the 20,000-protein synthetic set
  this changed 84% of the p-values by more than 1%. The plugin gives each protein its own trend
  value (`DeqmsOpts { recycle_fitted: false }`), and proteins with no residual df stay untested.

## Validation against R

`tools/stats-validation/validate.sh` builds the inputs, runs R and the wasm on each, and fails
if limma or DEqMS differs from R by more than 1e-8 relative, or vsn by more than 1e-6 glog2.
The DE inputs are the HYE spike-in (`files/demo/spectronaut-hye-mix.tsv`, log2 PG.IBAQ, 4 vs
4, distinct peptides per protein as the DEqMS count) with and without its missing values, and
synthetic 300- and 20,000-protein matrices with proteins missing a whole group, proteins with
one observation, and proteins with no residual df. The DEqMS reference is R DEqMS on the
proteins that have residual df (see above).

| Input | limma | DEqMS | vsn (glog2) |
|---|---|---|---|
| HYE, 93 proteins, 7 with missing values | 7.7e-13 | 2.1e-13 | |
| HYE, 86 complete proteins | 7.7e-13 | 2.2e-13 | |
| Synthetic, 300 × 6, 20% missing | 1.4e-12 | 4.9e-13 | |
| Synthetic, 20,000 × 12, 15% missing | 2.9e-9 | 4.9e-13 | 5.2e-9 |
| Synthetic, 20,000 × 6, complete | 8.5e-11 | 2.2e-13 | 9.2e-11 |

limma's worst case is its prior with missing values (unequal residual df), whose fit is an
optimizer's optimum; Crux documents the same estimator at 3e-9. vsn is an L-BFGS-B optimum as
well: on the 93-protein HYE matrix the stopping tolerance alone leaves the wasm and R 4e-3
glog2 apart, so the check uses the 20,000-protein sets.

With `SPECTRONAUT_REPORT` and `SPECTRONAUT_CANDIDATES` set, it also recomputes every
comparison of a Candidates export from its Report. On Cytokinetics' 45-comparison export
(382,840 tests) the worst p- and q-value is 3.6e-5 relative off, the precision of
Spectronaut's float32 export.
