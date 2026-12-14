# Proteomics — Third-Party Code

The `@datagrok/proteomics` source is MIT-licensed under the repo-wide
[`LICENSE.md`](../../LICENSE.md).

## Statistics wasm

Differential expression (limma, DEqMS), vsn normalization and the Student t p-values of the
Spectronaut t-test run in `wasm/proteomics_stats_bg.wasm`, built from `wasm-src/`. It links
these crates of Crux (github.com/datagrok-ai/crux-core), all under permissive licenses:

| Crate | Implements | License |
|---|---|---|
| `moderated` | limma's linear models and empirical Bayes moderation (Smyth 2004) | MIT |
| `deqms` | DEqMS's peptide-count-dependent variance prior (Zhu et al. 2020) | MIT |
| `vsn` | Variance-stabilizing normalization (Huber et al. 2002) | MIT |
| `loess` | R's `loess`, ported from netlib dloess (Cleveland, Grosse and Shyu) | AT&T dloess notice |
| `scipy`, `statsmodels`, `lapack`, `pocketfft`, `pycompat` | Ports of SciPy, statsmodels, LAPACK/BLAS, pocketfft and NumPy routines | BSD-3-Clause |

`moderated`, `deqms` and `vsn` are clean-room implementations: written from the methods'
papers and documentation, with the Bioconductor packages used only as black-box references
for testing, so no limma, DEqMS or vsn source code is in the plugin.

The notices these licenses require ship with the binary in
[`wasm/NOTICE`](wasm/NOTICE) (copied to `dist/NOTICE`).

### References

- Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential
  expression in microarray experiments. *Stat Appl Genet Mol Biol* 3(1), Article 3.
- Zhu Y et al. (2020). DEqMS: a method for accurate variance estimation in differential
  protein expression analysis. *Mol Cell Proteomics* 19(6), 1047–1057.
- Huber W, von Heydebreck A, Sültmann H, Poustka A, Vingron M (2002). Variance stabilization
  applied to microarray data calibration and to the quantification of differential expression.
  *Bioinformatics* 18 Suppl 1, S96–S104.
