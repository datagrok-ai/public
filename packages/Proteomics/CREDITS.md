# Proteomics — Third-Party Code

The `@datagrok/proteomics` source is MIT-licensed under the repo-wide
[`LICENSE.md`](../../LICENSE.md).

## Statistics wasm

Differential expression (limma, DEqMS), vsn normalization, ComBat batch correction, the SPC
run rules, directLFQ protein quantification and the Student t p-values of the Spectronaut t-test
run in `wasm/proteomics_stats_bg.wasm`, built from `wasm-src/`. It links
these crates of Crux (github.com/datagrok-ai/crux-core), all under permissive licenses:

| Crate | Implements | License |
|---|---|---|
| `moderated` | limma's linear models and empirical Bayes moderation (Smyth 2004) | MIT |
| `deqms` | DEqMS's peptide-count-dependent variance prior (Zhu et al. 2020) | MIT |
| `vsn` | Variance-stabilizing normalization (Huber et al. 2002) | MIT |
| `neurocombat` | ComBat batch correction (Johnson et al. 2007), ported from neuroCombat 0.2.12 | MIT |
| `spc` | Nelson's run rules and control charts (Nelson 1984; Montgomery), clean-room | MIT |
| `directlfq` | directLFQ protein quantification (Ammar et al. 2023), ported from directLFQ 0.3.3; MaxLFQ from iq 2.0.1 | Apache-2.0, BSD-3-Clause |
| `rcompat` | R-compatible numerics (written clean-room; L-BFGS-B 2.1 ported), used by `moderated` | Apache-2.0, BSD-3-Clause |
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
- Johnson WE, Li C, Rabinovic A (2007). Adjusting batch effects in microarray expression data
  using empirical Bayes methods. *Biostatistics* 8(1), 118–127.
- Nelson LS (1984). The Shewhart control chart — tests for special causes. *J Qual Technol*
  16(4), 237–239.
- Ammar C, Schessner JP, Willems S, Michaelis AC, Mann M (2023). Accurate label-free
  quantification by directLFQ to compare unlimited numbers of proteomes. *Mol Cell Proteomics*
  22(7), 100581.
