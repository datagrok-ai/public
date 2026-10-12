# Proteomics — Third-Party Code

Most of the `@datagrok/proteomics` source is MIT-licensed under the repo-wide
[`LICENSE.md`](../../LICENSE.md). The statistics listed below are TypeScript translations of
GPL/LGPL R code. They are licensed under **GPL-3.0** ([`LICENSES/GPL-3.0.txt`](LICENSES/GPL-3.0.txt)),
and each file carries an `SPDX-License-Identifier: GPL-3.0-only` header.

**Important licensing note:** the GPL-3.0 files are bundled into the plugin, so the published
Proteomics plugin artifact is effectively redistributable under GPL-3.0 terms. Copyleft
obligations apply to anyone who redistributes the bundled plugin. This follows the same model
as the Metabolic Graph plugin, which bundles GPL-3.0 `glpk.js`. The GPL places no conditions
on running the plugin. Serving its bundle to browsers conveys object code, for which the
corresponding source is this public repository.

---

## Translated into the plugin source (GPL-3.0)

### limma (3.68)

Linear models and empirical Bayes moderated statistics for differential expression.
`src/stats/limma/lm-fit.ts`, `squeeze-var.ts`, `ebayes.ts` and parts of `special-functions.ts`
translate `lmFit`, `squeezeVar`/`fitFDist`, `eBayes`/`topTable` and `trigammaInverse`.

- Upstream: https://bioinf.wehi.edu.au/limma/ (Bioconductor)
- Authors: Gordon Smyth, with contributions from Yifang Hu, Matthew Ritchie, Belinda Phipson,
  Aaron Lun, Yunshun Chen, Lizhong Chen and others (see the package DESCRIPTION)
- License: **GPL (>= 2)**, used here under GPL-3.0
- Reference: Smyth GK (2004). Linear models and empirical Bayes methods for assessing
  differential expression in microarray experiments. *Stat Appl Genet Mol Biol* 3(1), Article 3.

### DEqMS (1.30)

Peptide-count-aware variance moderation for mass-spectrometry proteomics.
`src/stats/deqms.ts` translates `spectraCounteBayes` and the `sca.*` columns of `outputResult`.

- Upstream: https://bioconductor.org/packages/DEqMS
- Author: Yafeng Zhu
- License: **LGPL**, used here under GPL-3.0 (the LGPL permits relicensing under the GPL)
- Reference: Zhu Y et al. (2020). DEqMS: a method for accurate variance estimation in
  differential protein expression analysis. *Mol Cell Proteomics* 19(6), 1047–1057.

### statmod (1.5)

`logmdigamma` in `src/stats/limma/special-functions.ts`.

- Upstream: https://CRAN.R-project.org/package=statmod
- Authors: Gordon Smyth, Lizhong Chen, with contributions from Yifang Hu, Peter Dunn,
  Belinda Phipson and Yunshun Chen
- License: **GPL-2 | GPL-3**, used here under GPL-3.0

### R `stats::optimize`

`src/stats/limma/optimize.ts` follows R's `src/library/stats/src/optimize.c` (Brent's `fmin`)
step for step, so limma's prior-df estimate matches R.

- Upstream: https://www.r-project.org
- Authors: R Core Team
- License: **GPL (>= 2)**, used here under GPL-3.0

## Derived under a permissive license

### dloess (Cleveland, Grosse and Shyu)

`src/stats/loess.ts` follows the 1-D path of the dloess Fortran that R's `loess` ships. The
file reproduces the required notice:

> Copyright (c) 1989, 1992 by AT&T. Permission to use, copy, modify, and distribute this
> software for any purpose without fee is hereby granted, provided that this entire notice is
> included in all copies of any software which is or includes a copy or modification of this
> software and in all copies of the supporting documentation for such software.
