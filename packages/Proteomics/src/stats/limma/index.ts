// SPDX-License-Identifier: GPL-3.0-only
// Translated from limma (see the files it re-exports).
// Licensed under GPL-3.0, not the repository MIT license: see CREDITS.md and LICENSES/GPL-3.0.txt.
export {lmFit} from './lm-fit';
export type {LmFit} from './lm-fit';
export {squeezeVar, fitFDist, fitFDistUnequalDF1} from './squeeze-var';
export type {VariancePrior, SqueezedVariances} from './squeeze-var';
export {eBayes, topTable, adjustBH} from './ebayes';
export type {EBayesFit, TopTable} from './ebayes';
