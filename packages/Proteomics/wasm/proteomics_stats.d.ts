/* tslint:disable */
/* eslint-disable */

/**
 * Two-sided Student t p-values, `2 * pt(-abs(t), df)`, elementwise; NaN where t or df is.
 */
export function studentTTwoSided(t: Float64Array, df: Float64Array): Float64Array;

/**
 * Group 2 vs group 1, the first `n_group1` samples: limma's `lmFit` + `eBayes`, or DEqMS's
 * `spectraCounteBayes` when `counts` (one peptide count per protein) is not empty. Returns
 * logFC, p-values and BH-adjusted p-values, concatenated; NaN where a protein is untested.
 */
export function twoGroupDE(expr: Float64Array, n_samples: number, n_group1: number, counts: Float64Array): Float64Array;

/**
 * vsn's `justvsn`: glog2 values of raw (linear) intensities, `n_samples` per row.
 */
export function vsn(x: Float64Array, n_samples: number): Float64Array;

export type InitInput = RequestInfo | URL | Response | BufferSource | WebAssembly.Module;

export interface InitOutput {
    readonly memory: WebAssembly.Memory;
    readonly studentTTwoSided: (a: number, b: number, c: number, d: number) => [number, number];
    readonly twoGroupDE: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly vsn: (a: number, b: number, c: number) => [number, number, number, number];
    readonly __wbindgen_externrefs: WebAssembly.Table;
    readonly __wbindgen_malloc: (a: number, b: number) => number;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
    readonly __externref_table_dealloc: (a: number) => void;
    readonly __wbindgen_start: () => void;
}

export type SyncInitInput = BufferSource | WebAssembly.Module;

/**
 * Instantiates the given `module`, which can either be bytes or
 * a precompiled `WebAssembly.Module`.
 *
 * @param {{ module: SyncInitInput }} module - Passing `SyncInitInput` directly is deprecated.
 *
 * @returns {InitOutput}
 */
export function initSync(module: { module: SyncInitInput } | SyncInitInput): InitOutput;

/**
 * If `module_or_path` is {RequestInfo} or {URL}, makes a request and
 * for everything else, calls `WebAssembly.instantiate` directly.
 *
 * @param {{ module_or_path: InitInput | Promise<InitInput> }} module_or_path - Passing `InitInput` directly is deprecated.
 *
 * @returns {Promise<InitOutput>}
 */
export default function __wbg_init (module_or_path?: { module_or_path: InitInput | Promise<InitInput> } | InitInput | Promise<InitInput>): Promise<InitOutput>;
