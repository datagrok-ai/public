/* tslint:disable */
/* eslint-disable */

/**
 * directLFQ protein intensities of a search engine's long-form report.
 */
export class Lfq {
    private constructor();
    free(): void;
    [Symbol.dispose](): void;
    /**
     * The report's per-protein annotation columns found (gene names, organisms).
     */
    readonly annotationNames: string[];
    /**
     * Each annotation's first value per protein, annotation after annotation.
     */
    readonly annotations: string[];
    /**
     * The report format directLFQ recognized (its `intable_config.yaml` name).
     */
    readonly inputType: string;
    /**
     * proteins × samples, row-major, linear scale, NaN for no value.
     */
    readonly intensities: Float64Array;
    readonly proteins: string[];
    /**
     * Each sample's R.Condition / R.Replicate (Spectronaut), else empty.
     */
    readonly sampleConditions: string[];
    readonly sampleReplicates: string[];
    readonly samples: string[];
}

/**
 * ComBat (neuroCombat's empirical Bayes, parametric or not) on log2 intensities, row-major
 * proteins × samples with NaN for missing: one `batch` label per sample, and `group` (one label
 * per sample, or empty) protected as a categorical covariate. A protein with no value in some
 * batch is returned unchanged. neuroCombat needs complete rows, so a missing value is filled
 * for the fit with its batch × group mean (else its batch mean) and is missing again in the
 * result.
 */
export function combat(expr: Float64Array, n_samples: number, batch: string[], group: string[], parametric: boolean): Float64Array;

/**
 * directLFQ (`run_lfq` with its defaults) on a delimited report (`sep`: a tab or a comma),
 * its format recognized from its columns.
 */
export function directLfq(text: string, sep: string): Lfq;

/**
 * Nelson's eight run rules on standardized points z = (x − center) / σ: rule k's signal at
 * point i is element `k * z.len() + i` (1 = signals).
 */
export function nelsonRules(z: Float64Array): Uint8Array;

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
    readonly __wbg_lfq_free: (a: number, b: number) => void;
    readonly combat: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly directLfq: (a: number, b: number, c: number) => [number, number, number];
    readonly lfq_annotationNames: (a: number) => [number, number];
    readonly lfq_annotations: (a: number) => [number, number];
    readonly lfq_inputType: (a: number) => [number, number];
    readonly lfq_intensities: (a: number) => [number, number];
    readonly lfq_proteins: (a: number) => [number, number];
    readonly lfq_sampleConditions: (a: number) => [number, number];
    readonly lfq_sampleReplicates: (a: number) => [number, number];
    readonly lfq_samples: (a: number) => [number, number];
    readonly nelsonRules: (a: number, b: number) => [number, number];
    readonly studentTTwoSided: (a: number, b: number, c: number, d: number) => [number, number];
    readonly twoGroupDE: (a: number, b: number, c: number, d: number, e: number, f: number) => [number, number, number, number];
    readonly vsn: (a: number, b: number, c: number) => [number, number, number, number];
    readonly __wbindgen_malloc: (a: number, b: number) => number;
    readonly __wbindgen_realloc: (a: number, b: number, c: number, d: number) => number;
    readonly __wbindgen_externrefs: WebAssembly.Table;
    readonly __externref_table_alloc: () => number;
    readonly __externref_table_dealloc: (a: number) => void;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
    readonly __externref_drop_slice: (a: number, b: number) => void;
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
