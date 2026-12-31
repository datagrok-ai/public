/* tslint:disable */
/* eslint-disable */

/**
 * Runs `name` on an Arrow IPC table with `paramsJson`; `optsJson` as crux-wasm's `callFn`
 * (`{"bind": {...}, "carry", "strict"}`). Returns an Arrow IPC stream.
 */
export function callFn(name: string, arrow_ipc: Uint8Array, params_json: string, opts_json?: string | null): Uint8Array;

/**
 * [`call_fn`] on a table given as JSON columns (`[[name, [values...]], ...]`), for callers
 * without Arrow. Returns `{"names": [...], "types": [...], "columns": [[...], ...]}` (JSON); a
 * non-finite float is `null`.
 */
export function callFnColumns(name: string, columns_json: string, params_json: string, opts_json?: string | null): string;

/**
 * Every function's spec: `{"crux_fn_version", "functions": [...]}` (JSON).
 */
export function fnList(): string;

export function start(): void;

export type InitInput = RequestInfo | URL | Response | BufferSource | WebAssembly.Module;

export interface InitOutput {
    readonly memory: WebAssembly.Memory;
    readonly callFn: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly callFnColumns: (a: number, b: number, c: number, d: number, e: number, f: number, g: number, h: number) => [number, number, number, number];
    readonly fnList: () => [number, number];
    readonly start: () => void;
    readonly __wbindgen_free: (a: number, b: number, c: number) => void;
    readonly __wbindgen_malloc: (a: number, b: number) => number;
    readonly __wbindgen_realloc: (a: number, b: number, c: number, d: number) => number;
    readonly __wbindgen_externrefs: WebAssembly.Table;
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
