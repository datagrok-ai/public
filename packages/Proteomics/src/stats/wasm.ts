/**
 * The statistics wasm (`wasm-src/`, built into `wasm/`): limma, DEqMS and vsn from Crux's
 * clean-room MIT crates. Instantiated once per thread; the binary is emitted to `dist/` next to
 * the bundle, so it is resolved from the running script's URL: `_package.webRoot` is not set in
 * the test bundle, and a Web Worker has no package at all.
 */
import init from '../../wasm/proteomics_stats.js';
import * as wasm from '../../wasm/proteomics_stats.js';

export type StatsWasm = typeof wasm;

// document.currentScript is only set while the bundle first runs, so read it now.
const scriptUrl: string = typeof document !== 'undefined' && document.currentScript ?
  (document.currentScript as HTMLScriptElement).src : self.location.href;

let ready: Promise<StatsWasm> | undefined;

export function loadStats(): Promise<StatsWasm> {
  ready ??= init({module_or_path: new URL('proteomics_stats_bg.wasm', scriptUrl)}).then(() => wasm);
  return ready;
}
