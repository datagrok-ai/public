// The statistics wasm for these Node scripts: instantiated synchronously from wasm/, since
// src/stats/wasm.ts resolves the binary from a browser script URL.
import * as fs from 'fs';
import * as path from 'path';
import * as wasm from '../../wasm/proteomics_stats.js';

wasm.initSync({module: fs.readFileSync(path.join(__dirname, '../../wasm/proteomics_stats_bg.wasm'))});
export const stats = wasm;
