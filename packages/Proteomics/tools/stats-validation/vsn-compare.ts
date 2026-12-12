// vsn through the wasm vs R's vsn::justvsn on the same raw intensities (vsn-reference.R).
// The fit is an L-BFGS-B optimum, so the two agree to the optimizer's stopping tolerance, not
// to rounding: the check is the largest difference in glog2 units.
import * as fs from 'fs';
import {stats} from './wasm-node';

const ref = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
const x = Float64Array.from(ref.x, (v: number | null) => v ?? NaN);
const t0 = performance.now();
const h = stats.vsn(x, ref.nSamples);
const ms = performance.now() - t0;
let worst = 0; let naMismatch = 0;
ref.h.forEach((r: number | null, i: number) => {
  if ((r === null) !== !Number.isFinite(h[i])) naMismatch++;
  else if (r !== null) worst = Math.max(worst, Math.abs(h[i] - r));
});
console.log(`vsn: ${x.length / ref.nSamples} proteins x ${ref.nSamples} samples, ${ms.toFixed(0)} ms; ` +
  `max |wasm - R| ${worst.toExponential(2)} glog2${naMismatch ? `  NA MISMATCH ${naMismatch}` : ''}`);
if (naMismatch || !(worst < 1e-6)) process.exit(1);
