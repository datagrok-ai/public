import * as fs from 'fs';
import {stats} from './wasm-node';

const [csvPath, n1Str, refPath] = process.argv.slice(2);
const lines = fs.readFileSync(csvPath, 'utf8').trim().split('\n');
const header = lines[0].split(',').map((h) => h.replace(/"/g, ''));
const sCols = header.map((h, i) => (/^s\d+$/.test(h) ? i : -1)).filter((i) => i >= 0);
const countCol = header.indexOf('count');
const nS = sCols.length; const nG = lines.length - 1;
const expr = new Float64Array(nG * nS);
const counts = new Float64Array(nG);
for (let g = 0; g < nG; g++) {
  const f = lines[g + 1].split(',');
  for (let s = 0; s < nS; s++) expr[g * nS + s] = f[sCols[s]] === 'NA' ? NaN : parseFloat(f[sCols[s]]);
  counts[g] = parseFloat(f[countCol]);
}
const n1 = +n1Str;
const run = (c: Float64Array): [Float64Array, Float64Array, Float64Array, number] => {
  const t0 = performance.now();
  const out = stats.twoGroupDE(expr, nS, n1, c);
  return [out.slice(0, nG), out.slice(nG, 2 * nG), out.slice(2 * nG), performance.now() - t0];
};
const [logFC, pValue, adjPValue, limmaMs] = run(new Float64Array(0));
const [, dqP, dqAdj, deqmsMs] = run(counts);
const ref = JSON.parse(fs.readFileSync(refPath, 'utf8'));

let worst = 0;

function report(label: string, ours: Record<string, ArrayLike<number> | number>, refs: any): void {
  console.log(`  ${label}`);
  for (const k of Object.keys(ours)) {
    const a = ours[k]; const b = refs[k];
    const av = typeof a === 'number' ? [a] : Array.from(a); const bv = typeof b === 'number' || b === null ? [b] : b;
    let maxRel = 0; let naMismatch = 0; let at = -1;
    for (let i = 0; i < av.length; i++) {
      const x = av[i]; const y = bv[i];
      const xNa = !Number.isFinite(x); const yNa = y === null || y === 'Inf';
      if (xNa || yNa) { if (xNa !== yNa && !(x === Infinity && y === 'Inf')) naMismatch++; continue; }
      // p-values are compared fully relative; other quantities near zero only absolutely.
      const rel = Math.abs(x - y) / Math.max(Math.abs(y), k.endsWith('alue') ? 1e-300 : 1e-6);
      if (rel > maxRel) { maxRel = rel; at = i; }
    }
    worst = Math.max(worst, maxRel, naMismatch ? Infinity : 0);
    console.log(`    ${k.padEnd(14)} max rel err ${maxRel.toExponential(2)}${naMismatch ? `  NA MISMATCH ${naMismatch}` : ''}` +
      (typeof a === 'number' ? `  (wasm ${a}, R ${b})` : at >= 0 && maxRel > 1e-10 ? `  @${at} wasm ${av[at]} R ${bv[at]}` : ''));
  }
}

console.log(`${csvPath}: ${nG} genes x ${nS} samples; limma ${limmaMs.toFixed(0)} ms, DEqMS ${deqmsMs.toFixed(0)} ms`);
report('limma', {coef: logFC, pValue, adjPValue}, ref);
report('DEqMS', {pValue: dqP, adjPValue: dqAdj}, ref.deqms);
console.log(`  WORST ${worst.toExponential(2)}`);
// limma's prior with missing values (unequal residual df) is an optimizer's optimum: on the
// 20,000-protein synth-na set the worst p-value is 3e-9 relative off R, at p = 9e-10.
if (!(worst < 1e-8)) process.exit(1);
