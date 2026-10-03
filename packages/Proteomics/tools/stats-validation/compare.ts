import * as fs from 'fs';
import {lmFit, eBayes, topTable} from '../../src/stats/limma';
import {spectraCountEBayes, spectraCountTable} from '../../src/stats/deqms';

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
const design = Array.from({length: nS}, (_, s) => [1, s < n1 ? 0 : 1]);
let t0 = performance.now();
const lf = lmFit(expr, nS, design);
const fit = eBayes(lf);
const tt = topTable(fit, 1);
const limmaMs = performance.now() - t0;
t0 = performance.now();
const dq = spectraCountEBayes(lf, counts);
const dqt = spectraCountTable(dq, 1);
const deqmsMs = performance.now() - t0;
const ref = JSON.parse(fs.readFileSync(refPath, 'utf8'));

const pick = (a: Float64Array, j: number) => Float64Array.from({length: nG}, (_, g) => a[g * 2 + j]);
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
      (typeof a === 'number' ? `  (ts ${a}, R ${b})` : at >= 0 && maxRel > 1e-10 ? `  @${at} ts ${av[at]} R ${bv[at]}` : ''));
  }
}

console.log(`${csvPath}: ${nG} genes x ${nS} samples; limma ${limmaMs.toFixed(0)} ms, DEqMS ${deqmsMs.toFixed(0)} ms`);
report('limma', {
  dfPrior: fit.dfPrior, s2Prior: fit.s2Prior, coef: tt.logFC, intercept: pick(fit.coefficients, 0),
  stdevUnscaled: pick(fit.stdevUnscaled, 1), sigma: fit.sigma, dfResidual: fit.dfResidual,
  s2Post: fit.s2Post, dfTotal: fit.dfTotal, t: tt.t, pValue: tt.pValue, adjPValue: tt.adjPValue,
}, ref);
report('DEqMS', {
  dfPrior: dq.dfPrior, s2Prior: dq.s2Prior, t: dqt.t, pValue: dqt.pValue, adjPValue: dqt.adjPValue,
}, ref.deqms);
console.log(`  WORST ${worst.toExponential(2)}`);
if (!(worst < 1e-9)) process.exit(1);
