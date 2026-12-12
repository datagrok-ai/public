// Checks src/stats/welch-linear.ts against Spectronaut itself: recomputes every comparison of
// a Candidates export from the matching Report and compares Pvalue, Degrees Of Freedom,
// AVG Log2 Ratio and Qvalue. Spectronaut exports float32 quantities and statistics, so the
// tolerance is 1e-4 relative: on a real 45-comparison pair the worst p-value is 3.6e-5 off
// here and exactly as far off when R's t.test arithmetic recomputes it from the same export.
//
//   npx tsx spectronaut-compare.ts <report.tsv> <candidates.tsv>
//
// The Report is long form with PG.ProteinGroups, R.Condition, R.FileName and PG.Quantity
// (a full report, or one pre-aggregated by tools/spectronaut-aggregate.sh).
import * as fs from 'fs';
import {welchLinearDE} from '../../src/stats/welch-linear';
import {stats} from './wasm-node';

const [reportPath, candidatesPath] = process.argv.slice(2);
if (!reportPath || !candidatesPath) {
  console.error('usage: spectronaut-compare.ts <report.tsv> <candidates.tsv>');
  process.exit(2);
}

function readTsv(path: string): {col: (name: string) => number; rows: string[][]} {
  const lines = fs.readFileSync(path, 'utf8').split(/\r?\n/).filter((l) => l.length > 0);
  const header = lines[0].split('\t').map((h) => h.replace(/^"|"$/g, ''));
  const col = (name: string): number => {
    const i = header.indexOf(name);
    if (i < 0) throw new Error(`${path}: no "${name}" column`);
    return i;
  };
  return {col, rows: lines.slice(1).map((l) => l.split('\t'))};
}

const report = readTsv(reportPath);
const [rPg, rCond, rFile, rQty] = ['PG.ProteinGroups', 'R.Condition', 'R.FileName', 'PG.Quantity'].map(report.col);
const runsByCondition = new Map<string, string[]>();
const quantity = new Map<string, number>();
for (const r of report.rows) {
  const runs = runsByCondition.get(r[rCond]) ?? [];
  if (!runs.includes(r[rFile])) runs.push(r[rFile]);
  runsByCondition.set(r[rCond], runs);
  quantity.set(`${r[rPg]}\t${r[rFile]}`, parseFloat(r[rQty]));
}

const cand = readTsv(candidatesPath);
const [cCmp, cNum, cDen, cPg, cP, cQ, cFc, cDf] = ['Comparison (group1/group2)', 'Condition Numerator',
  'Condition Denominator', 'ProteinGroups', 'Pvalue', 'Qvalue', 'AVG Log2 Ratio', 'Degrees Of Freedom'].map(cand.col);
const byComparison = new Map<string, string[][]>();
for (const r of cand.rows) {
  const rows = byComparison.get(r[cCmp]) ?? [];
  rows.push(r);
  byComparison.set(r[cCmp], rows);
}

const TOL = 1e-4;
const worst = {p: 0, q: 0, fc: 0, df: 0};
let tested = 0;
let testedMismatch = 0;
for (const [name, rows] of byComparison) {
  const den = runsByCondition.get(rows[0][cDen]);
  const num = runsByCondition.get(rows[0][cNum]);
  if (!den || !num) throw new Error(`${name}: conditions missing from the Report`);
  const runs = [...den, ...num];
  const expr = new Float64Array(rows.length * runs.length);
  rows.forEach((r, g) => runs.forEach((run, s) => {
    expr[g * runs.length + s] = quantity.get(`${r[cPg]}\t${run}`) ?? NaN;
  }));
  const ours = welchLinearDE(expr, runs.length, den.length, stats);
  rows.forEach((r, g) => {
    const theirs = {p: parseFloat(r[cP]), q: parseFloat(r[cQ]), fc: parseFloat(r[cFc]), df: parseFloat(r[cDf])};
    if (Number.isFinite(theirs.p) !== Number.isFinite(ours.pValue[g])) {testedMismatch++; return;}
    if (!Number.isFinite(theirs.p)) return;
    tested++;
    const rel = (a: number, b: number): number => Math.abs(a - b) / Math.max(Math.abs(b), 1e-300);
    worst.p = Math.max(worst.p, rel(ours.pValue[g], theirs.p));
    worst.q = Math.max(worst.q, rel(ours.adjPValue[g], theirs.q));
    worst.df = Math.max(worst.df, rel(ours.df[g], theirs.df));
    worst.fc = Math.max(worst.fc, Math.abs(ours.logFC[g] - theirs.fc));
  });
}

console.log(`Spectronaut t-test: ${byComparison.size} comparisons, ${tested} tested proteins`);
console.log(`  proteins tested by one side only: ${testedMismatch}`);
console.log(`  worst relative error  Pvalue ${worst.p.toExponential(2)}  Qvalue ${worst.q.toExponential(2)}` +
  `  df ${worst.df.toExponential(2)}`);
console.log(`  worst absolute error  AVG Log2 Ratio ${worst.fc.toExponential(2)}`);
const ok = testedMismatch === 0 && worst.p < TOL && worst.q < TOL && worst.df < TOL && worst.fc < TOL;
console.log(ok ? '  PASS' : `  FAIL (tolerance ${TOL})`);
process.exit(ok ? 0 : 1);
