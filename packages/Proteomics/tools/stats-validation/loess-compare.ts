import * as fs from 'fs';
import {loessFitted} from '../../src/stats/loess';

const cases = JSON.parse(fs.readFileSync(process.argv[2], 'utf8'));
let worst = 0;
cases.forEach((c: any, i: number) => {
  const fit = loessFitted(Float64Array.from(c.x), Float64Array.from(c.y), {span: c.span, degree: c.degree});
  let err = 0;
  for (let j = 0; j < fit.length; j++) err = Math.max(err, Math.abs(fit[j] - c.fit[j]) / Math.max(Math.abs(c.fit[j]), 1e-6));
  worst = Math.max(worst, err);
  console.log(`loess case ${i + 1}: n=${c.x.length}, span ${c.span}, degree ${c.degree}: max rel err ${err.toExponential(2)}`);
});
console.log(`  WORST ${worst.toExponential(2)}`);
if (!(worst < 1e-9)) process.exit(1);
