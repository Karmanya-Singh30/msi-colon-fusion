// Fails if any number in src/data/results.js is missing from report/report.md.
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { ladder, random24, decay, fusion, faith, proxy } from '../src/data/results.js';

const report = readFileSync(fileURLToPath(new URL('../../report/report.md', import.meta.url)), 'utf8')
  .replace(/−/g, '-');
const fmt = (v) => (v === null ? null : (v >= 0 ? '' : '-') + Math.abs(v).toFixed(3).replace(/^0\./, '0.'));

const wanted = new Set();
for (const r of [...ladder, ...decay, ...proxy]) [r.est, r.lo, r.hi].forEach((v) => v !== null && wanted.add(fmt(v)));
for (const r of [...fusion, ...faith]) [r.est, r.lo, r.hi].forEach((v) => wanted.add(fmt(v)));
[random24.mean, random24.lo, random24.hi, random24.msiProne].forEach((v) => wanted.add(fmt(v)));

const missing = [...wanted].filter((s) => !report.includes(s));
if (missing.length) {
  console.error('Numbers not found in report/report.md:', missing.join(', '));
  process.exit(1);
}
console.log(`check-numbers: ${wanted.size} values all found in report.md`);
