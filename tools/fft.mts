// Goldbach partition counts of every even number below M = 2^LG with one FFT, plus what the comet shows.
//
// Output: runs/fft.json (summary + checks), runs/comet.json (down-sampled comet for the page)
// usage: node tools/fft.mts [lg=26]
import { writeFileSync, readFileSync, mkdirSync } from 'node:fs';
import { goldbachCounts, sieve, hlOrdered, singularFactor } from '../src/goldbach.ts';

const LG = Number(process.argv[2] ?? 26);
const M = 2 ** LG;
mkdirSync('runs', { recursive: true });

const t0 = Date.now();
const isP = sieve(M);
const t1 = Date.now();
const { ordered, maxRoundErr } = goldbachCounts(M, isP);
const t2 = Date.now();
console.log(`M=2^${LG}: sieve ${t1 - t0} ms, FFT convolution ${t2 - t1} ms, max rounding error ${maxRoundErr.toExponential(2)}`);

// unordered counts with both parts prime (2 allowed: only 4 = 2 + 2), i.e. A045917 at n = 2k
const H = M / 2; // n = 2k < M
const un = new Uint32Array(H);
for (let k = 2; k < H; k++) un[k] = (ordered[k] + (k % 2 === 1 && isP[k] ? 1 : 0)) / 2;
un[2] = 1; // 4 = 2 + 2

// ---- 1. OEIS b-files
function bfile(name: string): [number, number][] {
  return readFileSync(`ref/${name}`, 'utf8')
    .split('\n')
    .filter((l) => l.trim() && !l.startsWith('#'))
    .map((l) => l.trim().split(/\s+/).map(Number) as [number, number]);
}
const checks: { id: string; what: string; terms: number; count: number; mismatches: [number, number, number][] }[] = [];
function check(id: string, what: string, f: (n: number) => number | null) {
  const rows = bfile(`b${id.slice(1)}.txt`);
  const mism: [number, number, number][] = [];
  let terms = 0;
  for (const [n, v] of rows) {
    const mine = f(n);
    if (mine === null) continue;
    terms++;
    if (mine !== v) mism.push([n, v, mine]);
  }
  checks.push({ id, what, terms, count: mism.length, mismatches: mism.slice(0, 20) });
  console.log(`${id}: ${terms} terms, ${mism.length} mismatches ${mism.length ? JSON.stringify(mism.slice(0, 5)) : ''}`);
}
// A002375(n): unordered, two odd primes, at 2n
check('A002375', 'unordered sums of two odd primes = 2n', (n) => (2 * n < M ? (n === 2 ? 0 : un[n]) : null));
// A002372(n): ordered, two odd primes, at 2n
check('A002372', 'ordered sums of two odd primes = 2n', (n) => (2 * n < M ? ordered[n] : null));

// ---- 2. A000954: the largest even number with exactly k unordered prime partitions (conjectural)
//      We see every even number below M. For each k, the last one with exactly k partitions.
const lastWith = new Map<number, number>();
for (let k = 1; k < H; k++) lastWith.set(un[k], 2 * k); // increasing n: keeps the last
lastWith.set(0, 2); // 2 has no partition (A000954 counts n >= 2)
// the smallest count seen at or above a given n, to say how safe "largest" is
const minFrom = new Uint32Array(H + 1);
minFrom[H] = 0xffffffff;
for (let k = H - 1; k >= 1; k--) minFrom[k] = Math.min(minFrom[k + 1], k >= 2 ? un[k] : 0xffffffff);
{
  const rows = bfile('b000954.txt');
  const mism: [number, number, number][] = [];
  let terms = 0;
  let safe = 0;
  for (const [kk, v] of rows) {
    terms++;
    const mine = lastWith.get(kk) ?? -1;
    if (mine !== v) mism.push([kk, v, mine]);
    // "safe" = no even number in (v, M) has as few as kk partitions, and the smallest count in the top half
    // of the range is far above kk
    if (minFrom[H / 2] > kk) safe++;
  }
  checks.push({ id: 'A000954', what: 'largest even n < 2^' + LG + ' with exactly k partitions', terms, count: mism.length, mismatches: mism.slice(0, 20) });
  console.log(`A000954: ${terms} terms, ${mism.length} mismatches ${mism.length ? JSON.stringify(mism.slice(0, 5)) : ''}; min count on [M/2, M) = ${minFrom[H / 2]}`);
}

// ---- 3. Hardy–Littlewood: ratio actual / predicted at sampled n, and the bands
const samples: { n: number; r: number; hl: number; band: number }[] = [];
let lo = { n: 0, ratio: Infinity };
let hi = { n: 0, ratio: 0 };
const step = Math.max(2, Math.floor(M / 2 / 4096) * 2);
for (let n = 1e5 - (1e5 % 2); n < M; n += step) {
  const hl = hlOrdered(n);
  const ratio = ordered[n / 2] / hl;
  if (ratio < lo.ratio) lo = { n, ratio };
  if (ratio > hi.ratio) hi = { n, ratio };
  samples.push({ n, r: ordered[n / 2], hl, band: singularFactor(n) });
}
console.log(`HL ratio on ${samples.length} samples in [1e5, M): min ${lo.ratio.toFixed(4)} at ${lo.n}, max ${hi.ratio.toFixed(4)} at ${hi.n}`);

// records of the smallest ordered count relative to n/ln^2 n (the comet's lower edge), every 2^j
const edges: { below: number; minN: number; minR: number; maxN: number; maxR: number; primorialMax: boolean }[] = [];
{
  let j = 4;
  let mn = Infinity, mnN = 0, mx = 0, mxN = 0;
  for (let k = 3; k < H; k++) {
    const r = ordered[k];
    const n = 2 * k;
    if (n >= 2 ** j) {
      edges.push({ below: 2 ** j, minN: mnN, minR: mn, maxN: mxN, maxR: mx, primorialMax: false });
      j++;
      mn = Infinity; mx = 0;
    }
    if (n >= 2 ** (j - 1)) {
      if (r < mn) { mn = r; mnN = n; }
      if (r > mx) { mx = r; mxN = n; }
    }
  }
  edges.push({ below: M, minN: mnN, minR: mn, maxN: mxN, maxR: mx, primorialMax: false });
  for (const e of edges) e.primorialMax = e.maxN % 30 === 0;
}

// ---- 4. comet for the page: per x-pixel column the min / max ordered count in each mod-3 band, and samples
const COLS = 900;
const cometTop = 2 ** 24; // the page computes up to 2^21 itself; this is the "far" comet
const band = (n: number) => (n % 3 === 0 ? (n % 5 === 0 ? 2 : 1) : 0);
const comet = Array.from({ length: 3 }, () => ({ min: new Array(COLS).fill(0), max: new Array(COLS).fill(0) }));
for (let k = 3; 2 * k < cometTop; k++) {
  const n = 2 * k;
  const c = Math.floor((n / cometTop) * COLS);
  const b = band(n);
  const r = ordered[k];
  const e = comet[b];
  if (!e.min[c] || r < e.min[c]) e.min[c] = r;
  if (r > e.max[c]) e.max[c] = r;
}

const out = {
  M,
  lg: LG,
  sieveMs: t1 - t0,
  fftMs: t2 - t1,
  maxRoundErr,
  checks,
  hl: { samples: samples.length, from: 1e5, min: lo, max: hi },
  edges,
  smallest: Array.from({ length: 12 }, (_, i) => i + 1).map((k) => ({ k, last: lastWith.get(k) })),
  lastFew: [1000, 2000, 3000, 4000, 5000].map((k) => ({ k, last: lastWith.get(k) })),
  minCountTopHalf: minFrom[H / 2],
};
writeFileSync('runs/fft.json', JSON.stringify(out, null, 1));
writeFileSync('runs/comet.json', JSON.stringify({ top: cometTop, cols: COLS, bands: comet }));
console.log('fft done');
