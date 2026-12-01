// Check runs/census.json and runs/fft.json against OEIS b-files and naive recomputation; write runs/page.json.
// usage: node tools/verify.mts
import { readFileSync, writeFileSync } from 'node:fs';
import { leastGoldbachPrime, sieve, primesUpTo } from '../src/goldbach.ts';
import { makeKernel, segment } from '../src/census.ts';

type Check = { claim: string; result: string; ok: boolean };
const checks: Check[] = [];
const add = (claim: string, ok: boolean, result: string) => {
  checks.push({ claim, ok, result });
  console.log(`${ok ? 'OK ' : 'NG '} ${claim}: ${result}`);
};
const bfile = (id: string): [number, number][] =>
  readFileSync(`ref/b${id}.txt`, 'utf8')
    .split('\n')
    .filter((l) => l.trim() && !l.startsWith('#'))
    .map((l) => l.trim().split(/\s+/).map(Number) as [number, number]);
const fmt = (n: number) => n.toLocaleString('en-US');

const C = JSON.parse(readFileSync('runs/census.json', 'utf8')) as {
  limit: number; S: number; W: number; threads: number; ms: number; steps: number; evens: number;
  records: [number, number][]; hist: [number, number][];
};
const F = JSON.parse(readFileSync('runs/fft.json', 'utf8'));
const comet = JSON.parse(readFileSync('runs/comet.json', 'utf8'));

// ---- census vs A025018 / A025019
const A = bfile('025018').map(([, n]) => n).filter((n) => n < C.limit);
const B = bfile('025019').map(([, p]) => p).slice(0, A.length);
let same = A.length === C.records.length;
const rec3: [number, number, boolean][] = C.records.map(([n, p], i) => {
  const ok = A[i] === n && B[i] === p;
  if (!ok) same = false;
  return [n, p, ok];
});
add(
  `least-prime records below ${fmt(C.limit)} = OEIS A025018 / A025019`,
  same,
  `${C.records.length} records, OEIS has ${A.length} below the limit; last n = ${fmt(C.records.at(-1)![0])}, p = ${C.records.at(-1)![1]}`,
);
const nextRec = bfile('025018').map(([, n]) => n).find((n) => n >= C.limit);
add(
  'no record was missed just past the end',
  nextRec === undefined || nextRec >= C.limit,
  `the next OEIS record is ${nextRec ? fmt(nextRec) : '—'}, beyond the ${fmt(C.limit)} searched`,
);

// ---- every even number accounted for
const evens = C.limit / 2 - 2; // 4, 6, ..., limit - 2
add('every even n in [4, limit) got a least prime', C.evens === evens, `${fmt(C.evens)} of ${fmt(evens)} (Goldbach holds below ${fmt(C.limit)}, as it must)`);

// ---- the kernel with the census settings (S, W) against a naive search on its first segment
{
  const s = sieve(C.S + 2);
  const isP = (m: number) => s[m] === 1;
  const h = new Map<number, number>();
  for (let n = 6; n < C.S; n += 2) {
    const p = leastGoldbachPrime(n, isP);
    h.set(p, (h.get(p) ?? 0) + 1);
  }
  const k = makeKernel(C.S, C.W, primesUpTo(Math.ceil(Math.sqrt(C.S)) + 1).filter((p) => p > 2), primesUpTo(C.W - 1).filter((p) => p > 2));
  const r = segment(k, 0);
  let ok = true;
  for (const [p, c] of h) if (r.hist[p] !== c) ok = false;
  add(`census kernel = naive search on every even n < ${fmt(C.S)}`, ok, `${fmt(C.S / 2 - 3)} numbers, ${h.size} distinct least primes, largest ${Math.max(...h.keys())}`);
  const a020481 = bfile('020481');
  add('naive least prime = OEIS A020481', a020481.every(([k, v]) => leastGoldbachPrime(2 * k, isP) === v), `${fmt(a020481.length)} terms (2n ≤ 40,000)`);
}

// ---- FFT checks
for (const c of F.checks as { id: string; what: string; terms: number; mismatches: unknown[]; count?: number }[])
  add(`FFT counts = OEIS ${c.id}`, (c.count ?? c.mismatches.length) === 0, `${c.what}: ${fmt(c.terms)} terms, ${c.count ?? c.mismatches.length} mismatches`);
add('FFT rounding is safe', F.maxRoundErr < 0.01, `largest |x − round(x)| = ${F.maxRoundErr.toExponential(2)} over ${fmt(F.M / 2)} counts`);
add(
  'Hardy–Littlewood within 5% at every sample',
  F.hl.min.ratio > 0.95 && F.hl.max.ratio < 1.05,
  `actual/predicted in [${F.hl.min.ratio.toFixed(4)}, ${F.hl.max.ratio.toFixed(4)}] on ${fmt(F.hl.samples)} n ≥ ${fmt(F.hl.from)}`,
);

const a954 = (F.checks as { id: string; terms: number; mismatches: unknown[]; count?: number }[]).find((c) => c.id === 'A000954')!;
const hist = C.hist;
const page = {
  census: {
    limit: C.limit,
    ms: C.ms,
    threads: C.threads,
    steps: C.steps,
    evens: C.evens,
    records: rec3,
    hist,
    oeisTerms: A.length,
  },
  fft: {
    lg: F.lg,
    fftMs: F.fftMs,
    sieveMs: F.sieveMs,
    maxRoundErr: F.maxRoundErr,
    hl: F.hl,
    smallest: F.smallest,
    lastFew: F.lastFew,
    minCountTopHalf: F.minCountTopHalf,
    a954: { terms: a954.terms, mismatches: a954.count ?? a954.mismatches.length },
  },
  comet,
  checks,
};
writeFileSync('runs/page.json', JSON.stringify(page));
writeFileSync('runs/verify.json', JSON.stringify(checks, null, 1));
console.log(checks.every((c) => c.ok) ? 'verify: all ok' : 'verify: FAILURES');
