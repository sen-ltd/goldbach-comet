import { describe, it, expect } from 'vitest';
import { readFileSync } from 'node:fs';
import {
  sieve,
  primesUpTo,
  isPrimeTD,
  leastGoldbachPrime,
  partitions,
  fft,
  goldbachCounts,
  orderedDirect,
  unorderedOdd,
  singularFactor,
  hlOrdered,
  hlIntegral,
} from '../src/goldbach.ts';
import { makeKernel, segment, mergeRecords } from '../src/census.ts';

const bfile = (id: string): [number, number][] =>
  readFileSync(new URL(`../ref/b${id}.txt`, import.meta.url), 'utf8')
    .split('\n')
    .filter((l) => l.trim() && !l.startsWith('#'))
    .map((l) => l.trim().split(/\s+/).map(Number) as [number, number]);

describe('primes', () => {
  it('sieve agrees with trial division', () => {
    const s = sieve(5000);
    for (let n = 0; n <= 5000; n++) expect(s[n] === 1).toBe(isPrimeTD(n));
    expect(primesUpTo(30)).toEqual([2, 3, 5, 7, 11, 13, 17, 19, 23, 29]);
  });
});

describe('partitions', () => {
  it('least Goldbach prime matches OEIS A020481 (least p, p + q = 2n) for 2n <= 40000', () => {
    const s = sieve(40000);
    const isP = (m: number) => s[m] === 1;
    for (const [n, v] of bfile('020481')) expect(leastGoldbachPrime(2 * n, isP)).toBe(v);
  });
  it('partition lists and A002375 (unordered, odd primes) for 2n <= 40000', () => {
    expect(partitions(4)).toEqual([[2, 2]]);
    expect(partitions(100)).toEqual([[3, 97], [11, 89], [17, 83], [29, 71], [41, 59], [47, 53]]);
    const s = sieve(40000);
    const isP = (m: number) => s[m] === 1;
    for (const [n, v] of bfile('002375').slice(2, 3000)) expect(partitions(2 * n, isP).length).toBe(v);
  });
  it('rejects odd or small input', () => {
    expect(() => leastGoldbachPrime(7)).toThrow();
    expect(() => partitions(2)).toThrow();
  });
});

describe('FFT', () => {
  it('forward + inverse is the identity and convolves small arrays', () => {
    const re = Float64Array.from({ length: 16 }, (_, i) => (i < 4 ? i + 1 : 0));
    const im = new Float64Array(16);
    const keep = re.slice();
    fft(re, im);
    fft(re, im, true);
    re.forEach((v, i) => expect(v).toBeCloseTo(keep[i], 12));
    // (1 + 2x + 3x^2 + 4x^3)^2 = 1 + 4x + 10x^2 + 20x^3 + 25x^4 + 24x^5 + 16x^6
    fft(re, im);
    for (let i = 0; i < 16; i++) {
      const a = re[i], b = im[i];
      re[i] = a * a - b * b;
      im[i] = 2 * a * b;
    }
    fft(re, im, true);
    expect(Array.from(re.slice(0, 8), (v) => Math.round(v) + 0)).toEqual([1, 4, 10, 20, 25, 24, 16, 0]);
  });
  it('goldbachCounts(2^14) equals the direct count for every even n < 2^14, and A002372', () => {
    const { ordered, maxRoundErr } = goldbachCounts(1 << 14);
    expect(maxRoundErr).toBeLessThan(1e-6);
    const s = sieve(1 << 14);
    const isP = (m: number) => s[m] === 1;
    for (let n = 4; n < 1 << 14; n += 2) expect(ordered[n / 2]).toBe(orderedDirect(n, isP));
    for (const [n, v] of bfile('002372').filter(([n]) => 2 * n < 1 << 14)) expect(ordered[n]).toBe(v);
    expect(unorderedOdd(ordered[50], 100)).toBe(6);
    expect(unorderedOdd(ordered[3], 6)).toBe(1); // 3 + 3
  });
});

describe('Hardy–Littlewood', () => {
  it('singular factor gives the bands', () => {
    expect(singularFactor(2 ** 20)).toBe(1);
    expect(singularFactor(6)).toBe(2);
    expect(singularFactor(30)).toBeCloseTo(2 * (4 / 3), 12);
    expect(singularFactor(2 * 3 * 3 * 7)).toBeCloseTo(2 * (6 / 5), 12);
  });
  it('the integral is close to n / ln^2 n times a slowly growing factor, and the prediction is within 10%', () => {
    const n = 1e6;
    const I = hlIntegral(n);
    expect(I / (n / Math.log(n) ** 2)).toBeGreaterThan(1);
    expect(I / (n / Math.log(n) ** 2)).toBeLessThan(1.3);
    expect(hlIntegral(n, 800)).toBeCloseTo(I, 3);
    const s = sieve(n);
    const isP = (m: number) => s[m] === 1;
    for (const m of [999998, 1e6, 999990]) {
      const ratio = orderedDirect(m, isP) / hlOrdered(m);
      expect(ratio).toBeGreaterThan(0.9);
      expect(ratio).toBeLessThan(1.1);
    }
  });
});

describe('census kernel', () => {
  const W = 1 << 12;
  const base = primesUpTo(4000).filter((p) => p > 2);
  const tryP = primesUpTo(W - 1).filter((p) => p > 2);

  it('every p(n) and the histogram agree with the naive search, in segment 0 and far away', () => {
    const S = 1 << 14;
    const k = makeKernel(S, W, base, tryP);
    for (const L of [0, S, 9_999_872, 1e7 + 4 * S]) {
      const r = segment(k, L);
      const hist = new Map<number, number>();
      let best = 0;
      const recs: [number, number][] = [];
      for (let n = Math.max(6, L); n < L + S; n += 2) {
        const p = leastGoldbachPrime(n);
        hist.set(p, (hist.get(p) ?? 0) + 1);
        if (p > best) {
          best = p;
          recs.push([n, p]);
        }
      }
      for (const [p, c] of hist) expect(r.hist[p]).toBe(c);
      expect(r.hist.reduce((a, b) => a + b, 0)).toBe(L === 0 ? S / 2 - 3 : S / 2);
      expect(r.records).toEqual(recs);
      expect(r.maxP).toBe(best);
    }
  });
  it('merged records reproduce OEIS A025018 / A025019 below 2^21', () => {
    const S = 1 << 16;
    const k = makeKernel(S, W, base, tryP);
    const segs: [number, number][][] = [];
    for (let L = 0; L < 1 << 21; L += S) segs.push(segment(k, L, L === 0 ? 0 : 50).records);
    const recs = mergeRecords(segs);
    const A = bfile('025018').filter(([, n]) => n < 1 << 21).map(([, n]) => n);
    const B = bfile('025019').slice(0, A.length).map(([, p]) => p);
    expect(recs.map(([n]) => n)).toEqual(A);
    expect(recs.map(([, p]) => p)).toEqual(B);
  });
  it('a window too small for the segment is reported, not silently wrong', () => {
    const k = makeKernel(1 << 12, 16, base, primesUpTo(15).filter((p) => p > 2));
    expect(() => segment(k, 1e6)).toThrow(/too small/);
  });
});
