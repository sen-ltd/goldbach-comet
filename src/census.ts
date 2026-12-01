// Segment kernel of the least-Goldbach-prime census.
//
// For the even numbers n = L, L + 2, …, L + S - 2 we want p(n), the least prime p with n - p prime.
//
// 1. Sieve the odd numbers of the window [L - W + 1, L + S) (W covers every p we will ever try) and pack the
//    primes into a bitset P: bit j <=> Lw + 2j is prime, Lw = L - W + 1.
// 2. Keep a bitset U of the n still undecided (bit i <=> n = L + 2i). For an odd prime p,
//    n - p = Lw + 2(i + d) with d = (W - 1 - p)/2, so "n - p is prime" for 32 consecutive n is just P shifted
//    by d bits: one funnel shift per word. hit = U & shifted; those n get p(n) = p; U &= ~hit.
// 3. Try p = 3, 5, 7, … and walk only the words of U that are still non-zero. About 2/ln n of the n leave at
//    each step, so the active list shrinks geometrically and the whole segment is done after a few hundred
//    primes at most (the largest p(n) below 10^12 is 3457).

export type SegmentResult = {
  /** hist[p] = how many n in the segment have p(n) = p. */
  hist: Float64Array;
  /** prefix maxima of p(n) inside the segment, as [n, p], in increasing n. */
  records: [number, number][];
  /** largest p(n) in the segment. */
  maxP: number;
  /** number of (word, prime) steps, for the article. */
  steps: number;
};

export type Kernel = {
  W: number;
  S: number;
  base: Int32Array; // primes 17 .. sqrt(limit)
  tryPrimes: Int32Array; // odd primes < W
  comp: Uint8Array; // scratch: composite flags of the window's odd numbers
  P: Uint32Array; // scratch: prime bitset of the window
  U: Uint32Array; // scratch: undecided n
  active: Int32Array; // scratch: indices of non-zero words of U
  least: Uint16Array; // scratch: index into tryPrimes of p(n), per n
  pat: Uint8Array; // composite flags of odd m = 2j + 1 by 3, 5, 7, 11, 13 (period PER)
  nextJ: Int32Array; // scratch: next index to cross off, per base prime
};

const PER = 3 * 5 * 7 * 11 * 13; // 15015
const BLOCK = 1 << 16; // sieve block in bytes

export function makeKernel(S: number, W: number, base: number[] | Int32Array, tryPrimes: number[] | Int32Array): Kernel {
  if (S % 64 || W % 2) throw new Error('S must be a multiple of 64 and W even');
  const nOdd = (S + W) / 2;
  return {
    W,
    S,
    base: Int32Array.from(base).filter((p) => p > 13),
    tryPrimes: Int32Array.from(tryPrimes),
    comp: new Uint8Array(nOdd + 64),
    P: new Uint32Array((nOdd >> 5) + 4),
    U: new Uint32Array(S / 64),
    active: new Int32Array(S / 64),
    least: new Uint16Array(S / 2),
    pat: Uint8Array.from({ length: PER }, (_, j) => (2 * j + 1) % 3 === 0 || (2 * j + 1) % 5 === 0 || (2 * j + 1) % 7 === 0 || (2 * j + 1) % 11 === 0 || (2 * j + 1) % 13 === 0 ? 1 : 0),
    nextJ: new Int32Array(base.length),
  };
}

/**
 * Least Goldbach prime for every even n in [L, L + S). L must be even; n < 6 are skipped (4 = 2 + 2).
 * Only n with p(n) >= floor are considered for the records (the histogram is always complete): writing p(n)
 * for every n costs as much as the search itself, and past the first segment the global record is already
 * far above any sensible floor.
 */
export function segment(k: Kernel, L: number, floor = 0): SegmentResult {
  const { W, S, base, tryPrimes, comp, P, U, active, least, pat, nextJ } = k;
  const nOdd = (S + W) / 2;
  const Lw = L - W + 1; // odd
  const top = L + S; // exclusive

  // ---- 1. sieve odd m = Lw + 2j, j < nOdd
  // 1a. multiples of 3, 5, 7, 11, 13 repeat every 15015 odd numbers: copy a precomputed pattern
  let off = (((Lw - 1) / 2) % PER + PER) % PER;
  for (let pos = 0; pos < nOdd; ) {
    const len = Math.min(PER - off, nOdd - pos);
    comp.set(pat.subarray(off, off + len), pos);
    pos += len;
    off = 0;
  }
  if (Lw <= 13) {
    for (let j = 0; j < nOdd && Lw + 2 * j <= 13; j++) {
      const m = Lw + 2 * j;
      comp[j] = m <= 1 ? 1 : 0; // 3, 5, 7, 11, 13 themselves are prime; 1 and below are not
      if (m === 9) comp[j] = 1;
    }
  }
  // 1b. the other base primes, block by block so the writes stay in cache
  let nb = 0;
  for (; nb < base.length; nb++) {
    const p = base[nb];
    if (p * p >= top) break;
    let start: number;
    if (p * p >= Lw) start = p * p;
    else {
      const r = Lw % p; // exact for doubles
      start = r === 0 ? Lw : Lw + (p - r);
    }
    if (start % 2 === 0) start += p; // keep it odd (start may exceed 2^31: no bit ops)
    nextJ[nb] = (start - Lw) / 2;
  }
  for (let b0 = 0; b0 < nOdd; b0 += BLOCK) {
    const b1 = Math.min(nOdd, b0 + BLOCK);
    for (let t = 0; t < nb; t++) {
      const p = base[t];
      let j = nextJ[t];
      for (; j < b1; j += p) comp[j] = 1;
      nextJ[t] = j;
    }
  }
  // ---- pack primes into bits
  P.fill(0);
  for (let j = 0; j < nOdd; j++) if (!comp[j]) P[j >>> 5] |= 1 << (j & 31);

  // ---- 2. undecided set
  const words = S / 64;
  U.fill(0xffffffff);
  least.fill(0);
  if (L === 0) U[0] &= ~0b111; // n = 0, 2, 4 are not part of the odd-prime search
  let nAct = 0;
  for (let w = 0; w < words; w++) if (U[w]) active[nAct++] = w;

  const hist = new Float64Array(W);
  let steps = 0;
  let pi = 0;
  for (; nAct > 0; pi++) {
    if (pi >= tryPrimes.length) throw new Error(`window W=${W} too small at L=${L}`);
    const p = tryPrimes[pi];
    const d = (W - 1 - p) >> 1;
    const dw = d >>> 5;
    const ds = d & 31;
    let keep = 0;
    let c = 0;
    steps += nAct;
    for (let a = 0; a < nAct; a++) {
      const w = active[a];
      const q = w + dw;
      const sh = ds === 0 ? P[q] : (P[q] >>> ds) | (P[q + 1] << (32 - ds));
      let hit = U[w] & sh;
      if (hit !== 0) {
        U[w] &= ~hit;
        let x = hit - ((hit >>> 1) & 0x55555555); // popcount
        x = (x & 0x33333333) + ((x >>> 2) & 0x33333333);
        c += (((x + (x >>> 4)) & 0x0f0f0f0f) * 0x01010101) >>> 24;
        if (p >= floor) {
          const base32 = w << 5;
          while (hit !== 0) {
            const low = hit & -hit;
            least[base32 + (31 - Math.clz32(low))] = pi;
            hit ^= low;
          }
        }
      }
      if (U[w] !== 0) active[keep++] = w;
    }
    hist[p] += c;
    nAct = keep;
  }

  // ---- 3. prefix maxima in n order
  const records: [number, number][] = [];
  let best = -1;
  const i0 = L === 0 ? 3 : 0;
  for (let i = i0; i < S / 2; i++) {
    const v = least[i];
    if (v > best) {
      best = v;
      records.push([L + 2 * i, tryPrimes[v]]);
    }
  }
  return { hist, records, maxP: best >= 0 ? tryPrimes[best] : 0, steps };
}

/** Merge per-segment prefix maxima (segments in increasing L) into global records, starting from 4 = 2 + 2. */
export function mergeRecords(segs: [number, number][][]): [number, number][] {
  const out: [number, number][] = [[4, 2]];
  let best = 2;
  for (const recs of segs)
    for (const [n, p] of recs)
      if (p > best) {
        best = p;
        out.push([n, p]);
      }
  return out;
}
