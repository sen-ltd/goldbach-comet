// Goldbach partitions: sieves, the least Goldbach prime, partition counts by FFT, Hardy–Littlewood.
//
// Conventions
//   - n is always even. A Goldbach partition of n is n = p + q with p ≤ q both prime.
//   - "ordered" counts pairs (p, q) with p + q = n, both odd primes (OEIS A002372 at n = 2k).
//   - "unordered" counts p ≤ q, both odd primes (A002375); with 2 allowed (only 4 = 2 + 2) it is A045917.

/** isPrime[0..limit] as bytes (1 = prime). */
export function sieve(limit: number): Uint8Array {
  const s = new Uint8Array(limit + 1);
  if (limit >= 2) s.fill(1, 2);
  for (let p = 2; p * p <= limit; p++) {
    if (!s[p]) continue;
    for (let m = p * p; m <= limit; m += p) s[m] = 0;
  }
  return s;
}

export function primesUpTo(limit: number): number[] {
  const s = sieve(limit);
  const out: number[] = [];
  for (let i = 2; i <= limit; i++) if (s[i]) out.push(i);
  return out;
}

/** Trial division, fine for the page (n < 2^53, called a few hundred times). */
export function isPrimeTD(n: number): boolean {
  if (n < 2) return false;
  if (n % 2 === 0) return n === 2;
  if (n % 3 === 0) return n === 3;
  for (let d = 5; d * d <= n; d += 6) if (n % d === 0 || n % (d + 2) === 0) return false;
  return true;
}

function checkEven(n: number) {
  if (!Number.isSafeInteger(n) || n < 4 || n % 2) throw new Error(`need an even integer >= 4, got ${n}`);
}

/** Least prime p with n - p prime (n even, n >= 4). */
export function leastGoldbachPrime(n: number, isPrime: (m: number) => boolean = isPrimeTD): number {
  checkEven(n);
  if (n === 4) return 2;
  for (let p = 3; p <= n / 2; p += 2) if (isPrime(p) && isPrime(n - p)) return p;
  throw new Error(`Goldbach fails at ${n}?!`);
}

/** All partitions n = p + q with p <= q (both prime), smallest p first. */
export function partitions(n: number, isPrime: (m: number) => boolean = isPrimeTD, limit = Infinity): [number, number][] {
  checkEven(n);
  const out: [number, number][] = [];
  if (n === 4) return [[2, 2]];
  for (let p = 3; p <= n / 2 && out.length < limit; p += 2) if (isPrime(p) && isPrime(n - p)) out.push([p, n - p]);
  return out;
}

// ------------------------------------------------------------------ FFT

/** In-place iterative radix-2 complex FFT (length a power of two). */
export function fft(re: Float64Array, im: Float64Array, invert = false): void {
  const n = re.length;
  if (n & (n - 1)) throw new Error('FFT length must be a power of two');
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      let t = re[i]; re[i] = re[j]; re[j] = t;
      t = im[i]; im[i] = im[j]; im[j] = t;
    }
  }
  // twiddles for the largest stage, reused by every stage with a stride
  const half = n >> 1;
  const wr = new Float64Array(half);
  const wi = new Float64Array(half);
  const sgn = invert ? 1 : -1;
  for (let k = 0; k < half; k++) {
    const a = (2 * Math.PI * k) / n;
    wr[k] = Math.cos(a);
    wi[k] = sgn * Math.sin(a);
  }
  for (let len = 2; len <= n; len <<= 1) {
    const h = len >> 1;
    const stride = n / len;
    for (let i = 0; i < n; i += len) {
      for (let k = 0, t = 0; k < h; k++, t += stride) {
        const a = i + k;
        const b = a + h;
        const xr = re[b] * wr[t] - im[b] * wi[t];
        const xi = re[b] * wi[t] + im[b] * wr[t];
        re[b] = re[a] - xr;
        im[b] = im[a] - xi;
        re[a] += xr;
        im[a] += xi;
      }
    }
  }
  if (invert) for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
}

export type CountResult = {
  /** ordered[k] = number of ordered pairs of odd primes (p, q) with p + q = 2k, for 2k < M. */
  ordered: Uint32Array;
  /** largest |x - round(x)| seen after the inverse FFT (rounding safety margin). */
  maxRoundErr: number;
};

/**
 * Ordered Goldbach counts for every even number below M (M a power of two) with one FFT:
 * a[i] = [2i + 1 is prime], and (a * a)[s] counts the pairs whose sum is 2s + 2.
 */
export function goldbachCounts(M: number, isPrime?: Uint8Array): CountResult {
  if (M < 8 || M & (M - 1)) throw new Error('M must be a power of two >= 8');
  const s = isPrime ?? sieve(M);
  const re = new Float64Array(M);
  const im = new Float64Array(M);
  for (let i = 1; 2 * i + 1 < M; i++) re[i] = s[2 * i + 1]; // odd primes only (1 is not prime)
  fft(re, im);
  for (let i = 0; i < M; i++) {
    const a = re[i], b = im[i];
    re[i] = a * a - b * b;
    im[i] = 2 * a * b;
  }
  fft(re, im, true);
  const ordered = new Uint32Array(M / 2);
  let maxRoundErr = 0;
  // sum 2s + 2 = 2k  =>  s = k - 1; only sums below M are complete (both parts < M)
  for (let k = 2; k < M / 2; k++) {
    const x = re[k - 1];
    const r = Math.round(x);
    const e = Math.abs(x - r);
    if (e > maxRoundErr) maxRoundErr = e;
    ordered[k] = r;
  }
  return { ordered, maxRoundErr };
}

/** Unordered count with both parts odd primes (A002375) from the ordered count at n = 2k. */
export function unorderedOdd(ordered: number, n: number, isPrime: (m: number) => boolean = isPrimeTD): number {
  const half = n / 2;
  return (ordered + (half % 2 === 1 && isPrime(half) ? 1 : 0)) / 2;
}

/** Direct count for tests: ordered pairs of odd primes summing to n. */
export function orderedDirect(n: number, isPrime: (m: number) => boolean = isPrimeTD): number {
  let c = 0;
  for (let p = 3; p <= n - 3; p += 2) if (isPrime(p) && isPrime(n - p)) c++;
  return c;
}

// ------------------------------------------------------------------ Hardy–Littlewood

/** Twin prime constant C2 = prod_{p > 2} (1 - 1/(p-1)^2). */
export const C2 = 0.6601618158468696;

/** prod over odd primes p | n of (p - 1)/(p - 2): the reason the comet has bands. */
export function singularFactor(n: number): number {
  let m = n;
  while (m % 2 === 0) m /= 2;
  let f = 1;
  for (let p = 3; p * p <= m; p += 2) {
    if (m % p) continue;
    f *= (p - 1) / (p - 2);
    while (m % p === 0) m /= p;
  }
  if (m > 1) f *= (m - 1) / (m - 2);
  return f;
}

/** ∫_2^{n-2} dt / (ln t · ln(n - t)), by Simpson's rule in u = ln t over [ln 2, ln(n/2)], doubled. */
export function hlIntegral(n: number, steps = 400): number {
  const a = Math.log(2);
  const b = Math.log(n / 2);
  if (b <= a) return 0;
  const h = (b - a) / steps;
  const f = (u: number) => {
    const t = Math.exp(u);
    return t / (u * Math.log(n - t));
  };
  let s = f(a) + f(b);
  for (let i = 1; i < steps; i++) s += (i % 2 ? 4 : 2) * f(a + i * h);
  return (2 * s * h) / 3;
}

/** Hardy–Littlewood prediction for the ordered count at even n. */
export function hlOrdered(n: number): number {
  return 2 * C2 * singularFactor(n) * hlIntegral(n);
}
