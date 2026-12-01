# Goldbach's comet

Every even number greater than 2 seems to be a sum of two primes: 4 = 2 + 2, 28 = 5 + 23 = 11 + 17,
100 = 3 + 97 = 11 + 89 = 17 + 83 = 29 + 71 = 41 + 59 = 47 + 53. Goldbach wrote this to Euler in 1742; it is still
unproved and has been checked by computer up to 4 × 10¹⁸. Plot **how many ways** each even number splits and the
points climb in a fan with separate bright stripes: **Goldbach's comet**.

This repo puts the comet in the browser and rechecks the published tables by computation:

- **the comet**: the partition counts of every even n up to 2²¹ from **one FFT** in a Web Worker, coloured by
  n mod 3 and n mod 15, with the Hardy–Littlewood prediction on top (or divided out). Hover for a number, click to
  split it;
- **split a number**: any even n up to 10¹²: its least Goldbach prime, the first partitions, and the count;
- **FFT counts for every even n < 2²⁶** in Node, rechecking OEIS A002375, A002372 and the conjectural table
  A000954 (the largest even number with exactly k partitions);
- **a census of the least Goldbach prime** p(n) for **every even n < 2³⁸ ≈ 2.75 × 10¹¹** on worker threads,
  rechecking the records A025018 / A025019;
- **checks** against OEIS b-files and a naive search (`tools/verify.mts`, shown on the page).

![screenshot](assets/screenshot.png)

## Counting every partition with one FFT

Let a(x) = Σ x^p over the odd primes p < M. Then a(x)² = Σ r(n) xⁿ where r(n) is the number of ordered pairs
(p, q) of odd primes with p + q = n. Only odd numbers matter, so the coefficient array is a[i] = [2i + 1 prime]
and (a ∗ a)[s] counts the pairs whose sum is 2s + 2. One complex FFT of length M, a pointwise square and an
inverse FFT give r(n) for every even n < M at once:

```ts
for (let i = 1; 2 * i + 1 < M; i++) re[i] = isPrime[2 * i + 1];
fft(re, im);
for (let i = 0; i < M; i++) { const a = re[i], b = im[i]; re[i] = a * a - b * b; im[i] = 2 * a * b; }
fft(re, im, true);
ordered[k] = Math.round(re[k - 1]);       // n = 2k
```

The counts are integers, so the FFT is exact as long as the rounding error stays far below 1/2. At M = 2²⁶ the
largest |x − round(x)| was **4.7 × 10⁻¹⁰**. The browser does M = 2²⁰ in about 1.5 s.

| | value |
|---|---|
| even numbers counted | 33,554,430 (all even n < 2²⁶ = 67,108,864) |
| FFT length | 2²⁶ complex (1 GB of Float64) |
| time | 64 s for the convolution on one thread (sieve 0.7 s) |
| OEIS A002375 (unordered, odd primes) | 20,000 / 20,000 terms equal |
| OEIS A002372 (ordered, odd primes) | 10,000 / 10,000 terms equal |
| OEIS A000954 (largest n with exactly k partitions) | 5,001 / 5,001 terms equal |
| smallest count on [2²⁵, 2²⁶) | 83,086 unordered partitions |
| actual ÷ Hardy–Littlewood, 4,090 sampled n ≥ 10⁵ | 0.974 … 1.021 |

A000954 is a conjecture ("the largest even number with exactly k partitions"): nobody can rule out a later
number with few partitions. Below 2²⁶ every one of its 5,001 terms is right, and every even n from 2²⁵ on has
at least 83,086 partitions, 16 times the largest k in the table.

### Why the comet has stripes

Hardy and Littlewood predicted

r(n) ≈ 2 C₂ · ∏_{p | n, p > 2} (p − 1)/(p − 2) · ∫₂^{n−2} dt / (ln t · ln(n − t)),   C₂ = 0.66016…

The product is the **singular factor**. If 3 divides n, then for every prime p > 3 the other part n − p is not a
multiple of 3 either, so it is twice as likely to be prime: factor 2. Multiples of 15 get 2 · 4/3 = 8/3, and so on.
The three dashed curves on the page are the prediction for factors 1, 2 and 8/3: the lower edges of the blue,
orange and green stripes.

## The least Goldbach prime, for every even n < 2.75 × 10¹¹

p(n) is the least prime p with n − p prime. It is usually tiny (3 for 7.9 % of all n, median 29, mean 50.2), but it has a long
tail: the record below 10¹² is 3457. The census computes p(n) for every even n below 2³⁸ = 274,877,906,944.

Each segment of 2²⁵ numbers is handled by one worker thread:

1. **sieve** the odd numbers of the window [L − W + 1, L + S) (W = 2¹⁴ covers every p ever needed). Multiples of
   3, 5, 7, 11, 13 are copied from a 15,015-byte pattern; the other primes up to √N cross off block by block
   (64 KB) so the writes stay in cache; then the bytes are packed into a prime bitset P;
2. keep a bitset U of the **undecided** n. For an odd prime p, "n − p is prime" for 32 consecutive n is just P
   shifted by a fixed number of bits, so one funnel shift and one AND decide 32 numbers:

   ```ts
   const sh = (P[q] >>> ds) | (P[q + 1] << (32 - ds));   // bit i: is L + 2i − p prime?
   let hit = U[w] & sh;                                  // undecided n that p settles
   U[w] &= ~hit;                                         // p(n) = p for those
   ```

3. try p = 3, 5, 7, … but walk only the words of U that are still non-zero. About 2/ln n of the numbers leave at
   each step, so the active list shrinks geometrically.

| | value |
|---|---|
| even n checked | 137,438,953,470 |
| time | 26.2 min on 11 worker threads |
| records | 42, all equal to OEIS A025018 / A025019 |
| largest p(n) | 3163 (n = 244,885,595,672) |

## Checks (`tools/verify.mts`)

| claim | result |
|---|---|
| least-prime records below 274,877,906,944 = OEIS A025018 / A025019 | ✓ 42 records, OEIS has 42 below the limit; last n = 244,885,595,672, p = 3163 |
| no record was missed just past the end | ✓ the next OEIS record is 599,533,546,358, beyond the 274,877,906,944 searched |
| every even n in [4, limit) got a least prime | ✓ 137,438,953,470 of 137,438,953,470 (Goldbach holds below 274,877,906,944, as it must) |
| census kernel = naive search on every even n < 33,554,432 | ✓ 16,777,213 numbers, 138 distinct least primes, largest 997 |
| naive least prime = OEIS A020481 | ✓ 19,999 terms (2n ≤ 40,000) |
| FFT counts = OEIS A002375 | ✓ unordered sums of two odd primes = 2n: 20,000 terms, 0 mismatches |
| FFT counts = OEIS A002372 | ✓ ordered sums of two odd primes = 2n: 10,000 terms, 0 mismatches |
| FFT counts = OEIS A000954 | ✓ largest even n < 2^26 with exactly k partitions: 5,001 terms, 0 mismatches |
| FFT rounding is safe | ✓ largest |x − round(x)| = 4.66e-10 over 33,554,432 counts |
| Hardy–Littlewood within 5% at every sample | ✓ actual/predicted in [0.9739, 1.0210] on 4,090 n ≥ 100,000 |

Tests (`npm test`, 11) compare the sieve with trial division, the least prime with OEIS A020481, the partition
lists with A002375, the FFT counts with a direct count for every even n < 2¹⁴ and with A002372, the census kernel
with a naive search in four segments (including segment 0 and segments far from the origin), and the merged
records with A025018 / A025019 below 2²¹.

## Run it

```sh
npm install
npm run dev          # the page
npm test             # 11 tests
npm run fft          # node tools/fft.mts 26  -> runs/fft.json, runs/comet.json (1 GB RAM)
npm run census       # node tools/census.mts 274877906944 11 -> runs/census.json (26 min on 11 threads)
npm run verify       # -> runs/page.json, runs/verify.json
```

`runs/` holds the results the page shows, so `npm run dev` works without running the census.

## Layout

```
src/goldbach.ts       sieve, least prime, partitions, FFT, partition counts, Hardy–Littlewood
src/census.ts         the bitset segment kernel of the census
src/main.ts           the page (canvas comet, splitter, census tables)
src/comet.worker.ts   FFT in a Web Worker
tools/fft.mts         counts for every even n < 2^26, OEIS checks, comet data
tools/census.mts      least-prime census on worker threads
tools/verify.mts      checks, page.json
ref/                  OEIS b-files
```

## License

MIT. OEIS b-files in `ref/` are from the OEIS (CC BY-SA 4.0).

<!-- sen-publish:links -->
## Links

- 🌐 Demo: https://sen.ltd/portfolio/goldbach-comet/
- 📝 記事: https://qiita.com/sen-ltd/items/862b21cc4949837e5dce
<!-- /sen-publish:links -->
