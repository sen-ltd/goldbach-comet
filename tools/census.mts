// Least-Goldbach-prime census for every even n < LIMIT on worker threads.
//
// Segments of S numbers are handed out in order to idle workers (src/census.ts segment); the main thread keeps
// the histogram of p(n) and the per-segment prefix maxima.
//
// Output: runs/census.json      usage: node tools/census.mts [limit=1e11] [threads=11]   (published run: 274877906944 = 2^38)
import { Worker, isMainThread, parentPort, workerData } from 'node:worker_threads';
import { writeFileSync, mkdirSync } from 'node:fs';
import { makeKernel, segment, mergeRecords } from '../src/census.ts';
import { primesUpTo } from '../src/goldbach.ts';

const S = 1 << 25; // numbers per segment (16.7M even n)
const W = 1 << 14; // p(n) is tried up to W - 1 = 16383
const FLOOR = 101; // record candidates past segment 0 (the record below 2^25 is already 997)

if (!isMainThread) {
  const { limit } = workerData as { limit: number };
  const base = primesUpTo(Math.ceil(Math.sqrt(limit)) + 1).filter((p) => p > 2);
  const tryP = primesUpTo(W - 1).filter((p) => p > 2);
  const k = makeKernel(S, W, base, tryP);
  parentPort!.on('message', (seg: number) => {
    const r = segment(k, seg * S, seg === 0 ? 0 : FLOOR);
    const nz: [number, number][] = [];
    r.hist.forEach((c, p) => c && nz.push([p, c]));
    parentPort!.postMessage({ seg, hist: nz, records: r.records, maxP: r.maxP, steps: r.steps });
  });
} else {
  const limit = Number(process.argv[2] ?? 1e11);
  const T = Number(process.argv[3] ?? 11);
  const nSeg = Math.ceil(limit / S);
  const realLimit = nSeg * S;
  mkdirSync('runs', { recursive: true });
  console.log(`census to ${realLimit} (${nSeg} segments of ${S}) on ${T} threads`);
  const t0 = Date.now();
  const workers = Array.from({ length: T }, () => new Worker(new URL(import.meta.url), { workerData: { limit: realLimit } }));

  const segRecs: [number, number][][] = new Array(nSeg);
  const segHist: [number, number][][] = new Array(nSeg);
  let steps = 0;
  let next = 0;
  let done = 0;
  await new Promise<void>((resolve) => {
    for (const w of workers) {
      const feed = () => {
        if (next < nSeg) w.postMessage(next++);
      };
      w.on('message', (d: { seg: number; hist: [number, number][]; records: [number, number][]; steps: number }) => {
        segRecs[d.seg] = d.records;
        segHist[d.seg] = d.hist;
        steps += d.steps;
        done++;
        if (done % Math.max(1, Math.floor(nSeg / 40)) === 0 || done === nSeg) {
          const s = (Date.now() - t0) / 1000;
          console.log(`  ${done}/${nSeg} segments  ${s.toFixed(0)}s  eta ${((s / done) * (nSeg - done)).toFixed(0)}s`);
        }
        if (done === nSeg) resolve();
        else feed();
      });
      feed();
    }
  });
  const ms = Date.now() - t0;
  for (const w of workers) await w.terminate();

  const records = mergeRecords(segRecs);
  const total = new Map<number, number>();
  for (let s = 0; s < nSeg; s++) for (const [p, c] of segHist[s]) total.set(p, (total.get(p) ?? 0) + c);
  const hist = [...total.entries()].sort((a, b) => a[0] - b[0]);
  // n = 4 (2 + 2) is outside the odd-prime search
  const counted = hist.reduce((a, [, c]) => a + c, 0) + 1;
  const out = { limit: realLimit, S, W, threads: T, ms, steps, evens: counted, records, hist };
  writeFileSync('runs/census.json', JSON.stringify(out));
  console.log(`done: ${counted} even n < ${realLimit}, ${records.length} records, last ${JSON.stringify(records.at(-1))}, ${(ms / 1000).toFixed(1)}s, steps ${steps}`);
  console.log('census done');
}
