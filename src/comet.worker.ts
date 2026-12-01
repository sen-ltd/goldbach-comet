import { goldbachCounts } from './goldbach.ts';

self.onmessage = (e: MessageEvent<{ id: number; M: number }>) => {
  const { id, M } = e.data;
  const t0 = performance.now();
  const { ordered, maxRoundErr } = goldbachCounts(M);
  (self as unknown as Worker).postMessage({ id, M, ordered, maxRoundErr, ms: performance.now() - t0 }, [ordered.buffer]);
};
